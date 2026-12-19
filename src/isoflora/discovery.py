"""Provisional paired-endpoint models derived strictly from unassigned chains."""
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory
from typing import NamedTuple

import pysam

from . import __version__, chains
from .balance import _rows
from .ends import observe_end
from .features import _alignment
from .matrix import _mex, _sparse
from .mex import read_mex

FIVE_SPAN, THREE_SPAN = 25, 20
MIN_UMIS = 3


class Pair(NamedTuple):
    five: int
    three: int
    tail: bool
    read_id: str


def _key(r):
    return r["cell"], r["gene_id"], r["UB"]


def _load(root):
    ledger, names = {}, {}
    for r in _rows(root / "unassigned_chains.tsv.gz"):
        key = _key(r)
        expected = "|".join(r[k] for k in ("gene_id", "chrom", "strand", "introns"))
        if (key in ledger or r["chain_id"] != expected or r["strand"] not in ("+", "-")
                or int(r["reads"]) < 1 or not all(key)):
            raise ValueError(f"Invalid or duplicate chain record for {key}")
        ledger[key] = r
    for r in _rows(root / "balanced_checks.tsv.gz"):
        key = _key(r)
        if key in ledger:
            name = r["read_id"]
            if (not name or name in names or r["state"] != "unsupported" or
                    r["reason"] != "incompatible_path" or r["decision"] != "unassigned"):
                raise ValueError(f"Conflicting read assignment for {key}")
            names[name] = key
    if Counter(names.values()) != {k: int(r["reads"]) for k, r in ledger.items()}:
        raise ValueError("Incomplete read audit for unassigned chains")
    return ledger, names


def _observe(root, ref, cell_key, ledger, names):
    pairs = defaultdict(list)
    if not Path(str(ref) + ".fai").is_file():
        raise ValueError(f"Missing reference index for {ref}")
    with pysam.FastaFile(str(ref)) as genome, pysam.AlignmentFile(root / "tagged.bam", "rb") as bam:
        if not names:
            return pairs
        for read in bam:
            name = read.query_name.partition("|||")[0]
            key = names.get(name)
            if key is None:
                continue
            row = ledger[key]
            plus = row["strand"] == "+"
            tags = tuple(read.get_tag(t) if read.has_tag(t) else None for t in (cell_key, "GX", "UB"))
            if (tags != key or read.is_unmapped or read.is_secondary or read.is_supplementary
                    or read.has_tag("SA") or read.has_tag("TX") or read.is_reverse != plus
                    or read.reference_name != row["chrom"]):
                raise ValueError(f"BAM disagrees with unassigned chain for {name}")
            aln = _alignment(read)
            seq = ",".join(f"{a}-{b}" for a, b in aln.introns)
            if (seq != row["introns"] or len(aln.introns) < 2 or not chains._quality(read, aln, 30)
                    or genome.get_reference_length(read.reference_name) != bam.lengths[read.reference_id]
                    or chains._clean(read, genome) < 2):
                raise ValueError(f"Check reference and BAM for {name}")
            end = observe_end(read, row["strand"], genome)
            if end.signal and end.context != "clear":
                raise ValueError(f"Tail context disagrees with source run for {name}")
            five = read.reference_start + 1 if plus else read.reference_end
            pairs[key].append(Pair(five, end.position, end.signal, name))
    if Counter(p.read_id for copies in pairs.values() for p in copies) != dict.fromkeys(names, 1):
        raise ValueError("Missing or duplicate BAM evidence")
    return pairs


def _independent(keys):
    """Each retained molecule needs a witness with both a different group and UB."""
    groups = Counter(k[0] for k in keys)
    umis = Counter(k[2] for k in keys)
    return frozenset(k for k in keys if len(keys) + 1 > groups[k[0]] + umis[k[2]])


def _cluster(molecules):
    # The lower edges of any maximal rectangle can be moved to observed minima.
    # Both limits bound the full spread, including all copies, not the radius.
    boxes = {}
    for key, copies in molecules.items():
        x = [p.five for p in copies]
        y = [p.three for p in copies]
        if max(x)-min(x) <= FIVE_SPAN and max(y)-min(y) <= THREE_SPAN:
            boxes[key] = min(x), max(x), min(y), max(y)
    if len(boxes) < MIN_UMIS:
        return "too_few" if len(molecules) < MIN_UMIS else "copy_conflict", frozenset()
    tails = {k for k in boxes if any(p.tail for p in molecules[k])}
    best, winners = (), set()
    by_x = defaultdict(list)
    for k, (lo, hi, _, _) in boxes.items():
        for x in range(hi-FIVE_SPAN, lo+1):
            by_x[x].append(k)
    for x in {b[0] for b in boxes.values()}:
        by_y = defaultdict(list)
        for k in by_x[x]:
            _, _, lo, hi = boxes[k]
            for y in range(hi-THREE_SPAN, lo+1):
                by_y[y].append(k)
        for y in {boxes[k][2] for k in by_x[x]}:
            group = _independent(by_y[y])
            if len(group) < MIN_UMIS:
                continue
            rank = (len(group), len({k[0] for k in group}), len(_independent(group & tails)))
            if rank > best:
                best, winners = rank, set()
            if rank == best:
                winners.add(group)
    if len(winners) != 1:
        return "tied_windows" if winners else "no_joint_support", frozenset()
    return ("tail_supported" if best[-1] >= 2 else "paired"), winners.pop()


def _representative(copies):
    """Choose an observed read pair, with one vote per molecule at model level."""
    x, y = median(p.five for p in copies), median(p.three for p in copies)
    return min(copies, key=lambda p: (not p.tail, abs(p.five-x) + abs(p.three-y), p))


def _gtf(stream, row, pair):
    left, right = sorted((pair.five, pair.three))
    gaps = [tuple(map(int, gap.split("-"))) for gap in row["introns"].split(",")]
    starts = [left] + [b+1 for a, b in gaps]
    ends = [a for a, b in gaps] + [right]
    exons = list(zip(starts, ends))
    if row["strand"] == "-":
        exons.reverse()
    gene = row["gene_id"]
    if any(c in gene for c in '"\\;\n\t\r') or any(a > b for a, b in exons):
        raise ValueError(f"Cannot represent chain in GTF for gene {gene}")
    attrs = f'gene_id "{gene}"; transcript_id "{row["transcript_id"]}"; evidence "{row["status"]}";'
    for i, (a, b) in enumerate([(left, right), *exons]):
        tag = attrs + (f' exon_number "{i}";' if i else "")
        kind = "exon" if i else "transcript"
        print(row["chrom"], "IsoFlora", kind, a, b, ".", row["strand"], ".", tag, sep="\t", file=stream)


def _emit(out, ledger, pairs, labels):
    buckets = defaultdict(dict)
    for k, r in ledger.items():
        buckets[r["chain_id"]][k] = pairs[k]
    statuses, counts, features = Counter(), Counter(), []
    fields = ("chain_id gene_id gene_name chrom strand introns novel_junctions input_umis status "
              "transcript_id five_prime three_prime support_umis groups tail_umis independent_tail_umis "
              "representative_read").split()
    with ((out / "chains.tsv").open("w", encoding="utf-8", newline="") as table,
          (out / "candidates.gtf").open("w", encoding="utf-8") as gtf,
          gzip.open(out / "evidence.tsv.gz", "wt", encoding="utf-8", newline="") as audit):
        w = csv.DictWriter(table, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        a = csv.writer(audit, delimiter="\t", lineterminator="\n")
        a.writerow("cell gene_id UB chain_id read_id five_prime three_prime clear_tail transcript_id".split())
        for chain, molecules in sorted(buckets.items()):
            state, support = _cluster(molecules)
            statuses[state] += 1
            first = ledger[min(molecules)]
            row = {k: first[k] for k in ("chain_id", "gene_id", "chrom", "strand", "introns", "novel_junctions")}
            row.update(gene_name=labels[chain], input_umis=len(molecules), status=state, support_umis=len(support))
            if support:
                votes = {k: _representative(molecules[k]) for k in support}
                p = _representative(list(votes.values()))
                identity = f"{chain}|{p.five}|{p.three}"
                tx = "IFC." + hashlib.sha256(identity.encode()).hexdigest()[:20]
                tails = {k for k, v in votes.items() if v.tail}
                row.update(transcript_id=tx, five_prime=p.five, three_prime=p.three,
                           groups=len({k[0] for k in support}), tail_umis=len(tails),
                           independent_tail_umis=len(_independent(tails)), representative_read=p.read_id)
                _gtf(gtf, row, p)
                features.append((tx, labels[chain]))
                counts.update((tx, k[0]) for k in support)
            for key, copies in sorted(molecules.items()):
                for p in sorted(copies):
                    a.writerow([*key, chain, p.read_id, p.five, p.three, int(p.tail),
                                row["transcript_id"] if key in support else ""])
            w.writerow(row)
    return sorted(features), counts, statuses


def catalogue(root, out, ref, cell_key):
    """Check source ledgers and preserve raw model identities in the filtered subset."""
    if out.exists():
        raise ValueError(f"Use a new output directory: {out}")
    ledger, names = _load(root)
    raw, labels, cells = read_mex(root / "matrix/raw/unassigned_chain", "Intron Chain")
    filtered, other, selected = read_mex(root / "matrix/filtered/unassigned_chain", "Intron Chain")
    columns = {c: i for i, c in enumerate(cells)}
    base = Counter((r["chain_id"], k[0]) for k, r in ledger.items())
    if (other != labels or set(dict(labels)) != {i for i, _ in base} or
            not set(selected) <= columns.keys() or any(c not in columns for _, c in base)
            or (raw != _sparse(base, list(dict(labels)), columns)).nnz
            or (filtered != raw[:, [columns[c] for c in selected]]).nnz):
        raise ValueError("Original chain matrices and ledger disagree")
    pairs = _observe(root, ref, cell_key, ledger, names)
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        folder = Path(tmp)
        features, counts, statuses = _emit(folder, ledger, pairs, dict(labels))
        stats = dict(isoflora=__version__, input_chains=len(labels), input_umis=len(ledger),
                     input_reads=len(names), decisions=dict(statuses), models=len(features),
                     max_span_5p=FIVE_SPAN, max_span_3p=THREE_SPAN, min_umis=MIN_UMIS)
        mat = _sparse(counts, [i for i, _ in features], columns)
        for layer, order in (("raw", cells), ("filtered", selected)):
            data = mat if layer == "raw" else mat[:, [columns[c] for c in order]]
            _mex(folder / "matrix" / layer / "candidate", data, features, order, "Candidate")
            stats[layer] = dict(umis=int(data.sum()), detected=int((data.getnnz(axis=1) > 0).sum()))
        (folder / "summary.json").write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")
        folder.rename(out)
    return stats


def discover(root, out, ref=None):
    try:
        manifest = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
        params = manifest["parameters"]
        if (manifest["status"] != "complete" or not params.get("balanced")
                or params["cell_key"] not in ("CB", "DB")):
            raise ValueError("Require a complete balanced run with unassigned chain evidence (a22 or later)")
        if ref is None:
            ref = Path(manifest["cwd"]) / params["ref"]
        return catalogue(root, out, ref, params["cell_key"])
    except (KeyError, TypeError, AttributeError, EOFError) as exc:
        raise ValueError(f"Malformed source run {root}: {exc}") from exc
