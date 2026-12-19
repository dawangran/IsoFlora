"""Additional C4 transcript estimates, kept separate from consensus and BAM tags."""
from collections import Counter, defaultdict
import csv
import gzip
from itertools import groupby
import json
import math
from typing import NamedTuple

import numpy as np
import pysam
from scipy.sparse import csr_matrix

from . import chains, comprehensive, unassigned
from .consensus import Evidence
from .ends import model_end, observe_end
from .features import _alignment
from .sensitivity import _local

KINDS = ("edge_span", "short_anchor", "terminal_span", "local_shift", "c4_segment", "single_model",
         "paired_chain", "c4_full", "c4_supported", "single_supported", "path_tip", "path_refit",
         "paired_junction", "c4_one_junction")


def _rows(path):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


class Call(NamedTuple):
    tx: str
    kind: str
    clean: int
    overhang: int
    gap: int | None = None
    shift: int = 0
    raw_edits: int | None = None
    model_edits: int | None = None


class Placement(NamedTuple):
    tx: str
    offset: int
    left: int
    right: int
    shift: int
    changed: tuple

    @property
    def over(self):
        return max(0, self.left) + max(0, self.right)


def _placements(ann, read, chain):
    """Prefer any exact junction path to a shifted model, including other genes."""
    chrom = read.reference_name
    exact = list(ann.chain_matches(chrom, chain))
    if not exact and len(chain) < 2:
        return
    for tx, i in exact or ann.near_chain_matches(chrom, chain, radius=10):
        xs = ann.transcript_exons[tx]
        l = xs[i][0]-read.reference_start
        r = read.reference_end-xs[i+len(chain)][1]
        if max(l, r) > 150:
            continue
        changes = []
        distance = 0
        for j, (a, b) in enumerate(chain):
            x, y = xs[i+j][1], xs[i+j+1][0]
            if (a, b) != (x, y):
                changes.append((j, (x, y)))
                distance += abs(x-a)+abs(y-b)
        yield Placement(tx, i, l, r, distance, tuple(changes))


def _crosses(read, genome, edge, left):
    """Check ten contiguous, reference-matching bases across the competing exon edge."""
    lo = edge-(6 if left else 4)
    pos, q = read.reference_start, 0
    for op, n in read.cigartuples:
        if op in (0, 7) and pos <= lo and lo+10 <= pos+n:
            segment = read.query_sequence[q+lo-pos:q+lo-pos+10].upper()
            return (not set(segment)-set("ACGT") and len(set(segment)) >= 2 and
                    segment == genome.fetch(read.reference_name, lo, lo+10).upper())
        if op in (0, 1, 4, 7, 8):
            q += n
        if op in (0, 2, 3, 7, 8):
            pos += n
    return False


def _separated(read, genome, winner, rival):
    if rival.shift >= winner.shift+4:
        return True
    if winner.over:
        return False
    return ((rival.left >= 6 and _crosses(read, genome, read.reference_start+rival.left, True))
            or (rival.right >= 6 and _crosses(read, genome, read.reference_end-rival.right, False)))


def _mono(read, aln, ann, gene, by_gene, matched, end, *, recurrent=False):
    """Only one annotated transcript, one exon, and substantial reciprocal coverage."""
    if len(by_gene[gene]) != 1 or read.mapping_quality < (25 if recurrent else 40) or matched < 200:
        return None
    tx, = by_gene[gene]
    xs = ann.transcript_exons[tx]
    if len(xs) != 1:
        return None
    lo, hi = xs[0]
    overlap = sum(max(0, min(b, hi)-max(a, lo)) for a, b in aln.blocks)
    over = max(0, lo-read.reference_start)+max(0, read.reference_end-hi)
    if (over > 100 or 5*overlap < 4*max(matched, hi-lo) or 10*read.get_tag("NM") > matched
            or (end.signal and abs(end.position-model_end(ann, tx)) > 50)):
        return None
    return Call(tx, "single_supported" if recurrent else "single_model", 0, over)


def _supplement(read, gene, e, ann, by_gene, genome, other):
    """Recheck only unassigned single-exon and split reads. No junction editing."""
    split = e.reason == "split_genomic"
    if not split and (e.reason != "uninformative_exon" or read.mapping_quality >= 40):
        return None
    strand = ann.gene_strands[gene]
    if (strand not in ("+", "-") or read.is_reverse != (strand == "+")
            or read.has_tag("SA") != split or read.is_secondary or read.is_supplementary
            or not read.cigartuples or e.rescue or e.splice):
        return None
    aln = _alignment(read)
    if (not chains._quality(read, aln, 30 if split else 25)
            or ann.eligible_genes(read.reference_name, aln.blocks) != [gene]):
        return None
    matched = sum(b-a for a, b in aln.blocks)
    end = observe_end(read, strand, genome)
    if end.signal and end.context != "clear":
        return None
    if not split:
        if (aln.introns or matched*100 < 85*read.query_length or 100*read.get_tag("NM") > 8*matched
                or e.exact or any(t not in by_gene[gene] for t in e.possible)):
            return None
        return _mono(read, aln, ann, gene, by_gene, matched, end, recurrent=True)

    chain = aln.introns
    if (len(chain) < 2 or matched < 200 or matched*100 < 35*read.query_length
            or not comprehensive._reciprocal(read, other, 1)):
        return None
    a, b = comprehensive._interval(read)
    c, d = comprehensive._interval(other)
    # Count only aligned blocks. Subtract the entire query overlap even if it includes an insertion.
    partner = _alignment(other)
    span = sum(y-x for x, y in partner.blocks)
    extra = span-max(0, b-c)
    nm = other.get_tag("NM")
    if (a > 35 or c < b-12 or d <= b or extra < 100 or (matched+extra)*100 < 70*read.query_length
            or not isinstance(nm, int) or nm*5 > span
            or nm < sum(n for op, n in other.cigartuples if op in (1, 2, 8))):
        return None
    options = sorted(_placements(ann, read, chain), key=lambda p: p.over)
    if not options:
        return None
    p, *rivals = options
    if (p.shift or p.over or p.offset or len(ann.transcript_exons[p.tx]) != len(chain)+1
            or any(ann.transcript_genes[q.tx] != gene for q in options)
            or (e.exact and p.tx not in e.exact) or (e.possible and p.tx not in e.possible)
            or (end.signal and abs(end.position-model_end(ann, p.tx)) > 50)
            or not all(_separated(read, genome, p, q) for q in rivals)):
        return None
    clean = chains._clean(read, genome)
    if clean < 2:
        return None
    if (read.reference_name == other.reference_name and other.reference_end > read.reference_start
            and other.reference_start < read.reference_end):
        # Overlapping loci need an opposite-strand, sequence-supported path in the same model.
        if chains._pair(read, other, gene, p.tx, ann, genome):
            return None
        kind = "paired_chain"
    else:
        if gene in ann.eligible_genes(other.reference_name, partner.blocks):
            return None
        # A weak remote alignment can explain clipping but cannot vote for a transcript.
        kind = "c4_full" if other.mapping_quality >= 20 else "c4_supported"
    return Call(p.tx, kind, clean, 0, min((q.over for q in rivals), default=None))


def _split_chain(read, other, gene, e, ann, genome):
    """Confirm one full primary path. A later segment never supplies the ID."""
    from .consensus import _weak_anchors

    if (e.reason != "split_genomic" or e.exact or e.possible or e.rescue or e.splice
            or not read.cigartuples or read.is_supplementary or read.is_secondary or not read.has_tag("SA")
            or ann.gene_strands[gene] not in ("+", "-")
            or read.is_reverse != (ann.gene_strands[gene] == "+")
            or not comprehensive._reciprocal(read, other, 20)):
        return None
    a, b = comprehensive._interval(read)
    c, d = comprehensive._interval(other)
    if a > 30 or c < b-12 or d <= b:
        return None
    aln = _alignment(read)
    n = len(aln.introns)
    if (not n or not chains._quality(read, aln, 30) or _weak_anchors(read.cigartuples) != []
            or ann.eligible_genes(read.reference_name, aln.blocks) != [gene]):
        return None
    matched = sum(hi-lo for lo, hi in aln.blocks)
    if matched < 250 or matched*100 < 35*read.query_length or 100*read.get_tag("NM") > 8*matched:
        return None
    matches = ann.chain_matches(read.reference_name, aln.introns)
    first = next(matches, None)
    if first is None or first[1] or next(matches, None) is not None:
        return None
    tx = first[0]
    exons = ann.transcript_exons[tx]
    if (ann.transcript_genes[tx] != gene or len(exons) != n+1
            or read.reference_start < exons[0][0] or read.reference_end > exons[-1][1]):
        return None
    end = observe_end(read, ann.gene_strands[gene], genome)
    if end.signal and (end.context != "clear" or abs(end.position-model_end(ann, tx)) > 50):
        return None
    clean = set(chains._matching_sites(read, genome))
    if len(clean) < min(n, 2):
        return None
    mate = _alignment(other)
    span = sum(hi-lo for lo, hi in mate.blocks)
    nm = other.get_tag("NM")
    if (span < 150 or not isinstance(nm, int) or nm*100 > 15*span
            or nm < sum(k for op, k in other.cigartuples if op in (1, 2, 8))
            or 100*(matched+span-max(0, b-c)) < 80*read.query_length):
        return None
    if n == 1:
        # A single intron is weaker evidence. Require independent direct
        # observations in two other groups at the molecule decision below.
        if (read.mapping_quality < 40 or abs(end.position-model_end(ann, tx)) > 50
                or not comprehensive.confirm_prefix(read, other, ann, gene)):
            return None
        return Call(tx, "c4_one_junction", 1, 0)
    if (other.reference_name != read.reference_name or other.is_reverse == read.is_reverse
            or not mate.introns or ann.eligible_genes(other.reference_name, mate.blocks) != [gene]):
        return None
    # The second segment can be noisier. Require matching splice sequence at
    # the same junction on both segments and veto any alternate placement.
    shared = {aln.introns[i] for i in clean}
    if not any(mate.introns[j] in shared for j in chains._matching_sites(other, genome)):
        return None
    sites = set(aln.introns)
    for left, right in mate.introns:
        if (left, right) in sites:
            continue
        if (next(ann.chain_matches(read.reference_name, [(left, right)]), None)
                or not any(abs(left-x)+abs(right-y) <= 6 for x, y in sites)):
            return None
    overlap = sum(max(0, min(hi, y)-max(lo, x)) for lo, hi in mate.blocks for x, y in exons)
    if 100*overlap < 95*span:
        return None
    return Call(tx, "paired_junction", len(clean), 0)


def inspect(read, gene, e, ann, by_gene, genome, partner=None):
    """Do not correct more than one junction or infer an unobserved upstream splice."""
    if e.reason not in ("spliced", "short_exon_anchor", "incompatible_path", "split_genomic",
                        "uninformative_exon"):
        return "ineligible", None
    strand = ann.gene_strands[gene]
    split = e.reason == "split_genomic"
    if (strand not in ("+", "-") or read.is_reverse != (strand == "+")
            or read.has_tag("SA") != split or read.is_qcfail or read.is_duplicate
            or not 30 <= read.mapping_quality < 255 or not read.has_tag("NM")
            or not read.query_sequence or not read.cigartuples
            or any(op not in (0, 1, 2, 3, 4, 7, 8) for op, _ in read.cigartuples)
            or any(op == 4 for op, _ in read.cigartuples[1:-1])):
        return "quality", None
    aln = _alignment(read)
    chain = aln.introns
    matched = sum(b-a for a, b in aln.blocks)
    nm = read.get_tag("NM")
    if (matched < 150 or aln.min_anchor < 6 or not isinstance(nm, int)
            or nm < sum(n for op, n in read.cigartuples if op in (1, 2, 8))
            or nm*100 > 12*matched or matched*100 < (50 if split else 80)*read.query_length
            or ann.eligible_genes(read.reference_name, aln.blocks) != [gene]):
        return "quality", None
    if split and (not chain or matched < 250 or nm*10 > matched
                  or not comprehensive.confirm_prefix(read, partner, ann, gene)):
        return "split_check", None
    end = observe_end(read, strand, genome)
    if end.signal and end.context != "clear":
        return "tail_conflict", None
    if not chain:
        call = _mono(read, aln, ann, gene, by_gene, matched, end) if e.reason == "uninformative_exon" else None
        return ("candidate", call) if call else ("exon_filter", None)
    options = sorted(_placements(ann, read, chain), key=lambda v: (v.shift, v.over, v.tx))
    if not options:
        return "no_path", None
    p, *rivals = options
    if (ann.transcript_genes[p.tx] != gene or any(ann.transcript_genes[q.tx] != gene for q in rivals)
            or (e.possible and p.tx not in e.possible) or (e.exact and p.tx not in e.exact)
            or (e.rescue and e.rescue.candidate_tx != p.tx)
            or (e.splice and e.splice.rescue.candidate_tx != p.tx)):
        return "competing_path", None
    if end.signal and any(abs(end.position-model_end(ann, t)) > 50 for t in (e.exact or [p.tx])):
        return "tail_conflict", None
    xs = ann.transcript_exons[p.tx]
    if (p.over > 50 or (p.left > 0 and p.offset) or (p.right > 0 and p.offset+len(chain)+1 < len(xs))
            or (p.over and rivals) or (split and (p.over or p.shift))):
        return "outer_edge", None
    if not all(_separated(read, genome, p, q) for q in rivals):
        if e.reason == "spliced" and len(e.exact) >= 2 and chains._clean(read, genome) < min(len(chain), 2):
            return "junction_sequence", None
        return "unresolved_rival", None
    gap = min((q.over for q in rivals), default=None)
    edits = ()
    skip = None
    if p.shift:
        if p.shift > 8 or len(p.changed) != 1 or p.over > 20:
            return "large_change", None
        (skip, corrected), = p.changed
        if next(ann.chain_matches(read.reference_name, [chain[skip]]), None):
            return "known_junction", None
        edits = _local(read, genome, strand, chain[skip], corrected)
        if edits is None or edits[1] > edits[0]:
            return "local_sequence", None
        kind = "local_shift"
    elif split:
        kind = "c4_segment"
    elif p.over:
        kind = "terminal_span"
    elif e.reason == "short_exon_anchor":
        kind = "short_anchor"
    else:
        kind = "edge_span"
    clean = chains._clean(read, genome, skip)
    if clean < (2 if split else 1):
        return "junction_sequence", None
    return "candidate", Call(p.tx, kind, clean, p.over, gap, p.shift, *edits)


def weights(candidates, support, cell):
    """Use an independent group at most once per ID. Never promote a weight to a call."""
    if len(candidates) < 2:
        return None
    groups = [support.get(t, set())-{cell} for t in candidates]
    if sum(bool(g) for g in groups) < 2 or len(set().union(*groups)) < 2:
        return None
    votes = [len(g) for g in groups]
    denominator = sum(votes)+len(votes)
    return votes, [(n+1)/denominator for n in votes]


def _priors(db):
    # A single directly discriminating spliced read suffices for one barcode vote.
    # No end-resolved ambiguity, rescued or estimated assignments can seed the model.
    support = defaultdict(set)
    for cell, tx, payload in db.execute("SELECT cell,tx,path FROM reads WHERE tx IS NOT NULL"):
        e = Evidence.decode(payload)
        if e.reason == "spliced" and e.possible == [tx] and tx in e.exact and not e.rescue and not e.splice:
            support[tx].add(cell)
    return support


def _compared(root):
    """Honor failed remaps and discordant transcript hits from earlier reviews."""
    bad, targets = set(), {}
    for prefix in ("recall", "splice"):
        for r in _rows(root/(prefix+"_genome.tsv.gz")):
            if r["status"] != "passed":
                bad.add(r["read_id"])
        for r in _rows(root/(prefix+"_alignments.tsv.gz")):
            name = r["read_id"]
            if not r["best_tx"] or (name in targets and targets[name] != r["best_tx"]):
                bad.add(name)
            targets[name] = r["best_tx"]
    return bad, targets


def _review(root, db, bam, ann, by_gene, genome):
    bad, targets = _compared(root)
    db.execute("CREATE TABLE balanced(id INTEGER PRIMARY KEY, reason, proposal, introns, novel)")
    query = """SELECT id,name,gene,path,state FROM reads JOIN missing USING(cell,gene,ub)
               WHERE state IN ('ambiguous','unsupported') ORDER BY id"""
    todo = iter(db.execute(query))
    item = next(todo, None)
    with pysam.AlignmentFile(bam, "rb") as source:
        rid = 0
        for read in source:
            if not item:
                break
            if read.is_secondary or read.is_supplementary:
                continue
            rid += 1
            if rid != item[0]:
                continue
            _, name, gene, payload, state = item
            if name != read.query_name.partition("|||")[0]:
                raise ValueError("Primary records changed during balanced review")
            e = Evidence.decode(payload)
            partner = None
            if read.has_tag("SA"):
                row = db.execute("SELECT sam FROM segments WHERE name=?", (read.query_name,)).fetchone()
                if row and row[0]:
                    partner = pysam.AlignedSegment.fromstring(row[0], read.header)
            status, call = inspect(read, gene, e, ann, by_gene, genome, partner)
            if not call and name not in bad:
                call = _supplement(read, gene, e, ann, by_gene, genome, partner)
                if call:
                    status = "candidate"
            if not call and state == "unsupported" and name not in bad and e.reason == "split_genomic":
                call = _split_chain(read, partner, gene, e, ann, genome)
                if call:
                    status = "candidate"
            path = None
            if not call and name not in bad and e.reason == "incompatible_path":
                call, path = unassigned.inspect(read, gene, e, ann, genome, targets.get(name))
                if call:
                    status = "candidate"
            if (name in bad or (call and targets.get(name, call.tx) != call.tx)
                    or (status == "unresolved_rival" and name in targets and targets[name] not in e.exact)):
                status, call = "remap_conflict", None
            db.execute("INSERT INTO balanced VALUES (?,?,?,?,?)",
                       (rid, status, json.dumps(call) if call else None, *(path or (None, None))))
            item = next(todo, None)
    if item:
        raise ValueError("Missing primary during balanced review")


def _single_priors(db, counted):
    """Freeze high-MAPQ, unanimous single-model UMIs before testing weaker alignments."""
    support = defaultdict(set)
    query = """SELECT cell,gene,ub,proposal FROM reads JOIN balanced USING(id)
               ORDER BY gene,cell,ub,id"""
    for key, group in groupby(db.execute(query), lambda row: row[:3]):
        if key in counted:
            continue
        votes = {tuple(json.loads(row[3])[:2]) if row[3] else None for row in group}
        if len(votes) == 1:
            vote = votes.pop()
            if vote and vote[1] == "single_model":
                support[vote[0]].add(key[0])
    return support


def _tsv(f, columns):
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(columns)
    return w


def review(root, db, bam, ann, by_gene, reference):
    with pysam.FastaFile(str(reference)) as genome:
        _review(root, db, bam, ann, by_gene, genome)
    support = _priors(db)
    counted = {(r["cell"], r["gene_id"], r["UB"]) for r in _rows(root/"sensitivity_additions.tsv.gz")}
    unassigned.collect(root, db, ann, counted)
    anchors = {"single_supported": _single_priors(db, counted), "c4_supported": support,
               "c4_one_junction": support}
    query = """SELECT cell,gene,ub,state,name,path,reason,proposal FROM reads
               JOIN missing USING(cell,gene,ub) JOIN balanced USING(id) ORDER BY gene,cell,ub,id"""
    with (gzip.open(root/"balanced_checks.tsv.gz", "wt", newline="", encoding="utf-8", compresslevel=3) as checks,
          gzip.open(root/"balanced_additions.tsv.gz", "wt", newline="", encoding="utf-8", compresslevel=3) as accepted,
          gzip.open(root/"allocation.tsv.gz", "wt", newline="", encoding="utf-8", compresslevel=3) as fractional):
        cols = ["cell", "gene_id", "UB"]
        w = _tsv(checks, [*cols, "state", "read_id", "reason", "check", *Call._fields, "decision"])
        a = _tsv(accepted, [*cols, "transcript_id", "kind", "reads"])
        f = _tsv(fractional, [*cols, "transcript_id", "other_groups", "weight"])
        for key, group in groupby(db.execute(query), lambda row: row[:3]):
            if key in counted:
                continue
            rows = list(group)
            calls = [Call(*json.loads(r[7])) if r[7] else None for r in rows]
            evidence = [Evidence.decode(r[5]) for r in rows]
            decision = "unassigned"
            if all(calls) and len({(p.tx, p.kind) for p in calls}) == 1:
                p = calls[0]
                if p.kind in anchors and len(anchors[p.kind].get(p.tx, set())-{key[0]}) < 2:
                    rows = [(*r[:6], "insufficient_other_groups", r[7]) for r in rows]
                else:
                    decision = "balanced"
                    a.writerow([*key, p.tx, p.kind, len(rows)])
            elif (rows[0][3] == "ambiguous" and all(r[6] == "unresolved_rival" for r in rows)
                  and all(e.reason == "spliced" and e.size and set(e.possible) == set(e.exact)
                          and not e.excluded and not e.rescue and not e.splice for e in evidence)):
                common = sorted(set.intersection(*(set(e.exact) for e in evidence)))
                result = weights(common, support, key[0])
                if result:
                    decision = "fractional"
                    votes, shares = result
                    for tx, n, share in zip(common, votes, shares, strict=True):
                        f.writerow([*key, tx, n, share])
            for r, e, call in zip(rows, evidence, calls, strict=True):
                w.writerow([*key, r[3], r[4], e.reason, r[6], *(call or [None]*len(Call._fields)), decision])


def matrices(root, ann, counts, cells, selected):
    from .matrix import _sparse, _transcript_layers

    columns = {c: i for i, c in enumerate(cells)}
    take = [columns[c] for c in selected]
    keep = set(selected)
    summary = {k: dict.fromkeys((*KINDS, "added", "fractional"), 0) for k in ("raw", "filtered")}
    merged = counts.transcripts.copy()
    for file in ("sensitivity_additions", "balanced_additions"):
        for row in _rows(root/(file+".tsv.gz")):
            tx, cell = row["transcript_id"], row["cell"]
            if row["gene_id"] != ann.transcript_genes[tx]:
                raise ValueError("Transcript estimate changed gene")
            merged[tx, cell] += 1
            if file == "balanced_additions":
                for layer in (("raw", "filtered") if cell in keep else ("raw",)):
                    summary[layer][row["kind"]] += 1
                    summary[layer]["added"] += 1
    ids = sorted({t for t, _ in merged})
    def labels(ids):
        return [(t, f"{ann.gene_names[ann.transcript_genes[t]]}|{t}") for t in ids]
    mat = _sparse(merged, ids, columns)
    for layer, data in _transcript_layers(root/"matrix", "transcript_balanced", mat, labels(ids), cells, selected, take):
        summary[layer]["balanced"] = int(data.sum())
    for (cell, gene, ub), group in groupby(_rows(root/"allocation.tsv.gz"),
                                       lambda r: (r["cell"], r["gene_id"], r["UB"])):
        rows = list(group)
        if len(rows) < 2 or not math.isclose(math.fsum(float(r["weight"]) for r in rows), 1, abs_tol=1e-12):
            raise ValueError("Invalid transcript weights")
        for r in rows:
            tx, weight = r["transcript_id"], float(r["weight"])
            if ann.transcript_genes[tx] != gene or not 0 < weight < 1:
                raise ValueError("Invalid transcript allocation")
            merged[tx, cell] += weight
        for layer in (("raw", "filtered") if cell in keep else ("raw",)):
            summary[layer]["fractional"] += 1
    ids = sorted({t for t, _ in merged})
    index = {t: i for i, t in enumerate(ids)}
    row_index = np.fromiter((index[t] for t, _ in merged), dtype=np.int64)
    col_index = np.fromiter((columns[c] for _, c in merged), dtype=np.int64)
    expected = csr_matrix((np.fromiter(merged.values(), dtype=np.float64), (row_index, col_index)),
                          shape=(len(ids), len(cells)))
    for layer, data in _transcript_layers(root/"matrix", "transcript_expected", expected, labels(ids), cells, selected, take):
        summary[layer]["expected"] = summary[layer]["balanced"] + summary[layer]["fractional"]
        if not math.isclose(data.sum(), summary[layer]["expected"], abs_tol=1e-8):
            raise ValueError("Fractional transcript total changed")
    unassigned.matrices(root, ann, columns, cells, selected, summary)
    return summary
