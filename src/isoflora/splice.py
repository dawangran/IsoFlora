"""Evidence for one local splice discrepancy, evaluated after the original votes."""
from contextlib import contextmanager
import csv
import gzip
import json
import os
import re
from typing import NamedTuple

import pysam

from .ends import End, model_end, observe_end
from .features import _alignment
from .realign import _mapping
from .rescue import Rescue, _distance

KINDS = ("splice_chain", "splice_anchor", "splice_shift", "splice_micro")
_LIMIT = 100
_MOTIFS = {"+": {"GTAG", "GCAG", "ATAC"}, "-": {"CTAC", "CTGC", "GTAT"}}


class Candidate(NamedTuple):
    rescue: Rescue
    start: int
    stop: int
    unique_anchors: bool
    micro: tuple[int, int] | None


class Fallback(NamedTuple):
    rescue: Rescue
    tail: End
    size: int
    needs_groups: bool


def _weak_site(cigar, max_gaps=16):
    """Allow one weak junction, never two junctions of a poorly observed exon."""
    sites = set()
    j = 0
    for i, (op, _) in enumerate(cigar):
        if op != pysam.CREF_SKIP:
            continue
        for step in (-1, 1):
            at, bases, gaps = i + step, 0, 0
            while 0 <= at < len(cigar) and bases < 8:
                code, length = cigar[at]
                if code in (pysam.CMATCH, pysam.CEQUAL, pysam.CDIFF):
                    bases += length
                elif code in (pysam.CINS, pysam.CDEL):
                    gaps += length
                else:
                    break
                at += step
            if bases < 4 or gaps > max_gaps:
                return None
            if bases < 8 or gaps >= 8:
                sites.add(j)
        j += 1
    return next(iter(sites)) if len(sites) == 1 else None


def _segment(read, lo, hi, site):
    """Extract the same query interval for both proposed local references."""
    pos, q = read.reference_start, 0
    start = None
    for op, length in read.cigartuples:
        if op in (pysam.CMATCH, pysam.CEQUAL, pysam.CDIFF):
            if pos <= lo < pos + length:
                start = q + lo - pos
            if pos < hi <= pos + length:
                stop = q + hi - pos
                if start is None or not 20 <= stop-start <= 110:
                    return None
                return read.query_sequence[start:stop].upper()
            pos += length
            q += length
        elif op in (pysam.CINS, pysam.CSOFT_CLIP):
            q += length
        elif op in (pysam.CREF_SKIP, pysam.CDEL):
            if op == pysam.CREF_SKIP and pos < hi and pos + length > lo and (pos, pos+length) != site:
                return None
            pos += length
        else:
            return None
    return None


def _improvement(read, genome, strand, raw, model, micro):
    """A better transcriptome hit alone cannot overrule a real novel junction."""
    chrom = read.reference_name
    x, y = raw
    a, b = model
    pieces = [(a, b)] if micro is None else [(a, micro[0]), (micro[1], b)]
    if y-x < 20 or any(v-u < 20 for u, v in pieces):
        return None
    lo, hi = min(a, x)-16, max(b, y)+16
    if lo < read.reference_start or hi > read.reference_end:
        return None
    query = _segment(read, lo, hi, raw)
    if not query:
        return None

    def ref(left, right):
        return genome.fetch(chrom, left, right).upper()

    if any(ref(u, u+2) + ref(v-2, v) not in _MOTIFS[strand] for u, v in pieces):
        return None
    original = ref(lo, x) + ref(y, hi)
    corrected = ref(lo, a) + (ref(*micro) if micro else "") + ref(b, hi)
    if set(query + original + corrected) - set("ACGT"):
        return None
    old = _distance(query, original)
    if not old:
        return None
    new = _distance(query, corrected)
    gain = max(3, (micro[1]-micro[0]+1)//2) if micro else (1 if new == 0 else 2)
    if old-new >= gain and new <= max(3, len(corrected)//8):
        return old, new
    return None


def _placements(ann, chrom, chain, ignore, micro):
    """Match intact anchors on both strands, retaining their order and spacing."""
    intact = [(j + int(micro and j > ignore), site)
              for j, site in enumerate(chain) if j != ignore]
    if not intact:
        return
    offset, site = intact[0]
    for tx, position in ann.chain_matches(chrom, [site]):
        i = position-offset
        exons = ann.transcript_exons[tx]
        if i < 0 or i+len(chain)+int(micro) >= len(exons):
            continue
        if all((exons[i+j][1], exons[i+j+1][0]) == pair for j, pair in intact):
            yield tx, i


def candidates(read, gene, evidence, paths, aln=None):
    """Return genomic proposals only for paths rejected before molecule collapse."""
    if (evidence.exact or evidence.rescue or
            evidence.reason not in ("incompatible_path", "short_exon_anchor") or
            not 20 <= read.mapping_quality < 255 or not read.query_sequence or
            not read.has_tag("NM") or read.has_tag("SA") or
            any(op == pysam.CHARD_CLIP for op, _ in read.cigartuples)):
        return None
    ann, chrom = paths.ann, read.reference_name
    strand = ann.gene_strands[gene]
    if strand not in _MOTIFS:
        return None
    aln = aln or _alignment(read)
    chain = aln.introns
    n = len(chain)
    matched = sum(b-a for a, b in aln.blocks)
    nm = read.get_tag("NM")
    min_edits = sum(size for op, size in read.cigartuples if op in (1, 2, 8))
    if (not n or matched < 150 or matched*10 < read.query_length*7 or
            not isinstance(nm, int) or nm < min_edits or nm*100 > matched*15):
        return None
    end = evidence.end or observe_end(read, strand, paths.genome)
    if end.signal and end.context != "clear":
        return None
    weak = evidence.reason == "short_exon_anchor"
    micro_only = False
    if weak:
        j = _weak_site(read.cigartuples, max_gaps=48)
        if j is None or n < 2:
            return None
        micro_only = next(ann.chain_matches(chrom, [chain[j]]), None) is None
        if not micro_only and _weak_site(read.cigartuples) is None:
            return None
        if micro_only:
            # A long I adjacent to N may represent a missed annotated small exon.
            cigar = read.cigartuples
            index = [k for k, (op, _) in enumerate(cigar) if op == pysam.CREF_SKIP][j]
            insertion = max((cigar[k][1] for k in (index-1, index+1)
                             if 0 <= k < len(cigar) and cigar[k][0] == pysam.CINS), default=0)
            if insertion < 8:
                return None
        kind = "splice_shift" if micro_only else "splice_anchor"
    else:
        missing = [j for j, site in enumerate(chain)
                   if next(ann.chain_matches(chrom, [site]), None) is None]
        if len(missing) > 1:
            return None
        j = missing[0] if missing else None
        kind = "splice_chain" if j is None else "splice_shift"

    options = []
    scores = {}
    # The two alternatives have different numbers of annotated junctions.
    modes = (False, True) if kind == "splice_shift" and n >= 2 else (False,)
    for micro in ((True,) if micro_only else modes):
        if n == 1 and j is not None:
            placements = [(tx, i) for tx in paths.by_gene[gene]
                          for i in range(len(ann.transcript_exons[tx])-1)]
        else:
            placements = list(_placements(ann, chrom, chain, j, micro))
        unique = len(placements) == 1 and (n > 1 or j is None)
        for tx, i in placements:
            if ann.transcript_genes[tx] != gene:
                continue
            xs = ann.transcript_exons[tx]
            last = i+n+int(micro)
            lo, hi = xs[i][0], xs[last][1]
            left = max(0, lo-read.reference_start)
            right = max(0, read.reference_end-hi)
            limit = 30 if kind == "splice_chain" else 10
            if (min(left, right) or left > (3 if i else limit) or
                    right > (3 if last+1 < len(xs) else limit) or
                    (end.signal and abs(end.position-model_end(ann, tx)) > 50)):
                continue
            middle = None
            if j is None:
                if not left and not right:
                    continue
                rescue = Rescue(kind, tx, i, left, right)
            else:
                raw = chain[j]
                a, b = xs[i+j][1], xs[i+j+1+int(micro)][0]
                if kind == "splice_anchor":
                    if (a, b) != raw:
                        continue
                    rescue = Rescue(kind, tx, i, left, right, j, *raw, a, b)
                else:
                    if max(abs(raw[0]-a), abs(raw[1]-b)) > (6 if micro else 20):
                        continue
                    if micro:
                        middle = xs[i+j+1]
                        width = middle[1]-middle[0]
                        if not 3 <= width <= 45:
                            continue
                        if micro_only and abs(width-insertion) > max(3, width//4):
                            continue
                    key = a, b, middle
                    if key not in scores:
                        scores[key] = _improvement(read, paths.genome, strand, raw, (a, b), middle)
                    if not scores[key]:
                        continue
                    rescue = Rescue("splice_micro" if micro else kind, tx, i, left, right,
                                    j, *raw, a, b, *scores[key])
            begin = sum(v-u for u, v in xs[:i])
            stop = begin + sum(v-u for u, v in xs[i:last+1])
            options.append(Candidate(rescue, begin + max(0, read.reference_start-lo),
                                     stop - max(0, hi-read.reference_end), unique, middle))
    return (end, n, options) if options else None


def compete(hits, proposals, size, n):
    from .recall import _rank

    status = _rank(hits, size, limit=_LIMIT, margin=12)
    if status != "passed":
        return status, None, None
    top = hits[0]
    targets = [p for p in proposals if p.rescue.candidate_tx == top.tx]
    if len(targets) != 1:
        return "other_model", None, None
    p, = targets
    if max(abs(p.start-top.start), abs(p.stop-top.stop)) > 25:
        return "other_interval", None, None
    close = len(hits) > 1 and top.score-hits[1].score < 20
    if close and (not p.unique_anchors or n < 2):
        return "close_rival", None, None
    # Strong, uniquely placed intact anchors can support a molecule in a rare cell.
    direct = n - int(p.rescue.junction_index is not None)
    need = close or not p.unique_anchors or not direct
    if p.rescue.kind == "splice_anchor" and direct < 2:
        need = True
    return "passed", p, need


class Batch:
    def __init__(self, paths, fasta, records, projector=None):
        self.projector = projector
        self.extra = self.estimates = self.extended = self.edges = self.additional = self.peaks = 0
        self.paths = paths
        self.fasta = fasta
        self.records = records
        self.total = 0

    def add(self, read, gene, evidence, rid, aln=None):
        result = candidates(read, gene, evidence, self.paths, aln=aln)
        projection = None
        if self.projector and evidence.reason == "incompatible_path":
            projection = self.projector.add(read, gene, self.paths, rid, aln=aln)
        review = getattr(self.paths, "sensitivity", None)
        option = review.add(read, gene, evidence, self.paths, rid, aln=aln) if review else None
        if result or projection or option:
            self.total += 1
            # Preserve the names of existing queries. Minimap2 uses them when breaking ties.
            interval = None
            seq = read.query_sequence
            if result:
                qid = f"q{self.total-self.extra-self.estimates-self.extended-self.edges-self.additional-self.peaks}"
            elif not projection and option.kind == "nested_peak":
                self.peaks += 1
                qid = f"n{self.peaks}"
                result = None, option.size, []
            elif not projection and option.kind in review.additional_kinds:
                self.additional += 1
                qid = f"x{self.additional}"
                result = None, option.size, []
                if option.kind == "c4_prefix":
                    qid = f"c{self.additional}"
                    seq = read.query_alignment_sequence
            elif not projection and option.kind == "edge":
                self.edges += 1
                qid = f"b{self.edges}"
                result = None, option.size, []
            elif not projection and option.kind in review.extended_kinds:
                self.extended += 1
                qid = f"v{self.extended}"
                result = None, option.size, []
                if option.kind == "clipped":
                    interval = (read.query_alignment_start, read.query_alignment_end)
            elif not projection:
                self.estimates += 1
                qid = f"s{self.estimates}"
                result = None, option.size, []
            else:
                self.extra += 1
                qid = f"p{self.extra}"
                result = projection.tail, projection.size, []
            self.fasta.write(f">{qid}\n{seq}\n")
            chrom = read.reference_name
            starts, stops = [read.reference_start], [read.reference_end]
            if result[2] and result[2][0].rescue.kind == "splice_anchor":
                chain = (aln or _alignment(read)).introns
                j = result[2][0].rescue.junction_index
                # The genome remap can clip a short terminal exon. Check the
                # adjacent intact boundary only on the side with a weak anchor.
                if j == 0 and chain[0][0]-starts[0] < 8:
                    starts.append(chain[0][1])
                if j == len(chain)-1 and stops[0]-chain[-1][1] < 8:
                    stops.append(chain[-1][0])
            data = [rid, len(seq), *result, read.query_name.partition("|||")[0], chrom, starts, stops, qid, interval]
            if qid.startswith(("c", "n")):
                data[2] = (aln or _alignment(read)).introns
            self.records.write(json.dumps(data, separators=(",", ":"))+"\n")


@contextmanager
def collect(folder, paths, projector=None):
    with ((folder/"splice.fa").open("w", encoding="ascii") as seq,
          (folder/"splice.jsonl").open("w", encoding="utf-8") as meta):
        yield Batch(paths, seq, meta, projector)


def _remap(rows, targets, size, interval):
    """Use the original core only for coverage. Keep all full-read rivals and splits."""
    from .recall import _hits

    if interval is None:
        return _hits(rows, targets, size), size
    records = list(rows)
    hits = _hits(records, targets, size)
    lo, hi = interval
    primary = [r for r in records if "tp:A:P" in r[12:]]
    if len(primary) == 1:
        row = primary[0]
        if max(abs(int(row[2])-lo), abs(int(row[3])-hi)) > 25:
            return hits, None
    return hits, hi-lo


def _reproduces_chain(rows, expected):
    """Confirm that the primary PAF CIGAR keeps every junction of a sliced C4 read."""
    primary = [row for row in rows if "tp:A:P" in row[12:]]
    if len(primary) != 1 or not expected:
        return False
    row, = primary
    cigars = [item[5:] for item in row[12:] if item.startswith("cg:Z:")]
    if len(cigars) != 1 or not re.fullmatch(r"(?:[1-9][0-9]*[MIDN=X])+", cigars[0]):
        return False
    p = int(row[7])
    chain = []
    for length, op in re.findall(r"([0-9]+)([MIDN=X])", cigars[0]):
        if op == "N":
            chain.append((p, p+int(length)))
        if op != "I":
            p += int(length)
    return p == int(row[8]) and chain == [tuple(site) for site in expected]


def _genomic_competition(executable, folder, out, threads, total, genome, cache=None):
    """Reject off-locus hits even when the competitor is absent from the GTF."""
    from .recall import _rank

    targets = {c: (c, n) for c, n in zip(genome.references, genome.lengths)}
    passed = set()
    seen = 0
    with ((folder/"splice.jsonl").open(encoding="utf-8") as records,
          gzip.open(out/"splice_genome.tsv.gz", "wt", encoding="utf-8", newline="", compresslevel=3) as ledger,
          _mapping(executable, folder, folder/"splice.fa", total, threads, sum(genome.lengths),
                   competitive=True, log=out/"splice_genome.log", preset="splice",
                   reference=os.fsdecode(genome.filename), cache=cache) as groups):
        w = csv.writer(ledger, delimiter="\t", lineterminator="\n")
        w.writerow(("read_id hits best_contig start stop AS second_AS query_bp aligned_bp "
                    "matches alignment_bp mapq status").split())
        for seen, (line, (qid, group)) in enumerate(zip(records, groups, strict=True), 1):
            _, size, chain, _, _, name, chrom, starts, stops, expected, interval = json.loads(line)
            if qid != expected:
                raise ValueError("Missing or reordered splice genome alignment")
            if qid.startswith(("c", "n")):
                group = list(group)
            hits, span = _remap(group, targets, size, interval)
            status = "query_interval" if span is None else _rank(hits, span)
            top = hits[0] if hits else None
            if status == "passed":
                if (top.tx != chrom or min(abs(top.start-x) for x in starts) > 50 or
                        min(abs(top.stop-y) for y in stops) > 50):
                    status = "other_locus"
                elif not 10 <= top.mapq < 255:
                    status = "uncertain_mapq"
                else:
                    if qid.startswith(("c", "n")) and not _reproduces_chain(group, chain):
                        status = "changed_junctions"
                    else:
                        passed.add(seen)
            w.writerow([name, len(hits),
                        *([top.tx, top.start, top.stop, top.score] if top else [None]*4),
                        hits[1].score if len(hits) > 1 else None, size,
                        *([top.qspan, top.matches, top.length, top.mapq] if top else [None]*4), status])
    if seen != total:
        raise ValueError("Incomplete splice genome output")
    return passed


def evaluate(executable, folder, out, threads, db, targets, bases, total, genome, projector=None, sensitivity=None, cache=None):
    from .consensus import Evidence

    verified = _genomic_competition(executable, folder, out, threads, total, genome, cache)
    seen = 0
    with ((folder/"splice.jsonl").open(encoding="utf-8") as records,
          gzip.open(out/"splice_alignments.tsv.gz", "wt", encoding="utf-8", newline="", compresslevel=3) as ledger,
          _mapping(executable, folder, folder/"splice.fa", total, threads, bases,
                   competitive=True, log=out/"splice_minimap2.log", limit=_LIMIT, cache=cache) as groups):
        w = csv.writer(ledger, delimiter="\t", lineterminator="\n")
        w.writerow(("read_id genomic_candidates hits best_tx AS second_AS query_bp aligned_bp matches "
                    "alignment_bp mapq target_start target_stop status kind unique_anchors needs_groups "
                    "micro_start micro_stop").split())
        for seen, (line, (query_id, rows)) in enumerate(zip(records, groups, strict=True), 1):
            rid, size, tail, n, raw, expected, _, _, _, qid, interval = json.loads(line)
            if query_id != qid:
                raise ValueError("Missing or reordered splice alignment")
            options = [Candidate(Rescue(*r), *values) for r, *values in raw]
            name, payload = db.execute("SELECT name,path FROM reads WHERE id=?", (rid,)).fetchone()
            if name != expected:
                raise ValueError("Unexpected splice candidate read ID")
            hits, span = _remap(rows, targets, size, interval)
            if sensitivity:
                sensitivity.compete(rid, hits, span, seen in verified)
            if projector:
                projector.rank(rid, hits, size, seen in verified)
            status, p, need = (compete(hits, options, size, n) if options else ("path_only", None, None))
            if p and seen not in verified:
                status, p, need = "genome_check_failed", None, None
            if qid.startswith(("s", "v", "b", "x", "c", "n")):
                status = "sensitivity_only"
            best = hits[0] if hits else None
            w.writerow([name, json.dumps([o.rescue.candidate_tx for o in options]), len(hits),
                        best.tx if best else None, best.score if best else None,
                        hits[1].score if len(hits)>1 else None, size,
                        *([best.qspan, best.matches, best.length, best.mapq, best.start, best.stop]
                          if best else [None]*6), status,
                        *([p.rescue.kind, int(p.unique_anchors), int(need)] if p else [None]*3),
                        *(p.micro if p and p.micro else [None]*2)])
            if p:
                e = Evidence.decode(payload)
                e.splice = Fallback(p.rescue, End(*tail), n, need)
                db.execute("UPDATE reads SET path=? WHERE id=?", (e.encode(), rid))
    if seen != total:
        raise ValueError("Incomplete splice alignment output")
