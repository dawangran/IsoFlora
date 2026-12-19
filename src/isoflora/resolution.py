"""Resolve competing exact paths using observed ends, with separate exploratory 5' calls."""
from collections import defaultdict
from contextlib import contextmanager
import csv
import gzip
import json
from typing import NamedTuple

from .ends import full_path, model_end


def _rich(seq, base):
    return bool(set(seq)-set("ACGT")) or base*6 in seq or seq.count(base) >= 10


def _downstream(genome, chrom, edge, minus, exons):
    """Continue along each splice-compatible model, including across an intron."""
    seq = ""
    for lo, hi in (reversed(exons) if minus else exons):
        need = 20-len(seq)
        if minus and lo < edge:
            stop = min(hi, edge)
            seq += genome.fetch(chrom, max(lo, stop-need), stop)[::-1]
        elif not minus and hi > edge:
            start = max(lo, edge)
            seq += genome.fetch(chrom, start, min(hi, start+need))
        if len(seq) == 20:
            break
    return seq.upper()


def five_prime(read, strand, tail, matched, genome, ann, possible):
    """Keep an oriented 5' coordinate only on reads eligible for end resolution."""
    if (tail is None or not 20 <= tail.mapq < 255 or not read.query_sequence
            or not read.has_tag("NM") or not isinstance(nm := read.get_tag("NM"), int)
            or nm < sum(n for op, n in read.cigartuples if op in (1, 2, 8))
            or nm * 100 > matched * 15):
        return None
    minus = strand == "-"
    base = "T" if minus else "A"
    if tail.signal and tail.context != "clear":
        return None
    # Use a stricter composition threshold than the descriptive end audit.
    start = read.reference_start-20 if minus else read.reference_end
    flank = genome.fetch(read.reference_name, start, start+20).upper() if start >= 0 else ""
    if len(flank) != 20 or _rich(flank, base):
        return None
    edge = read.reference_start if minus else read.reference_end
    for tx in possible:
        if _rich(_downstream(genome, read.reference_name, edge, minus, ann.transcript_exons[tx]), base):
            return None
    return read.reference_end if minus else read.reference_start+1


class Proposal(NamedTuple):
    tx: str
    rival: str | None  # Only for the exploratory nested case
    full: bool
    tails: int
    sites: tuple[tuple[int, int], ...]  # 5', 3' for each copy


def _nested(ann, evidence, common, strand):
    """The observed chain is a strict 3' suffix of exactly one longer model."""
    if len(common) != 2 or not all(len(e.exact) == 2 and e.size >= 2 for e in evidence):
        return None
    tx, rival = sorted(common, key=lambda t: len(ann.transcript_exons[t]))
    if not all(full_path(ann, tx, e) and rival in e.exact for e in evidence):
        return None
    step = -1 if strand == "-" else 1
    a, b = (ann.transcript_exons[t][::step] for t in (tx, rival))
    if len(b) <= len(a) or a[1:] != b[1-len(a):]:
        return None
    # The shared first donor is guaranteed by the two exact placements.
    size = sum(y-x for x, y in a)
    if sum(y-x for x, y in b) < size+100:
        return None
    start, other = (xs[0][1] if step == -1 else xs[0][0]+1 for xs in (a, b))
    end = model_end(ann, tx)
    for e in evidence:
        d5 = abs(start-e.five)
        d3 = abs(end-e.end.position)
        if (d5 > 100 or d3 > 25 or abs(other-e.five) < 500 or (d5+d3)*5 > size):
            return None
    return tx, rival


def propose(ann, gene, common, evidence, nested):
    """All copies must independently place the same 3' terminal exon."""
    if len(common) < 2:
        return None, "no_rival"
    strand = ann.gene_strands[gene]
    if strand not in ("+", "-") or any(
            e.reason != "spliced" or not e.size or not e.exact or e.five is None
            or e.end is None or e.rescue for e in evidence):
        return None, "ineligible_copy"
    sites = tuple((e.five, e.end.position) for e in evidence)
    fives, ends = zip(*sites)
    if max(ends)-min(ends) > 12:
        return None, "discordant_ends"
    tails = sum(e.end.signal for e in evidence)
    close = [t for t in common if any(abs(pos-model_end(ann,t)) <= 50 for pos in ends)]
    if len(close) == 1:
        tx = close[0]
        for e in evidence:
            if tx not in e.exact or abs(e.end.position-model_end(ann,tx)) > 25:
                return None, "no_exact_endpoint"
            terminal = (e.exact[tx] == 0 if strand == "-" else
                        e.exact[tx]+e.size+1 == len(ann.transcript_exons[tx]))
            if not terminal:
                return None, "internal_exon"
        full = all(full_path(ann, tx, e) for e in evidence)
        if tails != len(evidence) and not full:
            return None, "partial_without_tail"
        return Proposal(tx, None, full, tails, sites), None
    if nested and len(close) == 2 and max(fives)-min(fives) <= 8:
        pair = _nested(ann, evidence, common, strand)
        if pair:
            return Proposal(*pair, True, tails, sites), None
    return None, "near_rivals" if close else "distant"


class EndResolver:
    """Collect raw observations per gene before making any group-dependent calls."""
    def __init__(self, ann, nested, writer, peaks=False):
        self.ann = ann
        self.nested = nested
        self.peaks = peaks
        self.writer = writer
        self.witnesses = defaultdict(lambda: defaultdict(set))
        self.observed = set()
        self.pending = []

    def record(self, cell, gene, ub, common, p=None, groups=0, kind="", reason=""):
        self.writer.writerow([cell, gene, ub, p.tx if kind else "", json.dumps(common, separators=(",", ":")),
                              kind, reason, p.tx if p else "", p.rival if p else "",
                              int(p.full) if p else "", p.tails if p else "", groups,
                              json.dumps(p.sites, separators=(",", ":")) if p else ""])

    def stage(self, cell, gene, ub, rows, evidence, common):
        p, reason = propose(self.ann, gene, common, evidence, self.nested)
        if p is None:
            self.record(cell, gene, ub, common, reason=reason)
            return False
        # A UMI is a witness only if each copy has its own clean tail and full chain.
        if p.full and p.tails == len(rows):
            index = self.witnesses[p.tx, p.rival]
            for five, end in p.sites:
                index[(five if p.rival else None, end)].add(cell)
        self.pending.append((cell, gene, ub, rows, evidence, common, p))
        return True

    def finish(self):
        for cell, gene, ub, rows, evidence, common, p in self.pending:
            others = set()
            for (five, end), cells in self.witnesses[p.tx, p.rival].items():
                if all(abs(end-y) <= 12 and (five is None or abs(five-x) <= 8) for x, y in p.sites):
                    others.update(cells)
            others.discard(cell)
            kind = reason = ""
            if p.rival in self.observed:
                reason = "longer_observed"
            elif not p.rival and p.tails == len(rows):
                kind = "tail"
            elif not p.rival and not self.peaks:
                reason = "missing_tail"
            elif len(others) < 2:
                reason = "too_few_groups"
            else:
                kind = "nested" if p.rival else "peak"
            self.record(cell, gene, ub, common, p, len(others), kind, reason)
            yield cell, gene, ub, rows, evidence, common, p.tx if kind else None
        self.pending.clear()
        self.observed.clear()
        self.witnesses.clear()


@contextmanager
def end_resolution(root, ann, nested, peaks):
    with gzip.open(root/"end_resolution.tsv.gz", "wt", encoding="utf-8", newline="", compresslevel=3) as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(("cell gene_id UB transcript_id candidates kind rejection proposed_tx "
                    "longer_tx full_chain tail_reads other_groups sites_5p_3p").split())
        yield EndResolver(ann, nested, w, peaks)


def summarize_resolution(root, selected, nested, peaks):
    selected = set(selected)
    fields = ["examined", "total", "tail"] + (["peak"] if peaks else []) + (["nested"] if nested else [])
    stats = {layer:dict.fromkeys(fields, 0) for layer in ("raw","filtered")}
    with gzip.open(root/"end_resolution.tsv.gz", "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            for layer in (("raw","filtered") if r["cell"] in selected else ("raw",)):
                stats[layer]["examined"] += 1
                if r["kind"]:
                    stats[layer][r["kind"]] += 1
                    stats[layer]["total"] += 1
    return stats
