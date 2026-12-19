"""Optional, lower-confidence evidence for otherwise unsupported molecules."""
from typing import NamedTuple

import pysam

from .ends import model_end


class Rescue(NamedTuple):
    kind: str
    candidate_tx: str
    exon_offset: int
    left_overhang: int = 0
    right_overhang: int = 0
    junction_index: int | None = None
    observed_left: int | None = None
    observed_right: int | None = None
    model_left: int | None = None
    model_right: int | None = None
    observed_edits: int | None = None
    model_edits: int | None = None

    def runs(self, size):
        """Report only directly observed runs, split at any inferred junction."""
        start, stop = self.exon_offset, self.exon_offset + size
        if self.junction_index is None:
            return [(start, stop)] if size else []
        gap = start + self.junction_index
        # A single observed skip may span both sides of a missing small exon.
        extra = int(self.kind == "splice_micro")
        return [(a, b) for a, b in ((start, gap), (gap+1+extra, stop+extra)) if a < b]


def _distance(query, target):
    """Global edit distance on a short, fixed genomic interval."""
    # Myers' bit-vector algorithm. One bit per query position, including
    # intervals longer than a machine word. The high bit tracks the last row.
    if query == target:
        return 0
    # Remove common flanks before constructing bit masks. Any global
    # Levenshtein optimum can preserve equal end characters.
    start = 0
    limit = min(len(query), len(target))
    while start < limit and query[start] == target[start]:
        start += 1
    end = 0
    while end < limit - start and query[-1-end] == target[-1-end]:
        end += 1
    query = query[start:len(query)-end]
    target = target[start:len(target)-end]
    if not query or not target:
        return len(query) + len(target)
    masks = {}
    for i, base in enumerate(query):
        masks[base] = masks.get(base, 0) | (1 << i)
    score = len(query)
    last = 1 << (score - 1)
    positive, negative = -1, 0
    for base in target:
        equal = masks.get(base, 0)
        vertical = equal | negative
        horizontal = (((equal & positive) + positive) ^ positive) | equal
        plus = negative | ~(horizontal | positive)
        minus = positive & horizontal
        if plus & last:
            score += 1
        elif minus & last:
            score -= 1
        plus = (plus << 1) | 1
        minus <<= 1
        positive = minus | ~(vertical | plus)
        negative = plus & vertical
    return score


def _window(read, lo, hi, intron):
    """Anchor both comparisons to the same two aligned outer bases."""
    pos, q = read.reference_start, 0
    start = stop = None
    for op, length in read.cigartuples:
        if op in (pysam.CMATCH, pysam.CEQUAL, pysam.CDIFF):
            if pos <= lo < pos + length:
                start = q + lo - pos
            if pos < hi <= pos + length:
                stop = q + hi - pos
                break
            pos += length
            q += length
        elif op in (pysam.CDEL, pysam.CREF_SKIP):
            if op == pysam.CREF_SKIP and pos < hi and pos + length > lo and (pos, pos+length) != intron:
                return None
            pos += length
        elif op in (pysam.CINS, pysam.CSOFT_CLIP):
            q += length
        else:
            return None
    if start is None or stop is None or not 32 <= stop - start <= 48:
        return None
    seq = read.query_sequence
    if not seq or stop > len(seq):
        return None
    return seq[start:stop].upper()


def _score(read, genome, strand, observed, model, *, supported=False):
    x, y = observed
    a, b = model
    if min(y-x, b-a) < 20:
        return None
    lo, hi = x-20, y+20
    query = _window(read, lo, hi, observed)
    if not query:
        return None
    chrom = read.reference_name
    motif = (genome.fetch(chrom, a, a+2) + genome.fetch(chrom, b-2, b)).upper()
    if motif not in {"+": ("GTAG", "GCAG", "ATAC"), "-": ("CTAC", "CTGC", "GTAT")}.get(strand, ()):
        return None

    def splice(left, right):
        return (genome.fetch(chrom, lo, left) + genome.fetch(chrom, right, hi)).upper()

    raw, corrected = splice(x, y), splice(a, b)
    if set(query + raw + corrected) - set("ACGT"):
        return None
    old = _distance(query, raw)
    if not old:
        return None
    new = _distance(query, corrected)
    if supported:
        return (old, new) if new <= 2 and old-new >= 2 else None
    return (old, new) if new == 0 else None


def propose(read, gene, ann, models, genome, chain, matched, placements):
    """Refuse ties even if only one of the near models could be promoted."""
    if not 20 <= read.mapping_quality < 255:
        return None
    lo, hi = read.reference_start, read.reference_end
    n = len(chain)
    if not n:
        if len(models) == 1:
            tx = models[0]
            exons = ann.transcript_exons[tx]
            a, b = exons[0]
            if len(exons) == 1 and a <= lo and hi <= b and 2 * matched >= b - a:
                return Rescue("mono_exon", tx, 0)
        return None
    if placements:
        if len(placements) == 1:
            tx, i = placements[0]
            exons = ann.transcript_exons[tx]
            left, right = max(0, exons[0][0]-lo), max(0, hi-exons[-1][1])
            if i == 0 and n + 1 == len(exons) and 0 < max(left, right) <= 10:
                return Rescue("terminal", tx, 0, left, right)
        return None
    if n < 2:
        return None
    unique = None
    for tx in models:
        exons = ann.transcript_exons[tx]
        for i in range(len(exons)-n):
            if lo < exons[i][0]-20 or hi > exons[i+n][1]+20:
                continue
            edits = []
            for j, (x, y) in enumerate(chain):
                a, b = exons[i+j][1], exons[i+j+1][0]
                delta = max(abs(x-a), abs(y-b))
                if delta > 6:
                    break
                if delta:
                    edits.append((j, a, b, delta))
            else:
                if unique is not None:
                    return None
                unique = tx, i, edits
    if unique is None:
        return None
    tx, i, edits = unique
    exons = ann.transcript_exons[tx]
    if len(edits) != 1 or lo < exons[i][0] or hi > exons[i+n][1]:
        return None
    j, a, b, delta = edits[0]
    obs = chain[j]
    if delta > 4 or any(ann.transcript_genes[t] == gene
                        for t, _ in ann.chain_matches(read.reference_name, [obs])):
        return None
    score = _score(read, genome, ann.gene_strands[gene], obs, (a, b))
    if score:
        return Rescue("junction", tx, i, 0, 0, j, *obs, a, b, *score)
    return None


def supported_proposal(read, gene, ann, genome, chain, end, *, allow_terminal=False):
    """Only propose a full, unique spliced model. Independent support is checked later."""
    if len(chain) < 2 or not 20 <= read.mapping_quality < 255 or end is None:
        return None
    chrom = read.reference_name
    exact = ann.chain_matches(chrom, chain)
    match = next(exact, None)
    if match is not None:
        if not allow_terminal or next(exact, None) is not None:
            return None
    else:
        near = ann.near_chain_matches(chrom, chain)
        match = next(near, None)
        if match is None or next(near, None) is not None:
            return None
    tx, offset = match
    exons = ann.transcript_exons[tx]
    if offset or len(exons) != len(chain)+1 or ann.transcript_genes[tx] != gene:
        return None
    if end.signal and (end.context != "clear" or abs(end.position-model_end(ann, tx)) > 50):
        return None
    left = max(0, exons[0][0]-read.reference_start)
    right = max(0, read.reference_end-exons[-1][1])
    edits = [(j, exons[j][1], exons[j+1][0]) for j, obs in enumerate(chain)
             if obs != (exons[j][1], exons[j+1][0])]
    if not edits:
        # The existing terminal rule already covers overhangs <= 10.
        if 10 < max(left, right) <= 25 and not min(left, right):
            return Rescue("supported_terminal", tx, 0, left, right)
        return None
    if left or right or len(edits) != 1:
        return None
    j, a, b = edits[0]
    obs = chain[j]
    if next(ann.chain_matches(chrom, [obs]), None) is not None:
        return None
    score = _score(read, genome, ann.gene_strands[gene], obs, (a, b), supported=True)
    if score:
        return Rescue("supported_junction", tx, 0, 0, 0, j, *obs, a, b, *score)
    return None
