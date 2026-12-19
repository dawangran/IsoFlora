"""Optional C4 evidence. Every proposal still needs independent genome and transcript remaps."""
from . import chains, splice
from .ends import observe_end, model_end
from .features import _alignment
from .inputs import read_tags

KINDS = ("single_span", "full_span", "refit", "c4_prefix")


def _single(read, paths, gene, matched):
    """Exclude contained multi-exon rivals before considering a single-exon model."""
    from .sensitivity import Option

    a, b = read.reference_start, read.reference_end
    candidates = []
    for tx in paths.by_gene[gene]:
        xs = paths.ann.transcript_exons[tx]
        for lo, hi in xs:
            if lo-a <= 50 and b-hi <= 50:
                candidates.append((tx, len(xs), lo, hi))
    if len(candidates) != 1:
        return None
    tx, count, lo, hi = candidates[0]
    over = max(0, lo-a) + max(0, b-hi)
    overlap = matched-over
    if (count != 1 or over > 50 or overlap < 180 or 100*overlap < 85*matched
            or (overlap < 400 and 2*overlap < hi-lo)):
        return None
    return Option(tx, "single_span", 0, 0, max(0, a-lo), min(b, hi)-lo, False)


def _spliced(read, paths, gene, aln, split):
    """Keep competitors on both strands. Allow at most one locally supported shift."""
    from .sensitivity import Option, _local
    from .consensus import _weak_anchors

    ann, genome, chrom = paths.ann, paths.genome, read.reference_name
    chain = aln.introns
    n = len(chain)
    if n < 2 or aln.min_anchor < 8:
        return None
    exact = list(ann.chain_matches(chrom, chain))
    if split and not exact:
        return None
    placements = exact or ann.near_chain_matches(chrom, chain, radius=12)
    plausible = []
    for t, i in placements:
        xs = ann.transcript_exons[t]
        left, right = xs[i][0]-read.reference_start, read.reference_end-xs[i+n][1]
        if max(left, right) <= 50:
            plausible.append((t, i, left, right))
            if len(plausible) > 1:
                return None
    if len(plausible) != 1:
        return None
    tx, i, left, right = plausible[0]
    xs = ann.transcript_exons[tx]
    if (ann.transcript_genes[tx] != gene or i or n+1 != len(xs)
            or min(left, right) > 0 or (split and max(left, right) > 0)):
        return None
    weak = _weak_anchors(read.cigartuples)
    if weak is None or len(weak) > 1 or (weak and (split or weak[0][1] > 16)):
        return None
    skip = weak[0][0] if weak else None
    detail = ()
    kind = "c4_prefix" if split else "full_span"
    if not exact:
        changed = [j for j, site in enumerate(chain) if (xs[j][1], xs[j+1][0]) != site]
        if len(changed) != 1 or max(left, right) > 0:
            return None
        j, = changed
        if (weak and skip != j) or next(ann.chain_matches(chrom, [chain[j]]), None) is not None:
            return None
        u, v = chain[j]
        for other, pos in splice._placements(ann, chrom, chain, j, True):
            alt = ann.transcript_exons[other]
            if max(abs(alt[pos+j][1]-u), abs(alt[pos+j+2][0]-v)) <= 20:
                return None
        edits = _local(read, genome, ann.gene_strands[gene], chain[j], (xs[j][1], xs[j+1][0]))
        if edits is None or edits[1] > edits[0]:
            return None
        skip, detail, kind = j, (j, *edits), "refit"
    clean = chains._clean(read, genome, skip)
    if clean < (2 if split else 1):
        return None
    return Option(tx, kind, n, clean, max(0, -left),
                  sum(b-a for a, b in xs) - max(0, -right), False, *detail)


def propose(read, gene, reason, paths, aln=None):
    """Use only the barcode-facing primary alignment for a split C4 query."""
    split = reason == "split_genomic"
    strand = paths.ann.gene_strands[gene]
    if (read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail
            or read.is_duplicate or not read.query_sequence or strand not in ("+", "-")
            or not 30 <= read.mapping_quality < 255 or not read.has_tag("NM")
            or read.has_tag("SA") != split or not read.cigartuples
            or any(op not in (0, 1, 2, 3, 4, 7, 8) for op, _ in read.cigartuples)
            or any(op == 4 for op, _ in read.cigartuples[1:-1])):
        return None
    aln = aln or _alignment(read)
    matched = sum(b-a for a, b in aln.blocks)
    nm = read.get_tag("NM")
    if (matched < 200 or not isinstance(nm, int)
            or not sum(k for op, k in read.cigartuples if op in (1, 2, 8)) <= nm <= matched*12//100
            or paths.ann.eligible_genes(read.reference_name, aln.blocks) != [gene]):
        return None
    if split:
        sa = read.get_tag("SA")
        if (not isinstance(sa, str) or sa.count(";") != 1 or not sa.endswith(";")
                or read.is_reverse != (strand == "+") or _interval(read)[0] > 25
                or matched < 300 or matched*2 < read.query_length or nm*10 > matched):
            return None
    elif matched*100 < read.query_length*85:
        return None
    if not aln.introns:
        if reason != "uninformative_exon" or nm*10 > matched:
            return None
        p = _single(read, paths, gene, matched)
    else:
        p = _spliced(read, paths, gene, aln, split)
    if not p:
        return None
    end = observe_end(read, strand, paths.genome)
    delta = abs(end.position-model_end(paths.ann, p.tx))
    if ((end.signal and (end.context != "clear" or delta > 50)) or (split and delta > 50)):
        return None
    return p


def _interval(read):
    a, b = read.query_alignment_start, read.query_alignment_end
    return (read.query_length-b, read.query_length-a) if read.is_reverse else (a, b)


def _reciprocal(read, other, min_mapq):
    """Validate the real supplementary record and both SA links."""
    if (other is None or other.is_unmapped or not other.is_supplementary or other.is_secondary
            or other.is_qcfail or other.is_duplicate or not other.has_tag("NM")
            or not min_mapq <= other.mapping_quality < 255 or not other.query_sequence or not other.cigartuples
            or other.query_name != read.query_name or other.query_length != read.query_length
            or any(op not in (0, 1, 2, 3, 4, 7, 8) for op, _ in other.cigartuples)
            or any(op == 4 for op, _ in other.cigartuples[1:-1])
            or not chains._points_to(read, other) or not chains._points_to(other, read)
            or read.get_forward_sequence() != other.get_forward_sequence()):
        return False
    try:
        if read_tags(read) != read_tags(other):
            return False
    except ValueError:
        return False
    return True


def confirm_prefix(read, other, ann, gene):
    """Require exactly one later, disjoint segment. Never transfer its annotation."""
    if not _reciprocal(read, other, 20):
        return False
    a, b = _interval(read)
    c, d = _interval(other)
    if (a > 25 or c < b or d-c < 100 or (b-a+d-c)*100 < read.query_length*75
            or gene in ann.eligible_genes(other.reference_name, _alignment(other).blocks)):
        return False
    return (read.reference_name != other.reference_name or other.reference_end <= read.reference_start
            or other.reference_start >= read.reference_end)
