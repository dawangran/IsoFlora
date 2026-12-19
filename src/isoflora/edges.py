"""Discriminate spliced models that passed only because of exon boundary slop."""
from . import chains
from .ends import model_end
from .features import _alignment
from .rescue import _distance


def _continuation(genome, chrom, exons, index, step, need):
    """Walk outwards from the rival edge in genomic BAM orientation."""
    seq = ""
    while len(seq) < need and 0 <= index < len(exons):
        start, stop = exons[index]
        size = need - len(seq)
        if step == 1:
            seq += genome.fetch(chrom, start, min(stop, start + size))
        else:
            seq += genome.fetch(chrom, max(start, stop - size), stop)[::-1]
        index += step
    return seq.upper()


def _distinguishes(read, genome, indices, exons, index, step, over):
    """Anchor a fixed query interval inside shared sequence, then compare outward."""
    if over < 5:
        return False
    edge = exons[index][int(step == 1)]
    lo, hi = (edge - 8, edge + over) if step == 1 else (edge - over, edge + 8)
    if lo not in indices or hi-1 not in indices:
        return False
    start, stop = indices[lo], indices[hi-1]+1
    if abs(stop-start-(hi-lo)) > 2:
        return False
    # A splice inside the comparison window would invalidate its genomic sequence.
    if any(pos not in indices for pos in range(edge-2, edge+2)):
        return False
    if indices[edge+1] - indices[edge-2] != 3:
        return False
    query = read.query_sequence[start:stop].upper()[::step]
    target = genome.fetch(read.reference_name, lo, hi).upper()[::step]
    if (len(target) != hi-lo or set(query+target)-set("ACGT")
            or len(set(target[8:])) < 2):
        return False
    edits = _distance(query, target)
    if edits > min(2, over//5):
        return False
    # Check an exon junction as a real alternative, not a missing terminal segment.
    other = _continuation(genome, read.reference_name, exons, index+step, step, over+2)
    if not other:
        # The annotation ends here. Small end differences alone are not diagnostic.
        return over >= 8
    if len(other) < over or set(other)-set("ACGT"):
        return False
    # Free the unanchored end by two bases on either side to tolerate small indels.
    return all(_distance(query, target[:8]+other[:size]) >= edits+3
               for size in range(over-2, len(other)+1))


def evaluate(read, gene, evidence, paths, aln=None):
    """Require one exact path, explicit evidence against every near-edge rival."""
    from .consensus import _END_SLOP
    from .sensitivity import Option

    if (evidence.reason != "spliced" or len(evidence.possible) < 2 or len(evidence.exact) != 1
            or evidence.rescue or evidence.end is None or evidence.five is None):
        return "unresolved_path", None
    ann, genome = paths.ann, paths.genome
    tx, = evidence.exact
    if (read.is_qcfail or read.is_duplicate or read.is_secondary or read.is_supplementary
            or read.has_tag("SA") or not read.query_sequence or not 25 <= read.mapping_quality < 255
            or not read.has_tag("NM") or any(op not in (0, 1, 2, 3, 4, 7, 8) for op, _ in read.cigartuples)
            or any(op == 4 for op, _ in read.cigartuples[1:-1])):
        return "edge_quality", None
    aln = aln or _alignment(read)
    n = len(aln.introns)
    matched = sum(b-a for a, b in aln.blocks)
    nm = read.get_tag("NM")
    if (not n or n != evidence.size or matched < 150 or 100*matched < 85*read.query_length
            or not isinstance(nm, int) or nm*10 > matched
            or sum(k for op,k in read.cigartuples if op in (1,2,8)) > nm):
        return "edge_quality", None
    if evidence.end.signal and (evidence.end.context != "clear" or
                                abs(evidence.end.position-model_end(ann, tx)) > 25):
        return "edge_tail_conflict", None
    clean = chains._clean(read, genome)
    if not clean:
        return "edge_flanks", None
    start, end = read.reference_start, read.reference_end
    rivals = set()
    chosen = None
    indices = {p:i for i,p in enumerate(read.get_reference_positions(full_length=True)) if p is not None}
    for rival, i in ann.chain_matches(read.reference_name, aln.introns):
        xs = ann.transcript_exons[rival]
        left, right = xs[i][0]-start, end-xs[i+n][1]
        if max(left, right) > _END_SLOP:
            continue
        if ann.transcript_genes[rival] != gene:
            return "edge_cross_gene", None
        if rival == tx:
            if chosen or i != evidence.exact[tx] or max(left, right) > 0:
                return "edge_placement", None
            begin = sum(y-x for x,y in xs[:i])-left
            stop = sum(y-x for x,y in xs[:i+n+1])+right
            chosen = Option(tx, "edge", n, clean, begin, stop, i != 0 or i+n+1 != len(xs))
        else:
            if not (_distinguishes(read, genome, indices, xs, i, -1, left) or
                    _distinguishes(read, genome, indices, xs, i+n, 1, right)):
                return "edge_rival", None
            rivals.add(rival)
    if not chosen or not rivals or not set(evidence.possible) <= rivals | {tx}:
        return "edge_placement", None
    return "candidate", chosen
