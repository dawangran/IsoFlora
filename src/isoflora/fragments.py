"""Extra evidence for molecules lacking a primary consensus or a prior rescue."""
import pysam

from .ends import model_end
from .rescue import Rescue


KINDS = ("fragment_mono", "fragment_terminal", "fragment_anchor", "fragment_partial")


def _credible(read, matched):
    # M includes mismatches. Require a valid edit count and enough aligned query.
    if (not 30 <= read.mapping_quality < 255 or not read.query_sequence
            or 100 * matched < 85 * read.query_length or not read.has_tag("NM")):
        return False
    nm = read.get_tag("NM")
    minimum = sum(n for op, n in read.cigartuples if op in (pysam.CINS, pysam.CDEL, pysam.CDIFF))
    if not isinstance(nm, int) or minimum > nm or 10 * nm > matched:
        return False
    # When present, minimap2 chaining scores can expose a close genomic rival
    # even when the primary alignment passes the MAPQ cutoff.
    if read.has_tag("s1") and read.has_tag("s2"):
        best, second = read.get_tag("s1"), read.get_tag("s2")
        if not (isinstance(best, int) and isinstance(second, int) and 0 <= 10 * second < 9 * best):
            return False
    return True


def terminal_exon(read, gene, ann, aln, matched, possible, tail):
    """Require one exon placement before considering the annotated 3' distance."""
    if len(possible) != 1 or tail is None or not _credible(read, matched):
        return None
    if tail.signal and tail.context != "clear":
        return None
    tx, = possible
    exons = ann.transcript_exons[tx]
    minus = ann.gene_strands[gene] == "-"
    offset = 0 if minus else len(exons)-1
    lo, hi = exons[offset]
    start, stop = read.reference_start, read.reference_end
    d3, d5 = (start-lo, hi-stop) if minus else (hi-stop, start-lo)
    if not -10 <= d3 <= 25 or d5 < 0:
        return None
    cigar = read.cigartuples
    edge = cigar if minus else reversed(cigar)
    if next((op for op, _ in edge if op != pysam.CSOFT_CLIP), None) not in (
            pysam.CMATCH, pysam.CEQUAL, pysam.CDIFF):
        return None
    # Any competing placement within 20 bp would overlap at least 110/150
    # aligned bases, hence also qualify as a competing gene on either strand.
    if ann.eligible_genes(read.reference_name, aln.blocks) != [gene]:
        return None
    kind = "fragment_mono" if len(exons) == 1 else "fragment_terminal"
    return Rescue(kind, tx, offset, max(0, lo-start), max(0, stop-hi))


def weak_anchor(read, gene, ann, aln, matched, tail, weak):
    """Drop one weak junction and demand uniqueness from the remaining runs."""
    chain = aln.introns
    if (len(chain) < 2 or tail is None or aln.min_anchor < 20 or len(weak) != 1
            or weak[0][1] > 12 or not _credible(read, matched)):
        return None
    chrom = read.reference_name
    matches = ann.chain_matches(chrom, chain)
    match = next(matches, None)
    if not match or next(matches, None) is not None:
        return None
    tx, offset = match
    exons = ann.transcript_exons[tx]
    if (ann.transcript_genes[tx] != gene or offset or len(exons) != len(chain)+1
            or read.reference_start < exons[0][0] or read.reference_end > exons[-1][1]):
        return None
    if tail.signal and (tail.context != "clear" or abs(tail.position-model_end(ann, tx)) > 50):
        return None
    j = weak[0][0]
    runs = [chain[:j], chain[j+1:]]
    candidates = [{t for t, _ in ann.chain_matches(chrom, run)} for run in runs if run]
    if set.intersection(*candidates) != {tx}:
        return None
    # Record both coordinates unchanged. Rescue.runs excludes this junction.
    return Rescue("fragment_anchor", tx, 0, 0, 0, j, *chain[j], *chain[j])


def partial_chain(read, gene, ann, genome, aln, matched, tail):
    """Test a tiny 5' overrun against the adjacent exon and the retained intron."""
    chain = aln.introns
    if len(chain) < 2 or tail is None or not _credible(read, matched):
        return None
    chrom = read.reference_name
    matches = ann.chain_matches(chrom, chain)
    match = next(matches, None)
    if not match or next(matches, None) is not None:
        return None
    tx, i = match
    exons = ann.transcript_exons[tx]
    if ann.transcript_genes[tx] != gene or len(exons) <= len(chain)+1:
        return None
    if tail.signal and (tail.context != "clear" or abs(tail.position-model_end(ann, tx)) > 50):
        return None
    last = i+len(chain)
    minus = ann.gene_strands[gene] == "-"
    if minus:
        if i != 0 or read.reference_start < exons[0][0]:
            return None
        edge = exons[last][1]
        over = read.reference_end-edge
        a, b = exons[last+1]
        intron = a-edge
        outer = read.cigartuples[::-1]
    else:
        if last != len(exons)-1 or read.reference_end > exons[-1][1]:
            return None
        edge = exons[i][0]
        over = edge-read.reference_start
        a, b = exons[i-1]
        intron = edge-b
        outer = read.cigartuples
    if not (1 <= over <= 3 and intron >= 20 and b-a >= 8
            and outer[0][0] == pysam.CSOFT_CLIP and outer[0][1] >= 8-over
            and outer[1][0] in (pysam.CMATCH, pysam.CEQUAL) and outer[1][1] >= over+8):
        return None
    # SEQ uses genomic orientation. Include the overrun in both comparisons.
    clip = outer[0][1]
    seq = read.query_sequence.upper()
    if minus:
        idx = len(seq)-clip-over
        query = seq[idx:idx+8]
        exon = genome.fetch(chrom, a, a+8).upper()
        retained = genome.fetch(chrom, edge, edge+8).upper()
        aligned = slice(0, over)
    else:
        idx = clip+over
        query = seq[idx-8:idx]
        exon = genome.fetch(chrom, b-8, b).upper()
        retained = genome.fetch(chrom, edge-8, edge).upper()
        aligned = slice(-over, None)
    if (query != exon or set(query+retained)-set("ACGT") or query[aligned] != retained[aligned]
            or sum(x != y for x, y in zip(query, retained)) < 2):
        return None
    return Rescue("fragment_partial", tx, i, 0 if minus else over, over if minus else 0)
