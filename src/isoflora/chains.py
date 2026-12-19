"""Check intact junctions in otherwise unsupported reads, without editing the BAM."""
import csv
import gzip
import json
import re

import pysam

from .ends import End, model_end, observe_end
from .features import _alignment
from .inputs import read_tags
from .rescue import Rescue

KINDS = ("chain_anchor", "chain_pair")
REASONS = ("short_exon_anchor", "split_genomic")


def _quality(read, aln, min_mapq):
    if (read.is_unmapped or read.is_qcfail or read.is_duplicate or not read.query_sequence
            or not min_mapq <= read.mapping_quality < 255 or not read.has_tag("NM")
            or any(op not in (0, 1, 2, 3, 4, 7, 8) for op, _ in read.cigartuples)
            or any(op == 4 for op, _ in read.cigartuples[1:-1])):
        return False
    matched = sum(b-a for a, b in aln.blocks)
    minimum = sum(n for op, n in read.cigartuples if op in (1, 2, 8))
    nm = read.get_tag("NM")
    return (matched >= 150 and aln.min_anchor >= 12 and isinstance(nm, int)
            and minimum <= nm and 10*nm <= matched)


def _clean(read, genome, skip=None):
    """Count junctions with twelve contiguous matching bases across the splice."""
    return sum(1 for _ in _matching_sites(read, genome, skip))


def _matching_sites(read, genome, skip=None):
    """Yield the zero-based junction positions passing the sequence check."""
    q, pos, j = 0, read.reference_start, 0
    ops = read.cigartuples
    for k, (op, n) in enumerate(ops):
        if op == pysam.CREF_SKIP:
            if j != skip and k and k+1 < len(ops) and all(
                    code in (pysam.CMATCH, pysam.CEQUAL) and size >= 6 for code, size in (ops[k-1], ops[k+1])):
                ref = (genome.fetch(read.reference_name, pos-6, pos) +
                       genome.fetch(read.reference_name, pos+n, pos+n+6)).upper()
                if (len(ref) == 12 and not set(ref)-set("ACGT")
                        and ref == read.query_sequence[q-6:q+6].upper()):
                    yield j
            j += 1
        if op in (0, 1, 4, 7, 8):
            q += n
        if op in (0, 2, 3, 7, 8):
            pos += n


def _points_to(read, other):
    """SA CIGAR may collapse introns and indels. Validate both spans against the real record."""
    if not read.has_tag("SA"):
        return False
    tag = read.get_tag("SA")
    if not isinstance(tag, str) or tag.count(";") != 1 or not tag.endswith(";"):
        return False
    fields = tag[:-1].split(",")
    if len(fields) != 6:
        return False
    chrom, start, strand, cigar, mq, nm = fields
    if (chrom, start, strand, mq, nm) != (other.reference_name, str(other.reference_start+1),
                                         "-" if other.is_reverse else "+", str(other.mapping_quality),
                                         str(other.get_tag("NM"))):
        return False
    if not re.fullmatch(r"(?:[1-9][0-9]{0,8}[MIDNS=X])+", cigar):
        return False
    ops = [(int(n), op) for n, op in re.findall(r"([0-9]+)([MIDNS=X])", cigar)]
    return (not any(op == "S" for n, op in ops[1:-1])
            and sum(n for n, op in ops if op in "M=XDN") == other.reference_length
            and sum(n for n, op in ops if op in "M=XI") == other.query_alignment_length
            and (ops[0][0] if ops[0][1] == "S" else 0) == other.query_alignment_start
            and (ops[-1][0] if ops[-1][1] == "S" else 0) == other.query_length-other.query_alignment_end)


def _pair(primary, other, gene, tx, ann, genome):
    from .consensus import _weak_anchors

    if (other is None or other.is_unmapped or primary.query_name != other.query_name
            or primary.reference_name != other.reference_name or primary.is_reverse == other.is_reverse
            or primary.query_length != other.query_length):
        return "missing_or_incompatible_segment"
    aln = _alignment(other)
    if (not _quality(other, aln, 20) or not _points_to(primary, other) or not _points_to(other, primary)
            or primary.get_forward_sequence() != other.get_forward_sequence()):
        return "segment_metadata_or_quality"
    try:
        if read_tags(primary) != read_tags(other):
            return "segment_tags"
    except ValueError:
        return "segment_tags"
    # Convert the second interval to the primary BAM SEQ orientation.
    size = primary.query_length
    a, b = primary.query_alignment_start, primary.query_alignment_end
    c, d = size-other.query_alignment_end, size-other.query_alignment_start
    overlap = max(0, min(b, d)-max(a, c))
    if overlap > 12 or (b-a+d-c-overlap)*100 < size*85:
        return "segment_coverage"
    if (not aln.introns or _weak_anchors(other.cigartuples) != []
            or ann.eligible_genes(other.reference_name, aln.blocks) != [gene]
            or not _clean(other, genome)):
        return "segment_anchors"
    exons = ann.transcript_exons[tx]
    if not any(t == tx and other.reference_start >= exons[i][0]
               and other.reference_end <= exons[i+len(aln.introns)][1]
               for t, i in ann.chain_matches(other.reference_name, aln.introns)):
        return "segment_path"
    return None


def inspect(read, gene, ann, genome, other):
    """Return rejection or a proposal. The primary must cover one full, unique chain."""
    from .consensus import _weak_anchors

    aln = _alignment(read)
    chain = aln.introns
    n = len(chain)
    if n < 2 or not _quality(read, aln, 30):
        return "primary_quality", None
    matches = ann.chain_matches(read.reference_name, chain)
    first = next(matches, None)
    if not first or next(matches, None) or first[1] or ann.transcript_genes[first[0]] != gene:
        return "nonunique_or_missing_chain", None
    tx = first[0]
    exons = ann.transcript_exons[tx]
    if (len(exons) != n+1 or read.reference_start < exons[0][0] or read.reference_end > exons[-1][1]):
        return "partial_or_overrun", None
    tail = observe_end(read, ann.gene_strands[gene], genome)
    if not tail or (tail.signal and (tail.context != "clear" or abs(tail.position-model_end(ann, tx)) > 50)):
        return "end_conflict", None
    weak = _weak_anchors(read.cigartuples)
    j = None
    if read.has_tag("SA"):
        if weak != []:
            return "weak_primary", None
        failure = _pair(read, other, gene, tx, ann, genome)
        if failure:
            return failure, None
        proposal = Rescue("chain_pair", tx, 0)
    else:
        if (not weak or len(weak) != 1 or weak[0][1] > 16 or n < 3
                or 100*sum(b-a for a, b in aln.blocks) < 85*read.query_length):
            return "weak_or_short", None
        j = weak[0][0]
        # Ignore the weak site entirely, including the spacing between intact runs.
        rivals = [{t for t, _ in ann.chain_matches(read.reference_name, run)}
                  for run in (chain[:j], chain[j+1:]) if run]
        if set.intersection(*rivals) != {tx}:
            return "rival_without_weak_site", None
        proposal = Rescue("chain_anchor", tx, 0, 0, 0, j, *chain[j], *chain[j])
    clean = _clean(read, genome, j)
    if clean < 2:
        return "insufficient_exact_flanks", None
    return "proposed", (proposal, tail, n, clean)


class Review:
    """Spool only relevant records. A supplementary alignment may precede its primary."""
    def __init__(self, db, ann):
        self.db = db
        self.ann = ann
        self.header = None
        db.execute("CREATE TABLE segments(name TEXT PRIMARY KEY, sam TEXT)")
        db.execute("CREATE TABLE rejected(id INTEGER PRIMARY KEY, sam TEXT NOT NULL)")
        db.execute("CREATE TABLE suggestions(id INTEGER PRIMARY KEY, proposal TEXT NOT NULL)")

    def add(self, read, rid=None):
        if rid is None:
            self.db.execute("""INSERT INTO segments VALUES(?,?)
                            ON CONFLICT(name) DO UPDATE SET sam=NULL""",
                            (read.query_name, read.to_string()))
        else:
            self.header = read.header
            self.db.execute("INSERT INTO rejected VALUES(?,?)", (rid, read.to_string()))

    def evaluate(self, out, genome, sensitivity=None):
        with gzip.open(out/"chain_checks.tsv.gz", "wt", encoding="utf-8", newline="", compresslevel=3) as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow("read_id cell gene_id UR reason status kind candidate_tx junctions clean_junctions".split())
            for rid, sam, name, cell, gene, ur in self.db.execute(
                    "SELECT id,sam,name,cell,gene,ur FROM rejected JOIN reads USING(id) ORDER BY id"):
                a = pysam.AlignedSegment.fromstring(sam, self.header)
                pair = a.has_tag("SA")
                other = self.db.execute("SELECT sam FROM segments WHERE name=?", (a.query_name,)).fetchone()
                b = pysam.AlignedSegment.fromstring(other[0], self.header) if other and other[0] else None
                if sensitivity and pair:
                    sensitivity.segment(a, b, gene, genome, rid)
                status, result = inspect(a, gene, self.ann, genome, b)
                if other and not pair:
                    status, result = "unexpected_supplement", None
                if result:
                    self.db.execute("INSERT INTO suggestions VALUES(?,?)", (rid, json.dumps(result)))
                writer.writerow([name, cell, gene, ur, REASONS[int(pair)], status,
                                 *([*result[0][:2], *result[2:]] if result else [None]*4)])

    def decide(self, rows, evidence, support):
        from .consensus import Evidence

        if not all(e.reason in REASONS and not e.exact for e in evidence):
            return None
        votes = []
        for (rid, _, _), e in zip(rows, evidence, strict=True):
            record = self.db.execute("SELECT proposal FROM suggestions WHERE id=?", (rid,)).fetchone()
            if not record:
                return None
            raw, end, size, _ = json.loads(record[0])
            rescue = Rescue(*raw)
            if ((e.rescue and e.rescue.candidate_tx != rescue.candidate_tx)
                    or (e.splice and e.splice.rescue.candidate_tx != rescue.candidate_tx)):
                return None
            votes.append(Evidence(e.reason, {}, e.possible, size, rescue=rescue, end=End(*end)))
        tx = votes[0].rescue.candidate_tx
        if len({v.rescue[:2] for v in votes}) != 1 or not support.compatible(tx, votes):
            return None
        return tx, votes
