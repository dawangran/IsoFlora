"""Alternative evidence for one local discrepancy after ordinary splice rescue."""
import csv
import gzip
import json
from typing import NamedTuple

import pysam

from .chains import _clean, _quality
from .ends import End, model_end, observe_end
from .features import _alignment
from .rescue import Rescue, _distance
from .splice import _MOTIFS, _placements, _segment

KINDS = ("path_shift", "path_prefix", "path_outer")


class Proposal(NamedTuple):
    rescue: Rescue
    tail: End
    size: int
    start: int
    stop: int
    clean: int
    needs_groups: bool
    intron_edits: int | None = None
    upstream_edits: int | None = None


def _prefix(read, genome, exons, i, last, minus, over):
    """Compare the same eight query bases with a spliced and an unspliced prefix."""
    outer = read.cigartuples[::-1] if minus else read.cigartuples
    if (outer[0][0] != pysam.CSOFT_CLIP or outer[0][1]+over < 8
            or outer[1][0] not in (pysam.CMATCH, pysam.CEQUAL) or outer[1][1] < over+6):
        return None
    chrom = read.reference_name
    sequence = read.query_sequence
    if minus:
        edge = exons[last][1]
        a, b = exons[last+1]
        if a-edge < 20 or b-a < 8:
            return None
        seq = sequence[::-1]
        exon = genome.fetch(chrom, a, a+8)[::-1]
        intron = genome.fetch(chrom, edge, edge+8)[::-1]
    else:
        edge = exons[i][0]
        a, b = exons[i-1]
        if edge-b < 20 or b-a < 8:
            return None
        seq = sequence
        exon = genome.fetch(chrom, b-8, b)
        intron = genome.fetch(chrom, edge-8, edge)
    q = outer[0][1]+over
    query, exon, intron = seq[q-8:q].upper(), exon.upper(), intron.upper()
    if (set(query+exon+intron)-set("ACGT") or len(exon) != 8 or len(intron) != 8
            or query[-over:] != intron[-over:]):
        return None
    old, new = _distance(query, intron), _distance(query, exon)
    return (old, new) if new <= 1 and old-new >= 2 else None


def _shift(read, genome, strand, raw, corrected):
    """Hold outer anchors fixed and require a decrease of at least two edits."""
    x, y = raw
    a, b = corrected
    if min(y-x, b-a) < 20 or max(abs(x-a), abs(y-b)) > 20:
        return None
    lo, hi = min(x, a)-16, max(y, b)+16
    if lo < read.reference_start or hi > read.reference_end:
        return None
    query = _segment(read, lo, hi, raw)
    if not query:
        return None

    def seq(u, v):
        return genome.fetch(read.reference_name, u, v).upper()

    if seq(a, a+2)+seq(b-2, b) not in _MOTIFS[strand]:
        return None
    original = seq(lo, x)+seq(y, hi)
    revised = seq(lo, a)+seq(b, hi)
    if set(query+original+revised)-set("ACGT"):
        return None
    old, new = _distance(query, original), _distance(query, revised)
    return (old, new) if old-new >= 2 and new <= 6 else None


def inspect(read, gene, paths, aln=None):
    """Count structural rivals before considering end quality or alignment scores."""
    ann, genome = paths.ann, paths.genome
    chrom = read.reference_name
    strand = ann.gene_strands[gene]
    aln = aln or _alignment(read)
    chain = aln.introns
    n = len(chain)
    if (n < 2 or strand not in _MOTIFS or read.has_tag("SA") or not _quality(read, aln, 30)
            or 100*sum(b-a for a, b in aln.blocks) < 85*read.query_length):
        return "quality_or_short", None
    missing = [k for k, pair in enumerate(chain) if next(ann.chain_matches(chrom, [pair]), None) is None]
    if len(missing) > 1 or (missing and n < 3):
        return "insufficient_intact_sites", None
    j = missing[0] if missing else None
    placements = []
    for tx, offset in _placements(ann, chrom, chain, j, False):
        xs = ann.transcript_exons[tx]
        if j is not None:
            u, v = xs[offset+j][1], xs[offset+j+1][0]
            if max(abs(u-chain[j][0]), abs(v-chain[j][1])) > 20:
                continue
        left = max(0, xs[offset][0]-read.reference_start)
        right = max(0, read.reference_end-xs[offset+n][1])
        if max(left, right) <= 20:
            placements.append((tx, offset, left, right))
    if len(placements) != 1:
        return "structural_rival" if placements else "no_placement", None
    tx, i, left, right = placements[0]
    if ann.transcript_genes[tx] != gene or (left and right):
        return "gene_or_both_ends", None
    xs = ann.transcript_exons[tx]
    last = i+n
    minus = strand == "-"
    tail = observe_end(read, strand, genome)
    if tail.signal and (tail.context != "clear" or abs(tail.position-model_end(ann, tx)) > 50):
        return "end_conflict", None
    clean = _clean(read, genome, j)
    if clean < 2:
        return "weak_flanks", None
    full = i == 0 and last+1 == len(xs)
    need = not full or clean < 3
    scores = ()
    if j is not None:
        if left or right:
            return "combined_changes", None
        # A missed exon can also explain one apparent extra-long splice.
        for rival, offset in _placements(ann, chrom, chain, j, True):
            rx = ann.transcript_exons[rival]
            if (abs(rx[offset+j][1]-chain[j][0]) <= 20 and
                    abs(rx[offset+j+2][0]-chain[j][1]) <= 20):
                return "possible_skipped_exon", None
        site = xs[i+j][1], xs[i+j+1][0]
        gain = _shift(read, genome, strand, chain[j], site)
        if not gain:
            return "no_local_gain", None
        rescue = Rescue("path_shift", tx, i, 0, 0, j, *chain[j], *site, *gain)
    elif (left and i) or (right and last+1 < len(xs)):
        over = right if minus else left
        if not 1 <= over <= 3:
            return "internal_boundary", None
        scores = _prefix(read, genome, xs, i, last, minus, over)
        if not scores:
            return "no_prefix_gain", None
        rescue = Rescue("path_prefix", tx, i, left, right)
    else:
        if not 1 <= max(left, right) <= 10:
            return "outer_boundary", None
        rescue = Rescue("path_outer", tx, i, left, right)
    start = sum(b-a for a,b in xs[:i]) + max(0, read.reference_start-xs[i][0])
    stop = sum(b-a for a,b in xs[:last+1]) - max(0, xs[last][1]-read.reference_end)
    return "candidate", Proposal(rescue, tail, n, start, stop, clean, need, *scores)


def compete(hits, size, proposal, genes):
    from .recall import _rank

    status = _rank(hits, size, limit=100, margin=8)
    if status != "passed":
        return status
    top = hits[0]
    if top.tx != proposal.rescue.candidate_tx:
        return "other_model"
    if any(genes[h.tx] != genes[top.tx] and top.score-h.score < 20 for h in hits[1:]):
        return "other_gene_close"
    if max(abs(top.start-proposal.start), abs(top.stop-proposal.stop)) > 25:
        return "other_interval"
    return "passed"


class Review:
    """Use the splice remaps without changing earlier decisions or recording shifted support."""
    def __init__(self, db, ann):
        self.db = db
        self.ann = ann
        db.execute("""CREATE TABLE projections(id INTEGER PRIMARY KEY,status TEXT,proposal TEXT,
                    other_groups INTEGER)""")

    def add(self, read, gene, paths, rid, aln=None):
        status, p = inspect(read, gene, paths, aln=aln)
        self.db.execute("INSERT INTO projections VALUES(?,?,?,NULL)", (rid, status, json.dumps(p) if p else None))
        return p

    def rank(self, rid, hits, size, verified):
        row = self.db.execute("SELECT proposal FROM projections WHERE id=?", (rid,)).fetchone()
        if not row or not row[0]:
            return
        p = self.decode(row[0])
        status = compete(hits, size, p, self.ann.transcript_genes)
        if not verified:
            status = "genome_check_failed"
        self.db.execute("UPDATE projections SET status=? WHERE id=?", (status, rid))

    @staticmethod
    def decode(data):
        rescue, tail, *fields = json.loads(data)
        return Proposal(Rescue(*rescue), End(*tail), *fields)

    def decide(self, cell, rows, support):
        from .consensus import Evidence

        votes = []
        for rid, _, payload in rows:
            row = self.db.execute("SELECT proposal FROM projections WHERE id=? AND status='passed'", (rid,)).fetchone()
            if row is None:
                return None
            # Earlier deferred votes may have been suppressed on a mixed UMI.
            e = Evidence.decode(payload)
            p = self.decode(row[0])
            tx = p.rescue.candidate_tx
            other = support.other_groups(tx, cell)
            self.db.execute("UPDATE projections SET other_groups=? WHERE id=?", (other, rid))
            if ((p.needs_groups and other < 2) or (e.rescue and e.rescue.candidate_tx != tx)
                    or (e.splice and e.splice.rescue.candidate_tx != tx)):
                return None
            votes.append(Evidence(e.reason, {}, e.possible, p.size, rescue=p.rescue, end=p.tail))
        if len({e.rescue[:2] for e in votes}) != 1 or not support.compatible(tx, votes):
            return None
        return tx, votes

    def export(self, out):
        with gzip.open(out/"path_checks.tsv.gz","wt",encoding="utf-8",newline="", compresslevel=3) as f:
            writer = csv.writer(f, delimiter="\t",lineterminator="\n")
            writer.writerow(("read_id cell gene_id UB status kind candidate_tx clean_junctions needs_groups "
                             "intron_edits upstream_edits other_groups final_status accepted").split())
            for name,cell,gene,ub,status,data,other,ts in self.db.execute(
                    """SELECT name,cell,gene,ub,status,proposal,other_groups,ts FROM projections
                       JOIN reads USING(id) ORDER BY id"""):
                if status == "candidate":
                    raise ValueError("Unranked path candidate")
                p = self.decode(data) if data else None
                fields = [*p.rescue[:2],p.clean,int(p.needs_groups),p.intron_edits,p.upstream_edits] if p else [None]*6
                writer.writerow([name,cell,gene,ub,status,*fields,other,ts,int(ts.startswith("rescued_path_"))])
