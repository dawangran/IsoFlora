"""Full annotated junction chains seen in UBs whose transcript remains ambiguous."""
from collections import Counter, defaultdict
import csv
import gzip
from itertools import groupby
import json

from . import chains, recall
from .features import _alignment


def _length(xs):
    return sum(y-x for x, y in xs)


def _nested(ann, strand, tx, read, evidence, clean):
    """The only complete model and every upstream extension must fit exactly."""
    from .sensitivity import Option

    if (evidence.size < 2 or evidence.five is None or not evidence.end or evidence.rescue
            or len(evidence.exact) < 2 or set(evidence.exact) != set(evidence.possible)
            or evidence.excluded or read.is_reverse != (strand == "+")
            or (evidence.end.signal and evidence.end.context != "clear")):
        return None
    xs = ann.transcript_exons[tx]
    size = _length(xs)
    left, right = read.reference_start-xs[0][0], xs[-1][1]-read.reference_end
    step = 1 if strand == "+" else -1
    d5, d3 = (left, right)[::step]
    if min(left, right) < 0 or d5 > 100 or d3 > 25 or (d5+d3)*5 > size:
        return None
    a = xs[::step]
    for rival in evidence.exact.keys()-{tx}:
        b = ann.transcript_exons[rival][::step]
        gap = a[0][0]-b[0][0] if step == 1 else b[0][1]-a[0][1]
        if (len(b) <= len(a) or b[1-len(a):] != a[1:] or gap < 500 or _length(b) < size+100):
            return None
    return Option(tx, "nested_peak", evidence.size, clean, left, size-right, False)


def rank(ann, p, evidence, hits, size, verified):
    """Verify a tie explicitly. The aligner's arbitrary primary label is not a vote."""
    if not verified:
        return "genome_check_failed"
    # Equal-score PAF rows can arrive in either order. A lower-scoring
    # primary must still lose, and every tied row must pass the same checks.
    hits = sorted(hits, key=lambda h: (-h.score, not h.primary))
    status = recall._rank(hits, size, limit=100, margin=0)
    if status != "passed":
        return status
    gene = ann.transcript_genes[p.tx]
    length = _length(ann.transcript_exons[p.tx])
    tied = set()
    for h in hits:
        gap = hits[0].score - h.score
        if h.tx not in evidence.exact:
            if gap < (8 if ann.transcript_genes[h.tx] == gene else 20):
                return "close_rival"
            continue
        if gap or h.tx in tied or h.strand != "+" or h.qspan*100 < 85*size or h.matches*100 < 88*h.length:
            return "inconsistent_tie"
        shift = _length(ann.transcript_exons[h.tx])-length if ann.gene_strands[gene] == "+" else 0
        if max(abs(h.start-p.start-shift), abs(h.stop-p.stop-shift)) > 25:
            return "other_interval"
        tied.add(h.tx)
    return "tie_verified" if tied == evidence.exact.keys() else "incomplete_tie"


def _support(index, cell, sites):
    """All site pairs from two molecules must be mutually close."""
    others, tails = set(), set()
    for points, (groups, tailed) in index.items():
        if all(abs(f-x) <= 8 and abs(e-y) <= 12 for f, e in sites for x, y in points):
            others.update(groups)
            tails.update(tailed)
    return len(others-{cell}), len(tails-{cell})


class Collector:
    def __init__(self, db, ann, nested):
        self.db, self.ann, self.nested = db, ann, nested
        self.seen = set()
        self.accepted = set()
        db.execute("CREATE TABLE observed(id INTEGER PRIMARY KEY, clean INTEGER)")

    def _full(self, e):
        return {tx for tx, i in e.exact.items()
                if i == 0 and len(self.ann.transcript_exons[tx]) == e.size+1}

    def add(self, read, gene, e, paths, rid, aln=None):
        from .consensus import _END_SLOP

        if (read.is_secondary or read.is_supplementary or read.has_tag("SA")
                or not any(op == 3 for op, _ in read.cigartuples)):
            return None
        if self.nested and not read.is_qcfail and 20 <= read.mapping_quality < 255:
            # An actual upstream junction vetoes inference even on a partial path.
            self.seen.update((gene, *j) for j in (aln or _alignment(read)).introns)
        if e.reason != "spliced" or len(e.possible) < 2 or not (full := self._full(e)):
            return None
        strand = self.ann.gene_strands[gene]
        aln = aln or _alignment(read)
        if (strand not in ("+", "-") or not chains._quality(read, aln, 30)
                or sum(b-a for a, b in aln.blocks)*100 < 85*read.query_length):
            return None
        for tx, i in self.ann.chain_matches(read.reference_name, aln.introns):
            xs = self.ann.transcript_exons[tx]
            if (self.ann.transcript_genes[tx] != gene and
                    max(xs[i][0]-read.reference_start, read.reference_end-xs[i+e.size][1]) <= _END_SLOP):
                return None
        clean = chains._clean(read, paths.genome)
        if clean < min(2, e.size):
            return None
        self.db.execute("INSERT INTO observed VALUES (?,?)", (rid, clean))
        if self.nested and len(full) == 1:
            return _nested(self.ann, strand, next(iter(full)), read, e, clean)

    def _blocked(self, gene, evidence, tx, assigned):
        for rival in set.union(*(set(e.exact) for e in evidence))-{tx}:
            xs = self.ann.transcript_exons[rival]
            # Junction immediately before the observed suffix, in RNA order.
            j = len(xs)-evidence[0].size-2 if self.ann.gene_strands[gene] == "+" else evidence[0].size
            if rival in assigned or (gene, xs[j][1], xs[j+1][0]) in self.seen:
                return True
        return False

    def _gene(self, gene, rows, assigned, writer):
        from .consensus import Evidence

        chrom, strand = self.ann.gene_contigs[gene], self.ann.gene_strands[gene]
        index = defaultdict(lambda: defaultdict(lambda: (set(), set())))
        records = []
        for key, group in groupby(rows, lambda r: r[:3]):
            copies = list(group)
            if any(r[4] is None for r in copies):
                continue
            evidence = [Evidence.decode(r[3]) for r in copies]
            full = sorted(set.intersection(*(self._full(e) for e in evidence)))
            if not full:
                continue
            xs = self.ann.transcript_exons[full[0]]
            introns = [(a[1], b[0]) for a, b in zip(xs, xs[1:])]
            chain = f"{gene}|{chrom}:{strand}:" + ",".join(f"{x}-{y}" for x, y in introns)
            row = [*key, chain, chrom, strand, json.dumps(introns), len(copies), json.dumps(full),
                   min(r[4] for r in copies)]
            tx, sites, reason = "", (), "chain_only"
            if len(full) == 1 and all(r[5] == "tie_verified" for r in copies):
                tx = full[0]
                sites = tuple(sorted({(e.five, e.end.position) for e in evidence}))
                if self._blocked(gene, evidence, tx, assigned):
                    reason = "longer_observed"
                elif any(max(v)-min(v) > tol for v, tol in zip(zip(*sites), (8, 12))):
                    reason = "discordant_ends"
                else:
                    reason = "pending"
                    cells, tails = index[tx][sites]
                    cells.add(key[0])
                    if all(e.end.signal for e in evidence):
                        tails.add(key[0])
            records.append((key, row, tx, sites, reason))
        # Freeze the raw observations before making any estimate. No propagation.
        for key, row, tx, sites, reason in records:
            other = tails = 0
            if reason == "pending":
                other, tails = _support(index[tx], key[0], sites)
                if other >= 2 and tails:
                    self.accepted.add(key)
                    reason = "nested_supported"
                else:
                    reason = "insufficient_groups"
            writer.writerow([*row, tx, json.dumps(sites), other, tails, reason])

    def finish(self, out):
        assigned = {r[0] for r in self.db.execute("SELECT DISTINCT tx FROM reads WHERE tx IS NOT NULL")}
        query = """SELECT cell,gene,ub,path,clean,status FROM reads
                   JOIN missing USING(cell,gene,ub) LEFT JOIN observed USING(id)
                   LEFT JOIN estimates USING(id) WHERE state='ambiguous' ORDER BY gene,cell,ub,id"""
        with gzip.open(out/"ambiguous_chains.tsv.gz", "wt", encoding="utf-8", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(("cell gene_id UB chain_id chrom strand introns reads full_candidates clean "
                        "proposed_tx sites other_groups tail_groups decision").split())
            for gene, rows in groupby(self.db.execute(query), lambda r: r[1]):
                self._gene(gene, rows, assigned, w)


def matrices(root, ann, cells, selected, columns, take, summary):
    from .matrix import _mex, _sparse

    counts, names = Counter(), {}
    with gzip.open(root/"ambiguous_chains.tsv.gz", "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            chain = r["chain_id"]
            counts[chain, r["cell"]] += 1
            names[chain] = ann.gene_names[r["gene_id"]]
    ids = sorted(names)
    labels = [(chain, f"{names[chain]}|{chain}") for chain in ids]
    mat = _sparse(counts, ids, columns)
    for layer, data, barcodes in (("raw", mat, cells), ("filtered", mat[:, take], selected)):
        _mex(root/"matrix"/layer/"ambiguous_chain", data, labels, barcodes, "Intron Chain")
        summary[layer]["observed_chains"] = int(data.sum())
