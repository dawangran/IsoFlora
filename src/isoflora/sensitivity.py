"""Nested sensitivity estimates. Never alter the consensus ledger or use estimates as support."""
from collections import Counter, defaultdict
import csv
import gzip
from itertools import groupby
import json
from typing import NamedTuple

from . import chains, comprehensive, edges, observed, splice
from .ends import model_end, observe_end
from .features import _alignment
from .rescue import _distance

# Separate labels keep these estimates out of the direct and concordant layers.
EXTENDED = ("clipped", "intact", "outer", "context")
KINDS = ("near", "boundary", "anchor", "mono", "exon", "paired", "edge", "nested_peak") + EXTENDED + comprehensive.KINDS
REASONS = ("incompatible_path", "short_exon_anchor", "uninformative_exon", "low_query_coverage", "split_genomic")


class Option(NamedTuple):
    tx: str
    kind: str
    size: int
    clean: int
    start: int
    stop: int
    partial: bool
    junction: int | None = None
    observed_edits: int | None = None
    model_edits: int | None = None


def _local(read, genome, strand, raw, corrected):
    """Compare the original and annotated junction on identical query bases."""
    x, y = raw
    a, b = corrected
    lo, hi = min(x, a) - 12, max(y, b) + 12
    if min(y-x, b-a) < 20 or lo < read.reference_start or hi > read.reference_end:
        return None
    seq = splice._segment(read, lo, hi, raw)
    if not seq:
        return None

    def ref(u, v):
        return genome.fetch(read.reference_name, u, v).upper()

    if ref(a, a+2) + ref(b-2, b) not in splice._MOTIFS[strand]:
        return None
    old = ref(lo, x) + ref(y, hi)
    new = ref(lo, a) + ref(b, hi)
    if set(seq+old+new) - set("ACGT"):
        return None
    before, after = _distance(seq, old), _distance(seq, new)
    if after > 6:
        return None
    return before, after


def _unique(paths, read, gene, chain, skip):
    """Retain partial and opposite-strand competitors even when they cannot win."""
    ann, chrom = paths.ann, read.reference_name
    if chain:
        candidates = splice._placements(ann, chrom, chain, skip, False)
    else:
        candidates = ((t, i) for t in paths.by_gene[gene]
                      for i in range(len(ann.transcript_exons[t])))
    found = None
    for tx, i in candidates:
        exons = ann.transcript_exons[tx]
        if skip is not None:
            j = i + skip
            a, b = chain[skip]
            if max(abs(exons[j][1]-a), abs(exons[j+1][0]-b)) > 6:
                continue
        left = max(0, exons[i][0]-read.reference_start)
        right = max(0, read.reference_end-exons[i+len(chain)][1])
        if max(left, right) > 20:
            continue
        if found is not None:
            return None
        found = tx, i, left, right
    return found


def inspect(read, gene, reason, paths, aln=None):
    from .consensus import _weak_anchors

    ann, genome = paths.ann, paths.genome
    strand = ann.gene_strands[gene]
    aln = aln or _alignment(read)
    chain = aln.introns
    n = len(chain)
    matched = sum(b-a for a, b in aln.blocks)
    if (strand not in splice._MOTIFS or read.has_tag("SA") or not read.query_sequence
            or read.is_qcfail or read.is_duplicate or not 25 <= read.mapping_quality < 255
            or not read.has_tag("NM") or matched < 150 or matched*100 < 85*read.query_length
            or not isinstance(read.get_tag("NM"), int)
            or not sum(k for op, k in read.cigartuples if op in (1, 2, 8)) <= read.get_tag("NM") <= matched//10
            or any(op not in (0, 1, 2, 3, 4, 7, 8) for op, _ in read.cigartuples)
            or any(op == 4 for op, _ in read.cigartuples[1:-1])):
        return "quality", None
    if n == 1 or aln.min_anchor < 5:
        return "short_chain_or_exon", None
    missing = [k for k, pair in enumerate(chain)
               if next(ann.chain_matches(read.reference_name, [pair]), None) is None]
    if len(missing) > 1:
        return "multiple_changes", None
    skip = missing[0] if missing else None
    match = _unique(paths, read, gene, chain, skip)
    if not match:
        return "no_unique_path", None
    tx, i, left, right = match
    exons = ann.transcript_exons[tx]
    last = i+n
    partial = i != 0 or last+1 != len(exons)
    if ann.transcript_genes[tx] != gene or (left and right):
        return "gene_or_ends", None
    if (left and i) or (right and last+1 < len(exons)):
        return "internal_overhang", None
    tail = observe_end(read, strand, genome)
    if tail.signal and (tail.context != "clear" or abs(tail.position-model_end(ann, tx)) > 50):
        return "end_conflict", None
    clean = chains._clean(read, genome, skip)
    if n and clean < (2 if partial else 1):
        return "insufficient_flanks", None
    edits = ()
    if not n:
        kind = "exon" if partial else "mono"
        if (max(left, right) > 10 or (partial and (left or right))
                or (matched-left-right)*2 < exons[i][1]-exons[i][0]):
            return "exon_coverage", None
    elif skip is not None:
        kind = "near"
        if left or right or _weak_anchors(read.cigartuples) != []:
            return "combined_changes", None
        raw = chain[skip]
        for rival, offset in splice._placements(ann, read.reference_name, chain, skip, True):
            xs = ann.transcript_exons[rival]
            if (abs(xs[offset+skip][1]-raw[0]) <= 20 and
                    abs(xs[offset+skip+2][0]-raw[1]) <= 20):
                return "possible_skipped_exon", None
        site = exons[i+skip][1], exons[i+skip+1][0]
        edits = _local(read, genome, strand, raw, site)
        if edits is None:
            return "local_mismatch", None
    elif reason == "short_exon_anchor":
        kind = "anchor"
        if left or right or clean < 2:
            return "weak_anchor", None
    else:
        kind = "boundary"
        if not left and not right:
            return "not_boundary", None
    start = sum(b-a for a, b in exons[:i]) + max(0, read.reference_start-exons[i][0])
    stop = sum(b-a for a, b in exons[:last+1]) - max(0, exons[last][1]-read.reference_end)
    return "candidate", Option(tx, kind, n, clean, start, stop, partial, skip, *edits)


def _context_site(ann, chrom, chain, tx):
    """One junction may exist elsewhere but be absent in the observed context."""
    xs = ann.transcript_exons[tx]
    changed = [j for j, pair in enumerate(chain) if pair != (xs[j][1], xs[j+1][0])]
    if len(changed) != 1:
        return None
    j, = changed
    u, v = chain[j]
    for rival, i in splice._placements(ann, chrom, chain, j, True):
        rs = ann.transcript_exons[rival]
        if abs(rs[i+j][1]-u) <= 20 and abs(rs[i+j+2][0]-v) <= 20:
            return None
    return j


def extend(read, gene, reason, paths, status, aln=None):
    """Revisit rejected paths only. Require a unique full model before remapping."""
    from .consensus import _weak_anchors

    if reason not in ("low_query_coverage", "short_exon_anchor", "incompatible_path"):
        return None
    ann, genome, chrom = paths.ann, paths.genome, read.reference_name
    strand = ann.gene_strands[gene]
    if (strand not in splice._MOTIFS or read.has_tag("SA") or read.is_secondary
            or read.is_supplementary or read.is_qcfail or read.is_duplicate
            or not read.query_sequence or not 30 <= read.mapping_quality < 255
            or not read.has_tag("NM")
            or any(op not in (0, 1, 2, 3, 4, 7, 8) for op, _ in read.cigartuples)
            or any(op == 4 for op, _ in read.cigartuples[1:-1])):
        return None
    aln = aln or _alignment(read)
    chain = aln.introns
    n = len(chain)
    matched = sum(b-a for a, b in aln.blocks)
    nm = read.get_tag("NM")
    minimum = sum(k for op, k in read.cigartuples if op in (1, 2, 8))
    if (not n or aln.min_anchor < 8 or matched < 150 or not isinstance(nm, int)
            or nm < minimum or nm*100 > matched*12
            or matched*2 < read.query_length):
        return None
    # Count partial, antisense and cross-gene rivals before testing full length.
    exact = list(ann.chain_matches(chrom, chain))
    context = not exact
    if context:
        if (status != "no_unique_path" or reason != "incompatible_path" or n < 3
                or any(next(ann.chain_matches(chrom, [site]), None) is None for site in chain)):
            return None
        rivals = list(ann.near_chain_matches(chrom, chain))
    else:
        rivals = exact
    if len(rivals) != 1:
        return None
    tx, i = rivals[0]
    xs = ann.transcript_exons[tx]
    if i or len(xs) != n+1 or ann.transcript_genes[tx] != gene:
        return None
    left, right = xs[0][0]-read.reference_start, read.reference_end-xs[-1][1]
    over = max(0, left, right)
    if min(left, right) > 0 or over > 50:
        return None
    weak = _weak_anchors(read.cigartuples)
    tail = observe_end(read, strand, genome)
    if tail.signal and (tail.context != "clear" or abs(tail.position-model_end(ann, tx)) > 50):
        return None
    skip, edits = None, ()
    if matched*100 < 85*read.query_length:
        # Never cut the read. Both full-query remaps must reproduce this interval.
        qlo, qhi = read.query_alignment_start, read.query_alignment_end
        if (reason != "low_query_coverage" or context or over or weak != [] or n < 2
                or matched < 300 or nm*10 > matched
                or min(qlo, read.query_length-qhi) > 30 or matched*10 < 9*(qhi-qlo)):
            return None
        kind = "clipped"
    elif context:
        if over or weak != [] or nm*10 > matched:
            return None
        skip = _context_site(ann, chrom, chain, tx)
        if skip is None:
            return None
        site = xs[skip][1], xs[skip+1][0]
        edits = _local(read, genome, strand, chain[skip], site)
        if edits is None or edits[1] > edits[0]+3:
            return None
        kind = "context"
    elif reason == "short_exon_anchor":
        if over or not weak or len(weak) != 1 or weak[0][1] > 24 or n < 3:
            return None
        kind = "intact"
    elif reason == "incompatible_path" and over and weak == []:
        if nm*10 > matched or (n == 1 and over > 10):
            return None
        kind = "outer"
    else:
        return None
    clean = chains._clean(read, genome, weak[0][0] if weak else skip)
    if clean < min(n, 2):
        return None
    start = max(0, -left)
    stop = sum(b-a for a, b in xs) - max(0, -right)
    return Option(tx, kind, n, clean, start, stop, False, skip, *edits)


def paired(read, other, gene, ann, genome):
    """Intersect two real alignments, never bridge their unobserved interval."""
    from .consensus import _weak_anchors

    if not other or not read.has_tag("SA"):
        return "missing_pair", None
    aln = _alignment(read)
    if (not chains._quality(read, aln, 30) or not aln.introns
            or _weak_anchors(read.cigartuples) != []
            or ann.eligible_genes(read.reference_name, aln.blocks) != [gene]):
        return "pair_quality", None
    clean = chains._clean(read, genome)
    if not clean:
        return "pair_flanks", None
    if other.is_unmapped or other.reference_name != read.reference_name:
        return "different_locus", None
    # Slop only protects alternative models, never makes them eligible.
    def compatible(r, path):
        return {tx for tx, i in ann.chain_matches(r.reference_name, path)
                if r.reference_start >= ann.transcript_exons[tx][i][0]-20
                and r.reference_end <= ann.transcript_exons[tx][i+len(path)][1]+20}

    mate = _alignment(other)
    if not mate.introns:
        return "unspliced_partner", None
    common = compatible(read, aln.introns) & compatible(other, mate.introns)
    if len(common) != 1:
        return "pair_rival_or_missing", None
    choices = []
    for tx, i in ann.chain_matches(read.reference_name, aln.introns):
        xs = ann.transcript_exons[tx]
        if (ann.transcript_genes[tx] != gene or read.reference_start < xs[i][0]
                or read.reference_end > xs[i+len(aln.introns)][1]):
            continue
        if chains._pair(read, other, gene, tx, ann, genome) is None:
            choices.append(tx)
    if len(choices) != 1:
        return "pair_incompatible_or_ambiguous", None
    return "paired", Option(choices[0], "paired", len(aln.introns), clean, 0, 0, True)


def rank(option, hits, size, genes, verified):
    from .recall import _rank

    if not verified:
        return "genome_failed"
    if size is None:
        return "query_interval"
    margin = 20 if not option.size else 8 if option.kind in ("boundary", "edge", *EXTENDED, *comprehensive.KINDS) else 1
    status = _rank(hits, size, limit=100, margin=margin)
    if status not in ("passed", "orientation_or_rank"):
        return status
    top = hits[0]
    if status == "orientation_or_rank":
        # Chaining rank and alignment score can differ. Require a unique forward
        # primary in the same gene and a strictly separated, high-coverage best AS.
        primary = next(h for h in hits if h.primary)
        if (option.kind not in ("near", "anchor", "edge") or top.primary or top.strand != "+"
                or primary.strand != "+" or genes[primary.tx] != genes[top.tx]
                or top.score <= 0 or top.score-hits[1].score < 8 or top.qspan*100 < 85*size
                or top.matches*100 < 88*top.length):
            return status
        status = "secondary_lead"
    if top.tx != option.tx or max(abs(top.start-option.start), abs(top.stop-option.stop)) > 25:
        return "other_target"
    if any(genes[h.tx] != genes[top.tx] and top.score-h.score < 20 for h in hits[1:]):
        return "other_gene_close"
    return status


def select(votes, other):
    """All copies must agree. Only directly counted molecules provide witnesses."""
    if not votes or any(p is None for p, _ in votes):
        return "missing_copy"
    if len({(p.tx, p.kind) for p, _ in votes}) != 1:
        return "copy_conflict"
    if any(p.partial and p.kind != "paired" for p, _ in votes) and other < 2:
        return "insufficient_groups"
    if votes[0][0].kind == "nested_peak":
        return "sensitive"
    if votes[0][0].kind in comprehensive.KINDS:
        kind = votes[0][0].kind
        if kind == "c4_prefix" or (kind != "single_span" and any(p.clean < 2 for p, _ in votes)):
            if other < 2:
                return "insufficient_groups"
        return "sensitive"
    if votes[0][0].kind == "edge":
        if other < 2 and any(p.clean < 2 for p, _ in votes):
            return "insufficient_groups"
        return "sensitive"
    if votes[0][0].kind in EXTENDED:
        if other < 2:
            return "insufficient_groups"
        return "sensitive"
    if any(p.kind in ("anchor", "paired", "mono", "exon") or p.clean < 2
           or (margin is not None and margin < 8)
           or (p.junction is not None and p.model_edits > p.observed_edits)
           for p, margin in votes):
        return "sensitive"
    return "concordant"


class Review:
    """Keep proposals distinct from the records driving cell calls and direct evidence."""
    extended_kinds = EXTENDED
    additional_kinds = comprehensive.KINDS

    def __init__(self, db, ann, extended_c4=False, infer_nested=False):
        self.observed = observed.Collector(db, ann, infer_nested) if extended_c4 else None
        self.extended_c4 = extended_c4
        self.db = db
        self.ann = ann
        db.execute("CREATE TABLE estimates(id INTEGER PRIMARY KEY, status TEXT, option TEXT, margin INTEGER)")

    def _save(self, rid, status, option):
        self.db.execute("INSERT INTO estimates VALUES (?,?,?,NULL)",
                        (rid, status, json.dumps(option) if option else None))

    def add(self, read, gene, evidence, paths, rid, aln=None):
        if self.observed:
            option = self.observed.add(read, gene, evidence, paths, rid, aln=aln)
            if option:
                self._save(rid, "candidate", option)
                return option
        if evidence.reason == "spliced" and len(evidence.possible) > 1:
            status, option = edges.evaluate(read, gene, evidence, paths, aln=aln)
            self._save(rid, status, option)
            return option
        if evidence.reason not in REASONS:
            return None
        if evidence.reason == "split_genomic":
            # Defer the final decision until supplementary records have been collected.
            option = comprehensive.propose(read, gene, evidence.reason, paths, aln=aln) if self.extended_c4 else None
            if option:
                self._save(rid, "candidate", option)
            return option
        if evidence.reason == "low_query_coverage":
            status, option = "low_query_coverage", None
        else:
            status, option = inspect(read, gene, evidence.reason, paths, aln=aln)
        if not option:
            option = extend(read, gene, evidence.reason, paths, status, aln=aln)
            if not option and self.extended_c4:
                option = comprehensive.propose(read, gene, evidence.reason, paths, aln=aln)
            if option:
                status = "candidate"
        self._save(rid, status, option)
        return option

    def segment(self, read, other, gene, genome, rid):
        status, option = paired(read, other, gene, self.ann, genome)
        if self.extended_c4:
            # The original paired rule takes precedence. A prefix is never a vote on its own.
            row = self.db.execute("SELECT option FROM estimates WHERE id=?", (rid,)).fetchone()
            if row:
                if not option:
                    valid = comprehensive.confirm_prefix(read, other, self.ann, gene)
                    self.db.execute("UPDATE estimates SET status=? WHERE id=? AND status='awaiting_partner'",
                                    ("passed" if valid else "invalid_partner", rid))
                    return
                self.db.execute("DELETE FROM estimates WHERE id=?", (rid,))
        self._save(rid, status, option)

    def compete(self, rid, hits, size, verified):
        row = self.db.execute("SELECT option FROM estimates WHERE id=?", (rid,)).fetchone()
        if not row or not row[0]:
            return
        option = Option(*json.loads(row[0]))
        if option.kind == "nested_peak":
            from .consensus import Evidence
            path, = self.db.execute("SELECT path FROM reads WHERE id=?", (rid,)).fetchone()
            status = observed.rank(self.ann, option, Evidence.decode(path), hits, size, verified)
        else:
            status = rank(option, hits, size, self.ann.transcript_genes, verified)
        if option.kind == "c4_prefix" and status == "passed":
            status = "awaiting_partner"
        margin = hits[0].score-hits[1].score if len(hits)>1 else None
        self.db.execute("UPDATE estimates SET status=?,margin=? WHERE id=?", (status, margin, rid))

    def export(self, out):
        from .consensus import Evidence

        groups = defaultdict(set)
        with gzip.open(out/"end_evidence.tsv.gz", "rt", encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                if row["full_exact_chain"] == "1" and row["status"] in ("near", "no_signal"):
                    groups[row["transcript_id"]].add(row["cell"])
        self.db.execute("CREATE TABLE missing(cell, gene, ub, state, PRIMARY KEY(cell,gene,ub)) WITHOUT ROWID")
        with gzip.open(out/"molecules.tsv.gz", "rt", encoding="utf-8") as f:
            self.db.executemany("INSERT INTO missing VALUES (?,?,?,?)",
                                ((r["cell"], r["gene_id"], r["UB"], r["status"]) for r in csv.DictReader(f, delimiter="\t")
                                 if r["status"] in ("unsupported", "ambiguous") and not r["transcript_id"]))
        if self.observed:
            self.observed.finish(out)
        query = """SELECT cell,gene,ub,name,path,status,option,margin,state FROM reads
                   JOIN missing USING(cell,gene,ub) LEFT JOIN estimates USING(id)
                   ORDER BY gene,cell,ub,id"""
        with (gzip.open(out/"sensitivity_checks.tsv.gz", "wt", encoding="utf-8", newline="", compresslevel=3) as checks,
              gzip.open(out/"sensitivity_additions.tsv.gz", "wt", encoding="utf-8", newline="", compresslevel=3) as added):
            w = csv.writer(checks, delimiter="\t", lineterminator="\n")
            w.writerow(["cell", "gene_id", "UB", "read_id", "reason", "status", *Option._fields,
                        "tx_margin", "decision"])
            a = csv.writer(added, delimiter="\t", lineterminator="\n")
            a.writerow("cell gene_id UB transcript_id kind reads tier other_full_groups raw_better".split())
            for key, rows in groupby(self.db.execute(query), lambda r: r[:3]):
                votes, details = [], []
                for _, _, _, name, payload, status, raw, margin, state in rows:
                    if status == "candidate":
                        raise ValueError("Sensitivity candidate was never ranked")
                    e = Evidence.decode(payload)
                    p = Option(*json.loads(raw)) if raw else None
                    if status == "tie_verified" and key in self.observed.accepted:
                        status = "nested_supported"
                    if p and ((p.kind in ("edge", "nested_peak")) != (state == "ambiguous")):
                        status = "incompatible_state"
                    if p and ((e.rescue and e.rescue.candidate_tx != p.tx) or
                              (e.splice and e.splice.rescue.candidate_tx != p.tx)):
                        status = "prior_conflict"
                    votes.append((p if status in ("passed", "paired", "secondary_lead", "nested_supported") else None, margin))
                    details.append([name, e.reason, status or "not_eligible",
                                    *(p or [None]*len(Option._fields)), margin])
                p = votes[0][0]
                witnesses = groups.get(p.tx, ()) if p else ()
                other = len(witnesses) - int(key[0] in witnesses)
                decision = select(votes, other)
                if decision == "concordant" and any(d[2] == "secondary_lead" for d in details):
                    decision = "sensitive"
                for detail in details:
                    w.writerow([*key, *detail, decision])
                if decision in ("sensitive", "concordant"):
                    worse = any(v.junction is not None and v.model_edits > v.observed_edits for v, _ in votes)
                    a.writerow([*key, p.tx, p.kind, len(votes), decision, other, int(worse)])


def matrices(root, ann, counts, cells, selected):
    """Export cumulative integer counts with the original barcode order and QC mask."""
    from .matrix import _sparse, _transcript_layers

    kept = set(selected)
    columns = {cell: i for i, cell in enumerate(cells)}
    take = [columns[c] for c in selected]
    levels = ("concordant", "sensitive")
    additions = {level: Counter() for level in levels}
    summary = {layer: dict.fromkeys((*KINDS, "raw_better", "added"), 0)
               for layer in ("raw", "filtered")}
    with gzip.open(root/"sensitivity_additions.tsv.gz", "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            t, c = r["transcript_id"], r["cell"]
            if ann.transcript_genes[t] != r["gene_id"]:
                raise ValueError("Sensitivity estimate changed the assigned gene")
            additions[r["tier"]][t, c] += 1
            for layer in (("raw", "filtered") if c in kept else ("raw",)):
                summary[layer][r["kind"]] += 1
                summary[layer]["raw_better"] += int(r["raw_better"])
                summary[layer]["added"] += 1
    merged = counts.transcripts.copy()
    for level in levels:
        merged.update(additions[level])
        ids = sorted({t for t, c in merged})
        labels = [(t, f"{ann.gene_names[ann.transcript_genes[t]]}|{t}") for t in ids]
        mat = _sparse(merged, ids, columns)
        for layer, data in _transcript_layers(root/"matrix", ("transcript_"+level), mat, labels, cells, selected, take):
            summary[layer][level] = int(data.sum())
    if (root/"ambiguous_chains.tsv.gz").is_file():
        observed.matrices(root, ann, cells, selected, columns, take, summary)
    return summary
