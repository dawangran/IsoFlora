"""Reference path evidence and one conservative transcript decision per gene UMI."""
from __future__ import annotations
from collections import Counter, defaultdict
from contextlib import contextmanager
import csv
from dataclasses import dataclass, field
import gzip
import json
import re

import pysam

from .features import _alignment
from . import chains, fragments, projection, recall, resolution, splice
from .ends import End, full_path, model_end, observe_end
from .rescue import Rescue, propose, supported_proposal


DEFERRED_KINDS = fragments.KINDS + recall.KINDS
STATES = ("unique", "joint", "ambiguous", "conflict", "unsupported")
_END_SLOP = 20
_FLANK = 8


def _json(value):
    return json.dumps(value, separators=(",", ":"), ensure_ascii=False)


@dataclass(slots=True)
class Evidence:
    reason: str
    # Only exact, informative paths can support a TX. A near end or a fragment
    # inside a longer exon can prevent uniqueness, never create positive support.
    exact: dict[str, int]
    possible: list[str]
    size: int
    excluded: list[tuple[str, str, int, int]] = field(default_factory=list)
    rescue: Rescue | None = None
    end: End | None = None
    splice: splice.Fallback | None = None
    five: int | None = None

    def encode(self):
        data = [self.reason, self.exact, self.possible, self.size]
        if self.five is not None:
            return _json([*data, self.excluded, self.rescue, self.end, self.splice, self.five])
        if self.splice:
            return _json([*data, self.excluded, self.rescue, self.end, self.splice])
        if self.excluded or self.rescue or self.end:
            data.append(self.excluded)
        if self.rescue or self.end:
            data.append(self.rescue)
        if self.end:
            data.append(self.end)
        return _json(data)

    @classmethod
    def decode(cls, payload):
        data = json.loads(payload)
        if len(data) >= 6 and data[5]:
            data[5] = Rescue(*data[5])
        if len(data) >= 7 and data[6]:
            data[6] = End(*data[6])
        if len(data) >= 8 and data[7]:
            proposal, tail, size, needs = data[7]
            data[7] = splice.Fallback(Rescue(*proposal), End(*tail), size, needs)
        return cls(*data)


def _verified_crossing(read, edge):
    """Require a contiguous exact match across an annotated exon/intron edge.

    MD coordinates count D but skip I and N. Keep genomic and MD offsets
    separate so even very long skipped introns require no per-base expansion.
    """
    lo, hi = edge - _FLANK, edge + _FLANK
    pos = read.reference_start
    offset = gaps = explicit_errors = 0
    deletions = []
    window = None
    needs_md = False
    for op, length in read.cigartuples:
        if op in (pysam.CMATCH, pysam.CEQUAL, pysam.CDIFF):
            if pos < hi and pos + length > lo:
                if op == pysam.CDIFF:
                    return False
                if pos <= lo:
                    window = offset + lo - pos
                needs_md |= op == pysam.CMATCH
            if op == pysam.CDIFF:
                explicit_errors += length
            pos += length
            offset += length
        elif op in (pysam.CREF_SKIP, pysam.CDEL):
            if pos < hi and pos + length > lo:
                return False
            if op == pysam.CDEL:
                deletions.append((offset, length))
                offset += length
                gaps += length
            pos += length
        else:
            if lo < pos < hi:
                return False
            if op == pysam.CINS:
                gaps += length
    if window is None or pos < hi:
        return False
    nm = read.get_tag("NM") if read.has_tag("NM") else None
    if nm is not None and (not isinstance(nm, int) or nm < gaps + explicit_errors):
        return False
    if not read.has_tag("MD"):
        return not needs_md or nm == 0

    md = read.get_tag("MD")
    if not isinstance(md, str) or not re.fullmatch(r"[0-9]+(?:(?:[A-Z]|\^[A-Z]+)[0-9]+)*", md):
        return False
    cursor = errors = 0
    md_deletions = []
    covered = False
    for token in re.findall(r"[0-9]+|\^[A-Z]+|[A-Z]", md):
        if token[0].isdigit():
            if len(token) > 10:
                return False
            size = int(token)
            if cursor <= window and cursor + size >= window + 2 * _FLANK:
                covered = True
            cursor += size
        elif token[0] == "^":
            md_deletions.append((cursor, len(token)-1))
            cursor += len(token)-1
        else:
            errors += 1
            cursor += 1
    return (covered and cursor == offset and md_deletions == deletions
            and errors >= explicit_errors and (nm is None or nm == errors + gaps))


def _weak_anchors(cigar):
    """Return (junction, indel bases) per failed flank, or None for short exons."""
    weak = []
    junction = 0
    for index, (op, _) in enumerate(cigar):
        if op != pysam.CREF_SKIP:
            continue
        for direction in (-1, 1):
            at = index + direction
            aligned = gaps = 0
            while 0 <= at < len(cigar):
                code, length = cigar[at]
                if code in (pysam.CMATCH, pysam.CEQUAL, pysam.CDIFF):
                    aligned += length
                    if aligned >= 8:
                        break
                elif code in (pysam.CINS, pysam.CDEL):
                    gaps += length
                else:
                    break
                at += direction
            if aligned < 8:
                return None
            if gaps >= 8:
                weak.append((junction, gaps))
        junction += 1
    return weak


class ReferencePaths:
    def __init__(self, annotation, genome=None, *, end_audit=False, supported_rescue=None,
                 fragment_rescue=False, resolve_ends=False):
        self.ann = annotation
        self.genome = genome
        self.sensitivity = None
        if supported_rescue not in (None, "junction", "all"):
            raise ValueError("Expected supported rescue mode junction or all")
        if fragment_rescue and genome is None:
            raise ValueError("Fragment rescue requires an indexed rescue reference")
        self.fragment_rescue = fragment_rescue
        if resolve_ends and genome is None:
            raise ValueError("End resolution requires a reference")
        self.resolve_ends = resolve_ends
        self.end_audit = end_audit or bool(supported_rescue) or fragment_rescue or resolve_ends
        self.supported_rescue = supported_rescue
        self.by_gene = defaultdict(list)
        for tx, gene in annotation.transcript_genes.items():
            self.by_gene[gene].append(tx)

    def resolve_overlap(self, read, aln=None):
        """Require a single gene across all exact chains before inspecting ends."""
        if aln is None:
            aln = _alignment(read)
        chrom = read.reference_name
        eligible = sorted(self.ann.eligible_genes(chrom, aln.blocks))
        if len(eligible) < 2:
            raise ValueError("Expected overlapping gene candidates")
        genes = sorted({self.ann.transcript_genes[tx]
                        for tx, _ in self.ann.chain_matches(chrom, aln.introns)}) if aln.introns else []
        if not 20 <= read.mapping_quality < 255:
            reason = "uncertain_mapq"
        elif read.has_tag("SA"):
            reason = "split_genomic"
        elif not aln.introns:
            reason = "unspliced"
        elif not genes:
            reason = "no_chain"
        elif len(genes) > 1:
            reason = "shared_chain"
        elif genes[0] not in eligible:
            reason = "outside_candidates"
        else:
            # Only a direct positive path can resolve a gene. Never bootstrap
            # a gene from a terminal extension or an inferred junction.
            evidence = self.observe(read, genes[0], aln)
            if evidence.exact:
                return eligible, genes, "resolved", evidence
            reason = "outside_exons" if evidence.reason == "incompatible_path" else evidence.reason
        return eligible, genes, reason, None

    def observe(self, read, gene, aln=None):
        """Require an intact strand-independent genomic path on a uniquely called gene."""
        def skip(reason):
            return Evidence(reason, {}, [], 0)

        if read.mapping_quality in (0, 255):
            return skip("uncertain_mapq")
        if read.has_tag("SA"):
            return skip("split_genomic")
        if any(op == pysam.CHARD_CLIP for op, _ in read.cigartuples or ()):
            return skip("hard_clipped")
        if aln is None:
            aln = _alignment(read)
        matched = sum(b - a for a, b in aln.blocks)
        if matched < 150:
            return skip("short_alignment")
        if 10 * matched < 7 * (aln.aligned + aln.clipped):
            return skip("low_query_coverage")
        if aln.introns:
            weak = _weak_anchors(read.cigartuples)
            if weak is None or weak:
                if self.fragment_rescue and weak:
                    tail = observe_end(read, self.ann.gene_strands[gene], self.genome)
                    rescue = fragments.weak_anchor(read, gene, self.ann, aln, matched, tail, weak)
                    if rescue:
                        return Evidence("short_exon_anchor", {}, [], len(aln.introns),
                                        rescue=rescue, end=tail)
                return skip("short_exon_anchor")

        start, end = read.reference_start, read.reference_end
        n = len(aln.introns)
        if n:
            placements = self.ann.chain_matches(read.reference_name, aln.introns)
        else:
            # A mono-exon annotation competes with internal exons of *all* isoforms.
            placements = ((t, i) for t in self.by_gene[gene]
                          for i in range(len(self.ann.transcript_exons[t])))
        possible = set()
        exact = {}
        interior = []
        chain_hits = []
        for tx, i in placements:
            if self.ann.transcript_genes[tx] != gene:
                continue
            if n and self.genome is not None:
                chain_hits.append((tx, i))
            exons = self.ann.transcript_exons[tx]
            lo, hi = exons[i][0], exons[i+n][1]
            if start < lo - _END_SLOP or end > hi + _END_SLOP:
                continue
            possible.add(tx)
            if start >= lo and end <= hi and (n or (len(exons) == 1 and 10 * matched >= 9 * (hi-lo))):
                exact[tx] = i
            elif n:
                # A genuine transcript end remains protected. An internal edge
                # can be contradicted by an uninterrupted read into its intron.
                if i and lo - start >= _FLANK and lo - exons[i-1][1] >= _END_SLOP:
                    interior.append((tx, "left", lo, lo-start))
                last = i+n
                if last+1 < len(exons) and end - hi >= _FLANK and exons[last+1][0] - hi >= _END_SLOP:
                    interior.append((tx, "right", hi, end-hi))
        excluded = []
        if exact and interior:
            checked = {}
            for tx, side, edge, overhang in sorted(interior):
                if edge not in checked:
                    checked[edge] = _verified_crossing(read, edge)
                if checked[edge] and tx in possible:
                    possible.remove(tx)
                    excluded.append((tx, side, edge, overhang))
        if n:
            reason = "spliced" if exact else "incompatible_path"
        else:
            reason = "single_exon" if exact else "uninformative_exon"
        rescue = None
        if not exact and self.genome is not None:
            rescue = propose(read, gene, self.ann, self.by_gene[gene], self.genome,
                             aln.introns, matched, chain_hits)
        tail = None
        if self.end_audit and (exact or rescue or (self.supported_rescue and n >= 2)):
            tail = observe_end(read, self.ann.gene_strands[gene], self.genome)
        if self.supported_rescue and not exact and rescue is None:
            rescue = supported_proposal(read, gene, self.ann, self.genome, aln.introns, tail,
                                        allow_terminal=self.supported_rescue == "all")
        if self.fragment_rescue and not exact and rescue is None and len(possible) == 1:
            end = tail or observe_end(read, self.ann.gene_strands[gene], self.genome)
            if not n:
                rescue = fragments.terminal_exon(read, gene, self.ann, aln, matched, possible, end)
            elif chain_hits:
                rescue = fragments.partial_chain(read, gene, self.ann, self.genome, aln, matched, end)
            if rescue:
                tail = end
        five = None
        if self.resolve_ends and n and exact and len(possible) >= 2:
            five = resolution.five_prime(read, self.ann.gene_strands[gene], tail, matched,
                                         self.genome, self.ann, possible)
        return Evidence(reason, exact, sorted(possible), n, excluded, rescue, tail, five=five)


def decide(evidence, *, supported=False):
    """Intersect candidates before assigning. Absence of a model is never a tiebreak."""
    if evidence and all(e.rescue and e.rescue.kind in DEFERRED_KINDS for e in evidence):
        proposals = {(e.rescue.kind, e.rescue.candidate_tx) for e in evidence}
        if supported and len(proposals) == 1:
            _, tx = proposals.pop()
            return "unique", tx, [tx]
        return "unsupported", None, []
    votes = [e for e in evidence if e.exact]
    if not votes:
        if not supported and any(e.rescue and e.rescue.kind.startswith("supported_") for e in evidence):
            return "unsupported", None, []
        # Weaker evidence may only fill an unsupported molecule. Even a single
        # incompatible informative copy prevents the fallback.
        # Only the all-copies branch above may use a fragment as a vote.
        candidates = {e.rescue.candidate_tx for e in evidence
                      if e.rescue and e.rescue.kind not in DEFERRED_KINDS}
        if len(candidates) == 1:
            tx, = candidates
            if not any((e.reason == "incompatible_path" and
                        (not e.rescue or e.rescue.kind in DEFERRED_KINDS)) or
                       (e.reason == "uninformative_exon" and tx not in e.possible)
                       for e in evidence):
                return "unique", tx, [tx]
        return "unsupported", None, []
    common = set(votes[0].possible)
    for e in votes[1:]:
        common.intersection_update(e.possible)
    # A high-quality splice chain outside the annotation cannot be ignored
    # just because another copy of this UMI happens to fit a known isoform.
    # A high-quality internal exon fragment can contradict the proposed
    # solution, but must not resolve two splice-compatible alternatives.
    compatible = common.copy()
    for e in evidence:
        if e.reason == "uninformative_exon":
            compatible.intersection_update(e.possible)
    if not compatible or any(e.reason == "incompatible_path" for e in evidence):
        return "conflict", None, []
    if len(common) == 1:
        tx = next(iter(common))
        if all(tx in e.exact for e in votes):
            state = "unique" if any(len(e.possible) == 1 for e in votes) else "joint"
            return state, tx, [tx]
    return "ambiguous", None, sorted(common)


@contextmanager
def overlap_ledger(root):
    with gzip.open(root / "gene_overlaps.tsv.gz", "wt", encoding="utf-8",
                   newline="", compresslevel=3) as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow("read_id cell UR overlap_genes chain_genes reason resolved_gene".split())
        yield writer


@contextmanager
def ledgers(root, supported=False):
    with (gzip.open(root / "paths.tsv.gz", "wt", encoding="utf-8", newline="", compresslevel=3) as p,
          gzip.open(root / "molecules.tsv.gz", "wt", encoding="utf-8", newline="", compresslevel=3) as m,
          gzip.open(root / "boundary_exclusions.tsv.gz", "wt", encoding="utf-8", newline="", compresslevel=3) as b,
          gzip.open(root / "rescues.tsv.gz", "wt", encoding="utf-8", newline="", compresslevel=3) as r):
        paths, molecules, boundaries = [csv.writer(f, delimiter="\t", lineterminator="\n") for f in (p, m, b)]
        paths.writerow("read_id cell gene_id UB reason exact_candidates candidates".split())
        molecules.writerow(("cell gene_id UB reads evidence_reads status transcript_id "
                            "candidates junction_runs").split())
        boundaries.writerow("read_id cell gene_id UB excluded_tx side edge_0based overhang_bp status transcript_id".split())
        rescues = csv.writer(r, delimiter="\t", lineterminator="\n")
        rescues.writerow(["read_id", "cell", "gene_id", "UB", "kind", "candidate_tx", "accepted",
                          *Rescue._fields[2:], *(["other_groups"] if supported else [])])
        yield paths, molecules, boundaries, rescues


class CrossGroupSupport:
    """Defer weak candidates until all direct votes for one gene have been counted."""
    def __init__(self, ann, resolver=None, review=None, projector=None):
        self.projector = projector
        self.pending_paths = []
        self.review = review
        self.ann = ann
        self.resolver = resolver
        self.groups = defaultdict(set)
        self.pending = []

    def other_groups(self, tx, cell):
        groups = self.groups.get(tx, ())
        return len(groups) - int(cell in groups)

    def compatible(self, tx, evidence):
        ref = model_end(self.ann, tx)
        tails = [e.end for e in evidence if e.end and e.end.signal]
        if not tails:
            return True
        return (ref is not None and all(t.context == "clear" and abs(t.position-ref) <= 50 for t in tails)
                and max(t.position for t in tails)-min(t.position for t in tails) <= 25)

    def register(self, tx, cell, evidence):
        if self.resolver and self.resolver.nested:
            self.resolver.observed.add(tx)
        if (any(full_path(self.ann, tx, e) and e.end and e.end.mapq >= 20 for e in evidence)
                and self.compatible(tx, evidence)):
            self.groups[tx].add(cell)

    def finish(self, writers, counts, audit):
        for cell, gene, ub, rows, evidence in self.pending:
            yield from assign_molecule(writers, counts, cell, gene, ub, rows, audit, self, evidence)
        for cell, gene, ub, rows, evidence in self.pending_paths:
            result = self.projector.decide(cell, rows, self)
            tx, votes = result if result else (None, evidence)
            yield from _record(writers, counts, cell, gene, ub, rows, audit, self, votes,
                               "unique" if tx else "unsupported", tx, [tx] if tx else [])
        self.pending_paths.clear()
        if self.resolver:
            for cell, gene, ub, rows, evidence, common, tx in self.resolver.finish():
                yield from _record(writers, counts, cell, gene, ub, rows, audit, self, evidence,
                                   "unique" if tx else "ambiguous", tx, [tx] if tx else common,
                                   resolved=bool(tx))
        self.groups.clear()
        self.pending.clear()


def _splice_fallback(evidence, cell, support):
    """Use secondary proposals only after the unchanged original decision failed."""
    if not all(e.splice and not e.exact for e in evidence):
        return None
    choices = {(e.splice.rescue.kind, e.splice.rescue.candidate_tx) for e in evidence}
    if len(choices) != 1:
        return None
    _, tx = choices.pop()
    if any(e.rescue and (e.rescue.kind not in ("recall_chain", "recall_shift")
                         or e.rescue.candidate_tx != tx) for e in evidence):
        return None
    if any(e.splice.needs_groups for e in evidence) and support.other_groups(tx, cell) < 2:
        return None
    copies = [Evidence(e.reason, {}, e.possible, e.splice.size, e.excluded,
                       e.splice.rescue, e.splice.tail) for e in evidence]
    return (tx, copies) if support.compatible(tx, copies) else None


def assign_molecule(writers, counts, cell, gene, ub, rows, audit=None, support=None, deferred=None):
    evidence = deferred or [Evidence.decode(payload) for _, _, payload in rows]
    proposals = [e for e in evidence if e.rescue and e.rescue.kind in DEFERRED_KINDS]
    if proposals and len(proposals) != len(evidence):
        # Keep the original path and veto rules. A fragment proposal must
        # never cast a second vote or add tail restrictions to an older rule.
        for e in proposals:
            if e.splice and e.splice.rescue.candidate_tx != e.rescue.candidate_tx:
                e.splice = None
            e.rescue = None
            if e.reason == "short_exon_anchor":
                e.size = 0
            e.end = None
        proposals = []
    if support is not None and deferred is None and (proposals or all(e.splice for e in evidence) or any(
            e.rescue and e.rescue.kind.startswith("supported_") for e in evidence)):
        support.pending.append((cell, gene, ub, rows, evidence))
        return []
    state, tx, common = decide(evidence, supported=deferred is not None)
    if deferred is not None and tx:
        other = support.other_groups(tx, cell)
        if proposals and proposals[0].rescue.kind in recall.KINDS:
            valid = all(recall.supported(support.ann, tx, e, other) for e in proposals)
        else:
            valid = other >= 2 or (proposals and proposals[0].rescue.kind == "fragment_mono")
        if not valid or not support.compatible(tx, evidence):
            state, tx, common = "unsupported", None, []
    if deferred is not None and state == "unsupported":
        extra_vote = _splice_fallback(evidence, cell, support)
        if extra_vote:
            tx, evidence = extra_vote
            state, common = "unique", [tx]
    if state == "unsupported" and support and support.review:
        result = support.review.decide(rows, evidence, support)
        if result:
            tx, evidence = result
            state, common = "unique", [tx]
    if (state == "unsupported" and support and support.projector and
            all(e.reason == "incompatible_path" for e in evidence)):
        support.pending_paths.append((cell, gene, ub, rows, evidence))
        return []
    if state == "ambiguous" and support and support.resolver:
        if support.resolver.stage(cell, gene, ub, rows, evidence, common):
            return []
    return _record(writers, counts, cell, gene, ub, rows, audit, support, evidence, state, tx, common)


def _record(writers, counts, cell, gene, ub, rows, audit, support, evidence, state, tx, common,
            *, resolved=False):
    paths, molecules, boundaries, rescues = writers
    fallback = bool(tx) and not any(e.exact for e in evidence)
    runs = set()
    updates = []
    n = 0
    for (rid, name, _), e in zip(rows, evidence):
        paths.writerow((name, cell, gene, ub, e.reason, _json(sorted(e.exact)), _json(e.possible)))
        for excluded in e.excluded:
            boundaries.writerow((name, cell, gene, ub, *excluded, state, tx))
        saved = fallback and e.rescue is not None
        if e.rescue:
            extra = []
            if support is not None:
                cross = e.rescue.kind.startswith(("supported_", "splice_", "path_")) or (
                    e.rescue.kind in DEFERRED_KINDS and e.rescue.kind not in ("fragment_mono", "recall_mono"))
                extra.append(support.other_groups(e.rescue.candidate_tx, cell) if cross else None)
            rescues.writerow((name, cell, gene, ub, *e.rescue[:2], int(saved), *e.rescue[2:], *extra))
        if saved:
            n += 1
            runs.update(e.rescue.runs(e.size))
        elif e.exact:
            n += 1
            if tx and e.size:
                start = e.exact[tx]
                runs.add((start, start + e.size))
        reason = "consensus_" + state if e.exact else e.reason
        if resolved:
            reason = "resolved_end"
        if saved:
            reason = "rescued_" + e.rescue.kind
        updates.append((ub, state == "conflict", tx if e.exact or saved else None, reason, rid))
    molecules.writerow((cell, gene, ub, len(rows), n, state, tx, _json(common), _json(sorted(runs))))
    if tx:
        counts.transcripts[tx, cell] += 1
        if support is not None and not fallback and not resolved:
            support.register(tx, cell, evidence)
        if audit:
            audit(cell, gene, ub, tx, [(name, e) for (_, name, _), e in zip(rows, evidence)
                                      if e.exact or (fallback and e.rescue)])
    if state == "conflict":
        counts.conflicts += 1
    return updates


def rescue_summary(root, selected, supported=False, fragment_rescue=False, recall_rescue=False,
                   splice_rescue=False, chain_rescue=False, path_rescue=False):
    """Count accepted molecules once, including those with multiple copies."""
    cells = set(selected)
    groups = defaultdict(set)
    with gzip.open(root / "rescues.tsv.gz", "rt", encoding="utf-8", newline="") as f:
        next(f)
        for _, cell, gene, ub, kind, _, accepted, *_ in csv.reader(f, delimiter="\t"):
            if accepted == "1":
                groups[cell, gene, ub].add(kind)
    kinds = ("terminal", "mono_exon", "junction", "mixed", "total")
    if supported:
        kinds += ("supported_terminal", "supported_junction")
    if fragment_rescue:
        kinds += fragments.KINDS
    if recall_rescue:
        kinds += recall.KINDS
    if splice_rescue:
        kinds += splice.KINDS
    if chain_rescue:
        kinds += chains.KINDS
    if path_rescue:
        kinds += projection.KINDS
    stats = {layer: dict.fromkeys(kinds, 0)
             for layer in ("raw", "filtered")}
    for (cell, _, _), kinds in groups.items():
        key = next(iter(kinds)) if len(kinds) == 1 else "mixed"
        for layer in (("raw", "filtered") if cell in cells else ("raw",)):
            stats[layer][key] += 1
            stats[layer]["total"] += 1
    return stats


class _Support:
    """Per-isoform support. Never join fragments into an observed junction pair."""
    def __init__(self, n):
        self.junctions = [0] * n
        self.pairs = [0] * max(0, n-1)
        self.total = self.full = self.specific = self.no_junction = 0

    def add(self, runs, specific):
        self.total += 1
        self.no_junction += not runs
        seen = set()
        pairs = set()
        for start, stop in runs:
            seen.update(range(start, stop))
            pairs.update(range(start, stop-1))
        for j in seen:
            self.junctions[j] += 1
        for j in pairs:
            self.pairs[j] += 1
        self.full += [0, len(self.junctions)] in runs
        self.specific += bool(seen & specific)

    def values(self):
        if not self.junctions:
            return [self.total, None, None, None, None, None]
        return [self.total, self.full, self.total - self.full - self.no_junction, self.specific,
                min(self.junctions), min(self.pairs, default=None)]


def summarize(root, ann, selected):
    """Report junction support independently of the decision to count a molecule."""
    selected = set(selected)
    layers = ("raw", "filtered")
    stats = {key: Counter(dict.fromkeys(STATES, 0)) for key in layers}
    support = {}
    with gzip.open(root / "molecules.tsv.gz", "rt", encoding="utf-8", newline="") as f:
        next(f)
        for cell, _, _, _, _, state, tx, _, paths in csv.reader(f, delimiter="\t"):
            keep = cell in selected
            stats["raw"][state] += 1
            if keep:
                stats["filtered"][state] += 1
            if not tx:
                continue
            if tx not in support:
                n = len(ann.transcript_exons[tx]) - 1
                support[tx] = (ann.specific_junctions(tx), _Support(n), _Support(n))
            specific, raw, filtered = support[tx]
            runs = json.loads(paths)
            raw.add(runs, specific)
            if keep:
                filtered.add(runs, specific)
    fields = ("umis", "full_chain_umis", "partial_only_umis", "specific_junction_umis",
              "min_junction_umis", "min_adjacent_pair_umis")
    with gzip.open(root / "qc/path_support.tsv.gz", "wt", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["transcript_id", "gene_id", "junctions", "specific_junctions",
                         *(layer+"_"+k for layer in layers for k in fields),
                         "raw_no_junction_umis", "filtered_no_junction_umis"])
        for tx in sorted(support):
            specific, raw, filtered = support[tx]
            writer.writerow([tx, ann.transcript_genes[tx], len(raw.junctions), len(specific),
                             *raw.values(), *filtered.values(), raw.no_junction, filtered.no_junction])
    return stats
