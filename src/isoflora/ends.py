"""Audit aligned 3' ends separately from splice-chain identity."""
from collections import defaultdict
from contextlib import contextmanager
import csv
import gzip
from typing import NamedTuple

import pysam


class End(NamedTuple):
    position: int  # GTF coordinates, one-based on either strand
    clip: int
    matches: int
    offset: int | None
    context: str
    mapq: int

    @property
    def signal(self):
        return self.matches >= 12


def observe_end(read, strand, genome=None):
    """BAM SEQ is already reference-oriented, including for reverse alignments."""
    if strand not in ("+", "-"):
        return None
    minus = strand == "-"
    position = read.reference_start + 1 if minus else read.reference_end
    op, length = read.cigartuples[0 if minus else -1]
    clip = length if op == pysam.CSOFT_CLIP else 0
    base = "T" if minus else "A"
    best, offset = 0, None
    if clip >= 16 and read.query_sequence:
        seq = read.query_sequence
        tail = seq[:clip][::-1] if minus else seq[-clip:]
        tail = tail[:20].upper()
        for start in range(len(tail)-15):
            window = tail[start:start+16]
            score = window.count(base)
            if score > best and not set(window) - set("ACGT"):
                best, offset = score, start
    context = "unchecked"
    if best >= 12 and genome is not None:
        left = read.reference_start-20 if minus else read.reference_end
        flank = genome.fetch(read.reference_name, left, left+20).upper() if left >= 0 else ""
        if len(flank) == 20 and not set(flank) - set("ACGT"):
            context = "rich" if base*6 in flank or flank.count(base) >= 12 else "clear"
    return End(position, clip, best, offset, context, read.mapping_quality)


def model_end(ann, tx):
    strand = ann.gene_strands[ann.transcript_genes[tx]]
    exons = ann.transcript_exons[tx]
    if strand == "-":
        return exons[0][0]+1
    return exons[-1][1] if strand == "+" else None


def full_path(ann, tx, e):
    return e.size > 0 and e.exact.get(tx) == 0 and len(ann.transcript_exons[tx]) == e.size+1


@contextmanager
def end_ledger(root, ann):
    with gzip.open(root / "end_evidence.tsv.gz", "wt", encoding="utf-8", newline="", compresslevel=3) as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(("cell gene_id UB transcript_id strand annotated_3p read_id observed_3p distance_bp "
                    "clip_bp matches16 offset_bp downstream full_exact_chain tail_reads status").split())

        def record(cell, gene, ub, tx, copies):
            # Never combine the tail of a partial read with another read's full path.
            ref = model_end(ann, tx)
            known = [(name, e.end, full_path(ann, tx, e)) for name, e in copies if e.end]
            tails = [c for c in known if c[1].signal]
            usable = [c for c in tails if c[1].context != "rich"]
            row = [cell, gene, ub, tx, ann.gene_strands[gene], ref]
            if not known:
                w.writerow([*row, *([None]*7), 0, 0, "unknown_strand"])
                return
            name, end, full = min(usable or tails or known,
                                  key=lambda c: (-int(c[2]), -c[1].matches, c[0]))
            distance = abs(end.position-ref)
            positions = [c[1].position for c in usable]
            if not tails:
                status = "no_signal"
            elif not usable:
                status = "priming_risk"
            elif max(positions)-min(positions) > 25:
                status = "discordant"
            elif all(abs(p-ref) <= 25 for p in positions):
                status = "near"
            elif all(abs(p-ref) > 50 for p in positions):
                status = "distant"
            else:
                status = "intermediate"
            w.writerow([*row, name, end.position, distance, end.clip, end.matches,
                        end.offset, end.context, int(full), len(tails), status])

        yield record


def summarize_ends(root, ann, selected):
    """Group recurrent distant ends with a bounded span, without single-linkage drift."""
    selected = set(selected)
    fields = ("no_signal", "unknown_strand", "priming_risk", "discordant", "near",
              "intermediate", "distant", "full_distant", "clusters", "total")
    stats = {k:dict.fromkeys(fields, 0) for k in ("raw", "filtered")}
    ends = defaultdict(list)
    with gzip.open(root / "end_evidence.tsv.gz", "rt", encoding="utf-8", newline="") as f:
        rows = csv.reader(f, delimiter="\t")
        next(rows)
        for cell, _, _, tx, _, _, _, pos, _, _, _, _, context, full, _, state in rows:
            for layer in (("raw", "filtered") if cell in selected else ("raw",)):
                stats[layer][state] += 1
                stats[layer]["total"] += 1
                if state == "distant" and full == "1":
                    stats[layer]["full_distant"] += 1
                    ends[layer, tx].append((int(pos), cell, context))
    with gzip.open(root / "qc/end_clusters.tsv.gz", "wt", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(("layer gene_id transcript_id chrom strand annotated_3p first_3p last_3p "
                    "median_3p umis groups unchecked_umis").split())
        for (layer, tx), sites in sorted(ends.items()):
            gene = ann.transcript_genes[tx]
            sites.sort()
            i = 0
            while i < len(sites):
                j = i+1
                while j < len(sites) and sites[j][0]-sites[i][0] <= 25:
                    j += 1
                groups = len({s[1] for s in sites[i:j]})
                if groups >= 2:
                    stats[layer]["clusters"] += 1
                    w.writerow([layer, gene, tx, ann.gene_contigs[gene], ann.gene_strands[gene],
                                model_end(ann, tx), sites[i][0], sites[j-1][0],
                                sites[(i+j-1)//2][0], j-i, groups,
                                sum(s[2] == "unchecked" for s in sites[i:j])])
                i = j
    return stats
