"""Associate assembled models with reference IDs using genomic exon coordinates."""

from collections import defaultdict
import csv
from dataclasses import dataclass, field
import gzip
from pathlib import Path
import re

from .features import Annotation


@dataclass(frozen=True, slots=True)
class Model:
    """Genomic span is zero-based and half-open. Length excludes introns."""

    model_id: str
    chrom: str
    strand: str
    start: int
    end: int
    length: int
    gene: str | None
    transcript: str | None
    status: str


@dataclass(slots=True)
class _Assembly:
    chrom: str
    strand: str
    exons: list[tuple[int, int]] = field(default_factory=list)
    gene: str | None = None
    ref_genes: set[str] = field(default_factory=set)
    ref_txs: set[str] = field(default_factory=set)


_ATTR = re.compile(r'(?:^|;)\s*(gene_id|transcript_id|ref_gene_id|reference_id)\s+"([^"]+)"\s*(?=;|$)')


def _assemblies(gtf):
    assemblies = {}
    opener = gzip.open if gtf.suffix == ".gz" else open
    with opener(gtf, "rt", encoding="utf-8") as stream:
        for number, line in enumerate(stream, 1):
            if line.startswith("#") or not line.strip():
                continue
            row = line.rstrip("\r\n").split("\t")
            if len(row) != 9:
                raise ValueError(f"{gtf}:{number}: expected 9 GTF fields")
            chrom, _, feature, start, end, _, strand, _, raw = row
            if feature not in ("transcript", "exon"):
                continue
            attrs = dict(_ATTR.findall(raw))
            key = attrs.get("transcript_id", "")
            lo, hi = int(start) - 1, int(end)
            if not key or any(c.isspace() for c in key) or strand not in ("+", "-", ".") or not 0 <= lo < hi:
                raise ValueError(f"{gtf}:{number}: invalid StringTie model")
            if key not in assemblies:
                assemblies[key] = _Assembly(chrom, strand)
            model = assemblies[key]
            gene = attrs.get("gene_id")
            if (model.chrom != chrom or model.strand != strand or
                    (model.gene and gene and model.gene != gene)):
                raise ValueError(f"{gtf}:{number}: inconsistent locus or gene for {key}")
            model.gene = gene or model.gene
            if "reference_id" in attrs:
                model.ref_txs.add(attrs["reference_id"])
            if "ref_gene_id" in attrs:
                model.ref_genes.add(attrs["ref_gene_id"])
            if feature == "exon":
                model.exons.append((lo, hi))

    for key in sorted(assemblies):
        model = assemblies.pop(key)
        model.exons.sort()
        if not model.exons or any(a[1] >= b[0] for a, b in zip(model.exons, model.exons[1:])):
            raise ValueError(f"Missing, overlapping or abutting exons for {key}")
        yield key, model


def _resolve(model, annotation, by_gene, overlaps, length):
    """Return the status, competing gene IDs, best transcript IDs and end distance."""
    exons = model.exons
    lo, hi = exons[0][0], exons[-1][1]
    eligible, distances, off_ends = set(), {}, set()
    for gene, bp in overlaps.items():
        strand = annotation.gene_strands[gene]
        known = strand in ("+", "-") and model.strand in ("+", "-")
        if known and strand != model.strand:
            continue
        if bp >= 20 and 2 * bp >= length:
            eligible.add(gene)
        if not known:
            continue
        for tx in by_gene[gene]:
            ref = annotation.transcript_exons[tx]
            if len(ref) != len(exons):
                continue
            if len(ref) == 1:
                overlap = min(hi, ref[0][1]) - max(lo, ref[0][0])
                if 10 * overlap < 9 * max(length, ref[0][1] - ref[0][0]):
                    continue
            elif any(exons[i-1][1] != ref[i-1][1] or exons[i][0] != ref[i][0]
                     for i in range(1, len(ref))):
                continue
            left, right = abs(lo - ref[0][0]), abs(hi - ref[-1][1])
            if max(left, right) <= 50:
                distances[tx] = left + right
            elif len(ref) > 1:
                off_ends.add(gene)

    if distances:
        distance = min(distances.values())
        best = {tx for tx, d in distances.items() if d == distance}
        genes = {annotation.transcript_genes[tx] for tx in best}
        if len(genes) > 1:
            status = "ambiguous_gene"
        elif len(best) > 1:
            status = "ambiguous_transcript"
        elif len(exons) == 1:
            status = "single_exon"
        else:
            status = "chain_match" if distance else "exact"
        return status, genes, best, distance

    if not eligible:
        status = "unmatched"
    elif len(eligible) > 1:
        status = "ambiguous_gene"
    elif model.strand == "." or annotation.gene_strands[next(iter(eligible))] not in ("+", "-"):
        status = "unknown_strand"
    elif eligible & off_ends:
        status = "ends_outside"
    else:
        status = "gene_only"
    return status, eligible, set(), None


def _hints(source, annotation, genes, transcripts):
    """StringTie hints are audit metadata, never used to resolve structural ties."""
    if not source.ref_genes and not source.ref_txs:
        return "absent"
    hinted_genes = source.ref_genes | {annotation.transcript_genes[t] for t in source.ref_txs
                                      if t in annotation.transcript_genes}
    if len(hinted_genes) > 1 or len(source.ref_txs) > 1:
        return "conflict"
    if (any(t not in annotation.transcript_genes for t in source.ref_txs)
            or any(g not in annotation.gene_contigs for g in hinted_genes)):
        return "unknown_id"
    if not hinted_genes <= genes or not source.ref_txs <= transcripts:
        return "conflict"
    if len(genes) > 1 or (source.ref_txs and len(transcripts) > 1):
        return "ambiguous"
    return "consistent"


def link_models(gtf: Path, annotation: Annotation, table: Path) -> dict[str, Model]:
    """Write one audit row per assembled ID, including unmatched and ambiguous models."""
    by_gene = defaultdict(list)
    for tx, gene in annotation.transcript_genes.items():
        by_gene[gene].append(tx)
    result = {}
    with table.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(("model_id chrom strand start_0 end_0 length exon_count gene_id transcript_id "
                         "status candidate_genes candidate_transcripts end_distance assembly_gene_id "
                         "ref_gene_id reference_id hint_status").split())
        for key, source in _assemblies(gtf):
            exons = source.exons
            overlaps, length = annotation.gene_overlaps(source.chrom, exons)
            status, genes, txs, distance = _resolve(source, annotation, by_gene, overlaps, length)
            gene = next(iter(genes)) if len(genes) == 1 else None
            tx = next(iter(txs)) if len(txs) == 1 else None
            model = Model(key, source.chrom, source.strand, exons[0][0], exons[-1][1],
                          length, gene, tx, status)
            result[key] = model
            writer.writerow((key, model.chrom, model.strand, model.start, model.end, length, len(exons),
                             gene, tx, status, ",".join(sorted(genes)), ",".join(sorted(txs)), distance,
                             source.gene, ",".join(sorted(source.ref_genes)), ",".join(sorted(source.ref_txs)),
                             _hints(source, annotation, genes, txs)))
    return result
