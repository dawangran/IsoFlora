"""Unstranded exonic gene calls and strict annotated intron-chain calls."""

from bisect import bisect_left
from collections import defaultdict
from dataclasses import dataclass
import gzip
import json
from pathlib import Path
import re

import pysam


_BIN = 8192
_MATCH = (pysam.CMATCH, pysam.CEQUAL, pysam.CDIFF)
_CLIP = (pysam.CSOFT_CLIP, pysam.CHARD_CLIP)
_ATTR = re.compile(r';\s*(gene_id|transcript_id|gene_name)\s+("[^"]*"|[^;"\s]+)\s*(?=;|$)')
_Span = tuple[int, int]  # Zero-based, half-open reference coordinates.


@dataclass(frozen=True, slots=True)
class Assignment:
    gene: str | None
    transcript: str | None
    gene_status: str
    transcript_status: str


@dataclass(slots=True)
class _Alignment:
    blocks: list[_Span]
    introns: list[_Span]
    aligned: int
    clipped: int
    min_anchor: int


def _alignment(read: pysam.AlignedSegment) -> _Alignment:
    """Count insertions towards aligned query length, but never exonic overlap."""
    pos = read.reference_start
    blocks, introns, anchors = [], [], []
    aligned = clipped = anchor = 0
    for op, n in read.cigartuples or ():
        if op in _MATCH:
            if blocks and blocks[-1][1] == pos:
                blocks[-1] = (blocks[-1][0], pos + n)
            else:
                blocks.append((pos, pos + n))
            pos += n
            anchor += n
            aligned += n
        elif op == pysam.CREF_SKIP:
            introns.append((pos, pos + n))
            pos += n
            anchors.append(anchor)
            anchor = 0
        elif op == pysam.CDEL:
            pos += n
        elif op == pysam.CINS:
            aligned += n
        elif op in _CLIP:
            clipped += n
    anchors.append(anchor)
    return _Alignment(blocks, introns, aligned, clipped, min(anchors))


class Annotation:
    """Index exon models on contigs shared by the GTF and alignment header."""

    def __init__(self, gtf: Path, contigs: dict[str, int], *, cache=None):
        self.gene_names: dict[str, str] = {}
        self.gene_contigs: dict[str, str] = {}
        self.gene_strands: dict[str, str] = {}
        self.transcript_genes: dict[str, str] = {}
        self.transcript_exons: dict[str, tuple[_Span, ...]] = {}
        self._bins = defaultdict(list)
        self._junctions = defaultdict(list)
        self._sites = defaultdict(list)

        if cache is None:
            self._parse(gtf, contigs)
        else:
            with cache.annotation(gtf, contigs) as (path, hit):
                if hit:
                    self._load(path)
                else:
                    with path.open("w", encoding="utf-8") as stream:
                        self._parse(gtf, contigs, stream)

    def _load(self, path):
        # Preserve both the GTF encounter order and reverse gene indexing order.
        # These affect tie breaking and the synthetic target IDs in models.fa.
        with path.open(encoding="utf-8") as stream:
            (self.gene_names, self.gene_contigs, self.gene_strands,
             self.transcript_genes) = json.loads(stream.readline())
            for line in stream:
                gene, models = json.loads(line)
                self.gene_names.setdefault(gene, gene)
                self._index_gene(gene, {tx: [tuple(span) for span in spans] for tx, spans in models.items()})

    def _parse(self, gtf, contigs, stream_out=None):
        models = defaultdict(dict)
        opener = gzip.open if gtf.suffix == ".gz" else open
        with opener(gtf, "rt", encoding="utf-8") as stream:
            for number, line in enumerate(stream, 1):
                if line.startswith("#") or not line.strip():
                    continue
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) != 9:
                    raise ValueError(f"{gtf}:{number}: expected 9 GTF fields")
                chrom, _, kind, start, end, _, strand, _, raw = fields
                if chrom not in contigs:
                    continue
                try:
                    lo, hi = int(start) - 1, int(end)
                except ValueError as exc:
                    raise ValueError(f"{gtf}:{number}: invalid GTF coordinates") from exc
                if not 0 <= lo < hi <= contigs[chrom]:
                    raise ValueError(f"{gtf}:{number}: outside reference {chrom}:{start}-{end}")
                if kind != "exon":
                    continue
                attrs = {k: v.strip('"') for k, v in _ATTR.findall(";" + raw)}
                gene, tx = attrs.get("gene_id"), attrs.get("transcript_id")
                if not gene or not tx:
                    raise ValueError(f"{gtf}:{number}: exon requires gene_id and transcript_id")
                if (self.gene_contigs.setdefault(gene, chrom) != chrom
                        or self.gene_strands.setdefault(gene, strand) != strand):
                    raise ValueError(f"{gtf}:{number}: conflicting loci for gene {gene}")
                if self.transcript_genes.setdefault(tx, gene) != gene:
                    raise ValueError(f"{gtf}:{number}: conflicting genes for transcript {tx}")
                if attrs.get("gene_name"):
                    self.gene_names.setdefault(gene, attrs["gene_name"])
                models[gene].setdefault(tx, []).append((lo, hi))

        if not models:
            raise ValueError(f"{gtf}: no exons on contigs shared with the BAM")
        if stream_out is not None:
            stream_out.write(json.dumps([self.gene_names, self.gene_contigs, self.gene_strands,
                                         self.transcript_genes], separators=(",", ":")) + "\n")
        # Release the raw per-gene lists as their indexes are built.
        while models:
            gene, transcripts = models.popitem()
            if stream_out is not None:
                stream_out.write(json.dumps([gene, transcripts], separators=(",", ":")) + "\n")
            self.gene_names.setdefault(gene, gene)
            self._index_gene(gene, transcripts)

    def _index_gene(self, gene: str, transcripts: dict[str, list[_Span]]) -> None:
        chrom = self.gene_contigs[gene]
        shared = {}
        for tx, spans in transcripts.items():
            # Keep a single copy of exons shared by multiple isoforms.
            exons = tuple(shared.setdefault(x, x) for x in sorted(set(spans)))
            self.transcript_exons[tx] = exons
            for i, (a, b) in enumerate(zip(exons, exons[1:])):
                if a[1] >= b[0]:
                    raise ValueError(f"Overlapping or abutting exons in transcript {tx}")
                self._junctions[chrom, a[1], b[0]].append((tx, i))

        union = []
        for start, end in sorted(shared):
            if union and start <= union[-1][1]:
                union[-1][1] = max(end, union[-1][1])
            else:
                union.append([start, end])
        for start, end in union:
            for i in range(start // _BIN, (end - 1) // _BIN + 1):
                lo, hi = max(start, i * _BIN), min(end, (i + 1) * _BIN)
                self._bins[chrom, i].append((lo, hi, gene))

    def gene_overlaps(self, chrom: str, blocks: list[_Span]) -> tuple[dict[str, int], int]:
        """Return reference exon-union overlap per gene and total block length."""
        overlaps = defaultdict(int)
        matched = 0
        last_bin = None
        for start, end in blocks:
            matched += end - start
            first, last = start // _BIN, (end - 1) // _BIN
            # Insertions and short deletions often revisit the same exon bin.
            for i in (first,) if first == last else range(first, last + 1):
                if i != last_bin:
                    spans = self._bins.get((chrom, i), ())
                    last_bin = i
                for lo, hi, gene in spans:
                    if hi > start and lo < end:
                        overlaps[gene] += (hi if hi < end else end) - (lo if lo > start else start)
        return overlaps, matched

    def eligible_genes(self, chrom: str, blocks: list[_Span]) -> list[str]:
        overlaps, matched = self.gene_overlaps(chrom, blocks)
        return [g for g, n in overlaps.items() if n >= 20 and 2 * n >= matched]

    def _gene(self, chrom: str, blocks: list[_Span]) -> tuple[str | None, str]:
        eligible = self.eligible_genes(chrom, blocks)
        if len(eligible) == 1:
            return eligible[0], "assigned"
        return None, "multi_gene" if eligible else "insufficient_exonic_overlap"

    def chain_matches(self, chrom, chain):
        """Yield all placements of an observed splice path, including partial paths."""
        first = self._junctions.get((chrom, *chain[0]), ())
        if len(chain) == 1:
            yield from first
            return
        for tx, offset in first:
            exons = self.transcript_exons[tx]
            if offset + len(chain) >= len(exons):
                continue
            for j in range(1, len(chain)):
                left, right = chain[j]
                i = offset + j
                if left != exons[i][1] or right != exons[i + 1][0]:
                    break
            else:
                yield tx, offset

    def near_chain_matches(self, chrom, chain, radius=6):
        """Visit only annotated donors in the interval, preserving coordinate order."""
        x, y = chain[0]
        if not self._sites:
            for name, a, b in self._junctions:
                self._sites[name].append((a, b))
            for sites in self._sites.values():
                sites.sort()
        sites = self._sites.get(chrom, ())
        lo = bisect_left(sites, (x - radius,))
        hi = bisect_left(sites, (x + radius + 1,))
        for a, b in sites[lo:hi]:
            if abs(b - y) > radius:
                continue
            for tx, offset in self._junctions[chrom, a, b]:
                exons = self.transcript_exons[tx]
                if offset+len(chain) < len(exons) and all(
                    abs(left-exons[i][1]) <= radius and abs(right-exons[i+1][0]) <= radius
                    for i, (left, right) in enumerate(chain, offset)
                ):
                    yield tx, offset

    def specific_junctions(self, tx):
        """Junction indices used by only this annotated isoform within its gene."""
        gene = self.transcript_genes[tx]
        chrom = self.gene_contigs[gene]
        exons = self.transcript_exons[tx]
        return {i for i, (a, b) in enumerate(zip(exons, exons[1:]))
                if all(other == tx or self.transcript_genes[other] != gene
                       for other, _ in self._junctions[chrom, a[1], b[0]])}

    def _transcript(self, read: pysam.AlignedSegment, aln: _Alignment) -> tuple[str | None, str]:
        if aln.aligned < 150:
            return None, "short_alignment"
        if 10 * aln.aligned < 7 * (aln.aligned + aln.clipped):
            return None, "low_query_coverage"
        chain = aln.introns
        if not chain:
            return None, "unspliced"
        if aln.min_anchor < 8:
            return None, "short_exon_anchor"
        chrom = read.reference_name
        if any((chrom, left, right) not in self._junctions for left, right in chain):
            return None, "unannotated_junction"

        # A complete observed chain may also be a fragment of a longer model.
        # Retain those candidates when checking uniqueness, even on the other strand.
        candidates = []
        matched = False
        start, end = read.reference_start, read.reference_end
        for tx, offset in self.chain_matches(chrom, chain):
            exons = self.transcript_exons[tx]
            last = offset + len(chain)
            matched = True
            if start >= exons[offset][0] - 20 and end <= exons[last][1] + 20:
                candidates.append(tx)
        if not candidates:
            return None, "ends_overrun_models" if matched else "known_junctions_no_matching_chain"
        if len(candidates) > 1:
            genes = {self.transcript_genes[tx] for tx in candidates}
            return None, "ambiguous_gene" if len(genes) > 1 else "ambiguous_transcript"
        tx = candidates[0]
        exons = self.transcript_exons[tx]
        if len(chain) != len(exons) - 1:
            return None, "unique_partial_chain"
        if abs(start - exons[0][0]) > 50 or abs(end - exons[-1][1]) > 50:
            return None, "unique_full_chain_off_ends"
        return tx, "strict_isoform"

    def assign(self, read: pysam.AlignedSegment, min_mapq: int = 20) -> Assignment:
        """Evaluate a mapped primary alignment without changing it."""
        return self._assign(read, min_mapq, consensus=False)[0]

    def _assign(self, read, min_mapq, *, consensus):
        if read.mapping_quality < min_mapq:
            return Assignment(None, None, "low_mapq", "low_mapq"), None
        aln = _alignment(read)
        gene, gene_status = self._gene(read.reference_name, aln.blocks)
        # Consensus discards a strict TX on an assigned gene. For ambiguous
        # genes the strict TX is still needed to preserve the UMI context.
        if consensus and gene:
            return Assignment(gene, None, gene_status, "pending"), aln
        tx, tx_status = self._transcript(read, aln)
        return Assignment(gene, tx, gene_status, tx_status), aln
