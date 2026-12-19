import gzip
from pathlib import Path
import tempfile
import unittest

import pysam

from isoflora.features import Annotation, Assignment


def exons(gene, tx, *spans, chrom="chr1", strand="+", name=None):
    """Write half-open test intervals as closed one-based GTF records."""
    attrs = f'gene_id "{gene}"; transcript_id "{tx}";'
    if name:
        attrs += f' gene_name "{name}";'
    return "".join(
        f"{chrom}\ttest\texon\t{lo + 1}\t{hi}\t.\t{strand}\t.\t{attrs}\n"
        for lo, hi in spans
    )


def read(start, cigar, mapq=20):
    header = pysam.AlignmentHeader.from_references(["chr1"], [10000])
    record = pysam.AlignedSegment(header)
    record.query_name = "read1"
    record.reference_id = 0
    record.reference_start = start
    record.mapping_quality = mapq
    record.cigarstring = cigar
    return record


class FeatureTests(unittest.TestCase):
    def annotation(self, contents, compressed=False):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / ("test.gtf.gz" if compressed else "test.gtf")
            with (gzip.open if compressed else open)(path, "wt") as stream:
                stream.write(contents)
            return Annotation(path, {"chr1": 10000, "chr2": 5000})

    def test_metadata_and_exon_order(self):
        gtf = exons("g", "t", (300, 400), (100, 200), (100, 200), strand="-", name="Alpha")
        gtf += exons("z", "tz", (0, 5000), chrom="chr2")
        gtf += exons("skip", "other", (0, 100), chrom="chr3")
        ann = self.annotation("# comment\n" + gtf, compressed=True)
        self.assertEqual(ann.gene_names, {"g": "Alpha", "z": "z"})
        self.assertEqual(ann.gene_contigs, {"g": "chr1", "z": "chr2"})
        self.assertEqual(ann.transcript_genes, {"t": "g", "tz": "z"})
        r = read(100, "100M100N100M")
        before = r.to_string()
        self.assertEqual(ann.assign(r), Assignment("g", "t", "assigned", "strict_isoform"))
        self.assertEqual(r.to_string(), before)

    def test_invalid_gtf(self):
        one = exons("g", "t", (0, 100))
        for gtf in (
            "", "malformed\n", exons("g", "t", (0, 50), chrom="chr3"),
            exons("g", "t", (-1, 20)), exons("g", "t", (9000, 10001)),
            one.replace('transcript_id "t";', ""), one.replace('gene_id "g";', ""),
            one + exons("g", "t", (90, 110)), one + exons("g", "t", (100, 120)),
            one + exons("g", "u", (0, 100), chrom="chr2"),
            one + exons("other", "t", (0, 100)), one + exons("g", "t", (0, 100), strand="-"),
        ):
            with self.subTest(gtf=gtf), self.assertRaises(ValueError):
                self.annotation(gtf)

    def test_union_across_bin_boundary_and_thresholds(self):
        gtf = exons("g", "t1", (8182, 8197)) + exons("g", "t2", (8185, 8202))
        ann = self.annotation(gtf)
        self.assertEqual(ann.assign(read(8182, "40M")).gene, "g")
        for cigar in ("41M", "19M"):
            call = ann.assign(read(8182, cigar))
            self.assertEqual(call.gene_status, "insufficient_exonic_overlap")
            self.assertIsNone(call.gene)

    def test_cigar_match_blocks(self):
        ann = self.annotation(exons("g", "t", (100, 110), (150, 160)))
        for cigar in ("10M40D10M", "10=40N10X", "5=100I5X40D10M"):
            with self.subTest(cigar=cigar):
                self.assertEqual(ann.assign(read(100, cigar)).gene, "g")
        self.assertIsNone(ann.assign(read(100, "60M")).gene)

    def test_mapq_and_gene_only(self):
        ann = self.annotation(exons("g", "t", (100, 300)))
        r = read(100, "200M", mapq=19)
        self.assertEqual(ann.assign(r), Assignment(None, None, "low_mapq", "low_mapq"))
        self.assertEqual(ann.assign(r, 19), Assignment("g", None, "assigned", "unspliced"))

    def test_transcript_only_and_cross_strand_ambiguity(self):
        gtf = exons("g", "t", (100, 200), (300, 400))
        r = read(100, "100M100N100M")
        ann = self.annotation(gtf + exons("h", "u", (100, 400), strand="-"))
        self.assertEqual(ann.assign(r), Assignment(None, "t", "multi_gene", "strict_isoform"))
        ann = self.annotation(gtf + exons("h", "u", (100, 200), (300, 400), strand="-"))
        self.assertEqual(ann.assign(r), Assignment(None, None, "multi_gene", "ambiguous_gene"))

    def test_query_filters_and_anchor(self):
        ann = self.annotation(exons("g", "t", (192, 200), (300, 502)))
        for cigar, expected in (
            ("8M100N141M", "short_alignment"),
            ("8M100N141M1I", "unique_full_chain_off_ends"),
            ("7M100N202M", "short_exon_anchor"),
            ("45H45S8M100N202M", "strict_isoform"),
            ("46H45S8M100N202M", "low_query_coverage"),
        ):
            with self.subTest(cigar=cigar):
                r = read(193 if cigar.startswith("7M") else 192, cigar)
                self.assertEqual(ann.assign(r).transcript_status, expected)

    def test_endpoints_and_exact_junctions(self):
        ann = self.annotation(exons("g", "t", (100, 200), (300, 420)))
        for start, cigar, expected in (
            (150, "50M100N120M", "strict_isoform"),
            (151, "49M100N120M", "unique_full_chain_off_ends"),
            (80, "120M100N140M", "strict_isoform"),
            (100, "100M100N141M", "ends_overrun_models"),
            (100, "99M101N120M", "unannotated_junction"),
        ):
            with self.subTest(cigar=cigar):
                call = ann.assign(read(start, cigar))
                self.assertEqual(call.transcript_status, expected)
                self.assertEqual(call.transcript, "t" if expected == "strict_isoform" else None)

    def test_partial_chains_compete_with_full_chains(self):
        long = exons("g", "long", (0, 50), (100, 200), (300, 400))
        short = exons("g", "short", (100, 200), (300, 400))
        r = read(100, "100M100N100M")
        self.assertEqual(self.annotation(long).assign(r).transcript_status, "unique_partial_chain")
        call = self.annotation(long + short).assign(r)
        self.assertEqual(call, Assignment("g", None, "assigned", "ambiguous_transcript"))

    def test_known_introns_must_form_one_chain(self):
        ann = self.annotation(exons("g", "t", (100, 200), (300, 400))
                              + exons("g", "u", (300, 400), (500, 600)))
        call = ann.assign(read(100, "100M100N100M100N100M"))
        self.assertEqual(call.transcript_status, "known_junctions_no_matching_chain")
        self.assertIsNone(call.transcript)
