"""Counting, grouping and QC checks with no external tools."""
import csv
from contextlib import redirect_stderr, redirect_stdout
import gzip
import io
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import pysam

from isoflora.cli import main
from isoflora.count import directional
from isoflora.matrix import _expected


A, B = "A" * 20, "T" * 20
U1, U2, U3 = "A" * 10, "A" * 9 + "C", "G" * 10
T1, T2 = "100M100N100M", "100M300N100M"


def matrix(root, layer, kind):
    folder = root / "matrix" / layer / kind
    with gzip.open(folder / "matrix.mtx.gz", "rt") as f:
        next(f)
        m, n, nonzero = map(int, next(f).split())
        result = np.zeros((m, n))
        for line in f:
            r, c, value = line.split()
            result[int(r)-1, int(c)-1] += float(value)
        assert nonzero == np.count_nonzero(result)
    return result


class CountingTests(unittest.TestCase):
    def test_directional(self):
        self.assertEqual(directional({"AAA": 5, "AAT": 3, "ATT": 1, "TTT": 1}),
                         {u: "AAA" for u in ("AAA", "AAT", "ATT", "TTT")})
        self.assertEqual(directional({"AAT": 1, "AAA": 1}), {"AAA": "AAA", "AAT": "AAA"})
        self.assertEqual(directional({"AAA": 4, "AAT": 3}), {"AAA": "AAA", "AAT": "AAT"})

    def test_rarefaction(self):
        for k in (0, 1, 5, 67, 150, 200):
            expected = sum(1 - math.comb(200 - copies, k) / math.comb(200, k)
                           for copies in (1, 10, 10, 179))
            self.assertAlmostEqual(_expected({1: 1, 10: 2, 179: 1}, 200, k), expected)

    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name)
        self.gtf = self.base / "ref.gtf"
        with self.gtf.open("w") as f:
            for chrom, gene, tx, starts in (("1", "hs_G", "T1", [100, 300]),
                                            ("1", "hs_G", "T2", [100, 500]),
                                            ("MT", "mm_H", "T3", [100])):
                for start in starts:
                    f.write(f'{chrom}\ttest\texon\t{start+1}\t{start+100}\t.\t+\t.\t'
                            f'gene_id "{gene}"; transcript_id "{tx}";\n')
        self.bam = self.base / "s.bam"

    def write_bam(self, rows):
        header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": k, "LN": 1000} for k in ("1", "MT")]}
        with pysam.AlignmentFile(self.bam, "wb", header=header) as f:
            for rid, cb, ur, db, cigar, flag, chrom in rows:
                r = pysam.AlignedSegment(f.header)
                r.query_name = f"{rid}|||CB:Z:{cb}|||UR:Z:{ur}" + (f"|||DB:Z:{db}" if db else "")
                r.flag = flag
                if not flag & 4:
                    r.reference_id, r.reference_start = chrom, 100
                    r.cigarstring = cigar
                    r.mapping_quality = 60
                f.write(r)

    def invoke(self, *extra, out="result", error=None):
        folder = self.base / out
        stderr = io.StringIO()
        with redirect_stdout(io.StringIO()), redirect_stderr(stderr):
            status = main(["run", "--sample", "<s>", "--bam", str(self.bam),
                           "--gtf", str(self.gtf), "--out-dir", str(folder), "--threads", "1", *extra])
        if error is not None:
            self.assertEqual(status, 1)
            self.assertIn(error, stderr.getvalue())
        else:
            self.assertEqual(status, 0, stderr.getvalue())
            self.assertEqual(json.loads((folder / "manifest.json").read_text())["status"], "complete")
        return folder

    def test_private_counting_scratch(self):
        scratch = self.base / "scratch files"
        scratch.mkdir()
        sentinel = scratch / "existing"
        sentinel.write_text("untouched")
        self.write_bam([("a", A, U1, None, T1, 0, 0)])
        baseline = self.invoke("--cell-calling", "off")
        alt = self.invoke("--cell-calling", "off", "--scratch-dir", str(scratch), out="elsewhere")
        self.assertEqual((baseline/"tagged.bam").read_bytes(), (alt/"tagged.bam").read_bytes())
        self.assertEqual([sentinel], list(scratch.iterdir()))
        self.invoke("--scratch-dir", str(sentinel), out="invalid", error="--scratch-dir")
        self.write_bam([("a", A, U1, None, T1, 0, 0)] * 2)
        self.invoke("--scratch-dir", str(scratch), out="failed", error="Duplicate primary")
        self.assertEqual([sentinel], list(scratch.iterdir()))
        self.assertEqual(sentinel.read_text(), "untouched")

    def test_counts_and_matrices(self):
        self.write_bam([
            ("a", A, U1, "C1", T1, 0, 0),
            ("a", A, U1, "C1", T1, 256, 0),
            ("a", A, U1, "C1", T1, 2048, 0),
            ("b", A, U1, "C1", T1, 0, 0),
            ("c", A, U2, "C1", T2, 0, 0),
            ("d", A, U3, "C1", T1, 0, 0),
            ("e", B, U1, "C2", T1, 0, 0),
            ("f", B, U1, "C2", "100M", 0, 1),
            ("g", B, U2, "C2", None, 4, -1),
        ])
        args = ["--min-genes", "1", "--min-cells", "1", "--mixed", "--ambient-umis", "1"]
        orig = self.bam.read_bytes()
        folder = self.invoke(*args)
        stats = json.loads((folder / "qc/summary.json").read_text())
        self.assertEqual(stats["excluded_nonprimary"], 2)
        self.assertEqual(stats["primary_reads"], 7)
        self.assertEqual(stats["barnyard"]["mixed"], 1)
        self.assertAlmostEqual(stats["gene_saturation"], 1/6)
        np.testing.assert_equal(matrix(folder, "raw", "gene"), [[3, 1], [0, 1]])
        np.testing.assert_equal(matrix(folder, "raw", "transcript"), [[2, 1], [1, 0]])
        np.testing.assert_equal(matrix(folder, "filtered", "gene"), [[3], [0]])
        with gzip.open(folder / "qc/transcript_counts.tsv.gz", "rt") as f:
            txs = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual([row["transcript_id"] for row in txs], ["T1", "T2"])
        self.assertEqual([row["raw_umis"] for row in txs], ["3", "1"])
        self.assertEqual([row["filtered_umis"] for row in txs], ["2", "1"])
        self.assertEqual(float(txs[0]["raw_isoform_fraction"]), 3/4)
        self.assertEqual(float(txs[0]["filtered_isoform_fraction"]), 2/3)
        np.testing.assert_allclose(matrix(folder, "normalized", "gene"), [[math.log10(10001)]])
        self.assertIn("&lt;s&gt;", (folder / "report.html").read_text())
        folder = self.invoke(*args, "--umi-method", "directional", "--cell-key", "DB", out="corrected")
        np.testing.assert_equal(matrix(folder, "raw", "gene"), [[2, 1], [0, 1]])
        np.testing.assert_equal(matrix(folder, "raw", "transcript"), [[1, 1]])
        with gzip.open(folder / "assignments.tsv.gz", "rt") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual([r["tx_conflict"] for r in rows], list("1110000"))
        self.assertEqual(rows[2]["cell"], "C1")
        self.assertEqual(rows[2]["UB"], U1)
        with pysam.AlignmentFile(folder / "tagged.bam", require_index=True) as f:
            reads = list(f)
        self.assertEqual(len(reads), 7)
        self.assertEqual(reads[2].get_tag("UB"), U1)
        self.assertEqual(reads[2].get_tag("UR"), U2)
        self.assertEqual(reads[2].get_tag("TX"), "T2")
        self.assertFalse(reads[-1].has_tag("UB"))
        self.assertEqual(orig, self.bam.read_bytes())
        self.invoke(error="new output directory")

    def test_auto_abstains_without_falling_back_to_qc(self):
        self.write_bam([("a", A, U1, "same", T1, 0, 0), ("b", B, U1, "same", T1, 0, 0)])
        folder = self.invoke("--cell-calling", "auto", "--min-genes", "1")
        stats = json.loads((folder / "qc/summary.json").read_text())["cell_calling"]
        self.assertEqual(stats["status"], "insufficient_barcodes")
        self.assertEqual(stats["qc_pass_barcodes"], 2)
        self.assertEqual(stats["selected_barcodes"], 0)
        self.assertEqual(matrix(folder, "raw", "gene").shape, (2, 2))
        self.assertEqual(matrix(folder, "filtered", "transcript").shape, (1, 0))

    def test_label_grouping(self):
        self.write_bam([("a", A, U1, "same", T1, 0, 0), ("b", B, U1, "same", T1, 0, 0)])
        folder = self.invoke("--cell-key", "DB")
        np.testing.assert_equal(matrix(folder, "raw", "gene"), [[1], [0]])
        self.assertEqual(matrix(folder, "filtered", "gene").shape, (2, 0))

    def test_empty_input(self):
        self.write_bam([])
        folder = self.invoke("--cluster")
        stats = json.loads((folder / "qc/summary.json").read_text())
        self.assertIsNone(stats["gene_saturation"])
        self.assertEqual(stats["passing_barcodes"], 0)
        self.assertEqual(matrix(folder, "raw", "gene").shape, (2, 0))
        self.assertEqual(matrix(folder, "raw", "transcript").shape, (0, 0))

    def test_invalid_records(self):
        r = ("a", A, U1, "same", T1, 0, 0)
        for i, (rows, reason) in enumerate((
                ([r, r], "Duplicate primary"),
                ([r, ("b", A, U2, "other", T1, 0, 0)], "inconsistent DB"),
                ([("b", A, U2, "other|||1", T1, 0, 0)], "malformed"),
                ([("b", A, U2, "same", T1, 0, 1), r], "coordinate sorted"),
                ([("b", A, U2, "same", T1, 1024, 1)], "before feature"))):
            self.write_bam(rows)
            folder = self.invoke(out=str(i), error=reason)
            self.assertEqual(json.loads((folder / "manifest.json").read_text())["status"], "failed")
        self.write_bam([("a", A, U1, None, T1, 0, 0)])
        self.invoke("--cell-key", "DB", error="requires a DB tag")

    def test_qc_mismatch(self):
        self.write_bam([])
        qc = self.bam.with_suffix(".qc.tsv")
        columns = "sample raw_fastq_reads model_reads barcode_corrected_reads valid_reads aligned_mapped_reads"
        for i, row in enumerate(("other 0 0 0 0 0", "s 0 0", "s 1 1 1 1 1")):
            qc.write_text(columns.replace(" ", "\t") + "\n" + row.replace(" ", "\t") + "\n")
            self.invoke(out=str(i), error="QC table" if i < 2 else "disagrees")
