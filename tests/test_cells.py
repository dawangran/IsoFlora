"""Candidate calls, optional background evidence and reuse of existing matrices."""
import csv
from contextlib import redirect_stderr, redirect_stdout
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import fisher_exact

from isoflora.ambient import enrichment
from isoflora.cells import call_cells
from isoflora.cli import main
from isoflora.matrix import _mex
from isoflora.mex import read_mex


def auto(values):
    return call_cells(values, list(map(str, range(len(values)))))


class RankTests(unittest.TestCase):
    def test_abstain(self):
        for values, reason in (([], "no_positive_counts"), ([0]*200, "no_positive_counts"),
                               ([500]*19 + [0], "insufficient_barcodes"),
                               ([200]*9 + [40] + [3]*100, "insufficient_depth"),
                               ([100]*2000, "no_separation"), ([100]*10 + [60]*10, "no_separation")):
            calls = auto(values)
            self.assertEqual(calls.summary["status"], reason)
            self.assertIsNone(calls.summary["threshold_umis"])
            self.assertFalse(calls.called.any())

    def test_ties_and_zeros(self):
        values = [100, 2, 0, 50, 2] * 5
        calls = auto(values)
        self.assertEqual(calls.summary["threshold_umis"], 50)
        self.assertEqual(calls.summary["boundary"], "gap")
        np.testing.assert_array_equal(calls.called, [1, 0, 0, 1, 0] * 5)
        np.testing.assert_equal(calls.rank, [3, 15.5, 0, 8, 15.5] * 5)
        self.assertEqual(calls.summary["called_umis"], 750)
        self.assertEqual(calls.reason[2], "zero_umis")

    def test_drop_with_no_threefold_gap(self):
        values = np.r_[np.full(100, 300), np.arange(290, 10, -10), np.full(800, 10)]
        result = auto(values)
        self.assertEqual(result.summary["boundary"], "rank_window")
        self.assertTrue(result.called[:100].all())
        self.assertFalse(result.called[-800:].any())
        perm = np.random.default_rng(30).permutation(values.size)
        shuffled = auto(values[perm])
        np.testing.assert_array_equal(result.called[perm], shuffled.called)
        np.testing.assert_equal(result.rank[perm], shuffled.rank)

    def test_invalid_and_fixed(self):
        for values, cells, kwargs in (([1], ["a"], {"method": "list"}), ([1], [], {}),
                                      ([1, 3], ["a", "a"], {}), ([2.5], ["a"], {}),
                                      ([-1], ["a"], {}), ([1], ["a"], {"method": "fixed", "min_umis": 0})):
            with self.assertRaises(ValueError):
                call_cells(values, cells, **kwargs)
        calls = call_cells([10, 0, 9], list("abc"), method="fixed", min_umis=10)
        np.testing.assert_array_equal(calls.called, [1, 0, 0])
        self.assertIsNone(call_cells([1], ["a"], method="off").called)


def example(n=250):
    # Low pool 4*n UMIs spread between two genes. Only the first candidate
    # contains the third gene. The rest match the background exactly.
    data = np.array([[40, 40, 20]] + [[50, 50, 0]]*9 + [[2, 2, 0]]*n).T
    return csr_matrix(data)


class EnrichmentTests(unittest.TestCase):
    def test_agrees_with_single_table_fisher(self):
        m = example()
        totals = np.asarray(m.sum(axis=0)).ravel()
        ev = enrichment(m, totals, auto(totals).called)
        self.assertEqual(ev.summary["enriched_barcodes"], 1)
        self.assertEqual(ev.best_gene[0], 2)
        self.assertEqual(ev.summary["background_umis"], 1000)
        _, p = fisher_exact([[20, 80], [0, 1000]], alternative="greater")
        self.assertAlmostEqual(ev.adjusted[0] / (p * 3 * 10), 1, places=9)
        self.assertTrue((ev.adjusted[1:] == 1).all())

    def test_all_singletons(self):
        m = csr_matrix(np.column_stack([np.ones(100), np.tile([4]+[0]*99, (250, 1)).T]), dtype=int)
        totals = np.asarray(m.sum(axis=0)).ravel()
        ev = enrichment(m, totals, totals > 5)
        self.assertEqual(ev.summary["ambient_status"], "ok")
        self.assertFalse(ev.supported.any())
        self.assertEqual(ev.best_gene[0], -1)


class MatrixCommandTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name)
        self.genes = self.base / "genes"
        self.labels = [("g", "Gene1"), ("m", "mm_Mt-a"), ("h", "Gene2")]

    def invoke(self, *extra, name="out", error=None):
        out = self.base / name
        err = io.StringIO()
        with redirect_stderr(err), redirect_stdout(io.StringIO()):
            status = main(["call-cells", "--sample", "demo", "--out-dir", str(out),
                           "--matrix", str(self.genes), "--min-genes", "1", *map(str, extra)])
        self.assertEqual(status, int(error is not None), err.getvalue())
        if error:
            self.assertIn(error, err.getvalue())
            return
        self.assertEqual(json.loads((out / "manifest.json").read_text())["status"], "complete")
        return out, json.loads((out / "qc/summary.json").read_text())["cell_calling"]

    def small(self):
        _mex(self.genes, csr_matrix([[10, 1, 3, 0], [0, 4, 0, 0], [1, 0, 0, 0]]),
             self.labels, list("abcd"), "Gene")

    def test_transcript_alignment_filters_and_mito(self):
        self.small()
        tx = self.base / "tx"
        _mex(tx, csr_matrix([[3, 2, 1, 0]]), [("t", "T")], list("cbad"), "Transcript")
        out, calls = self.invoke("--transcript-matrix", tx, "--min-umis", 5)
        self.assertEqual(calls["method"], "fixed")
        self.assertEqual((calls["called_barcodes"], calls["qc_pass_barcodes"], calls["selected_barcodes"]),
                         (2, 2, 1))
        self.assertEqual((out / "qc/mitochondrial_genes.txt").read_text(), "m\n")
        self.assertFalse((out / "matrix/raw").exists())
        for layer, ids, values in (("called", ["a", "b"], [[1, 2]]), ("filtered", ["a"], [[1]])):
            matrix, _, cb = read_mex(out / "matrix" / layer / "transcript", "Transcript")
            self.assertEqual(cb, ids)
            self.assertEqual(cb, read_mex(out / "matrix" / layer / "gene")[2])
            np.testing.assert_equal(matrix.toarray(), values)
        with (out / "qc/cell_calls.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual([(r["called"], r["qc_pass"], r["passed"]) for r in rows],
                         [("1","1","1"), ("1","0","0"), ("0","1","0"), ("0","0","0")])
        self.assertEqual([r["qc_reason"] for r in rows], ["pass", "high_mito", "pass", "zero_umis"])
        (tx / "barcodes.tsv.gz").rename(tx / "old.gz")
        (tx / "barcodes.tsv").write_text("a\nb\nc\ne\n")
        self.invoke("--transcript-matrix", tx, name="err", error="barcode sets differ")

    def test_list_exact_matches_and_override(self):
        self.small()
        ids = self.base / "cells.txt"
        ids.write_text("c\nb\nd\na-1\n")
        mt = self.base / "mt.txt"
        mt.write_text("h\n")
        out, calls = self.invoke("--cell-list", ids, "--mito-genes", mt)
        self.assertEqual(calls["method"], "list")
        self.assertEqual(calls["unobserved_ids"], 1)
        self.assertEqual((out / "qc/selected_barcodes.txt").read_text(), "b\nc\n")
        for i, (text, err) in enumerate((("a-1\n", "No IDs"), ("a\na\n", "unique ID"))):
            ids.write_text(text)
            self.invoke("--cell-list", ids, name=f"err{i}", error=err)
        mt.write_text("bad")
        self.invoke("--mito-genes", mt, name="badmt", error="Unknown gene IDs")

    def test_empty_and_off(self):
        _mex(self.genes, csr_matrix((3, 0), dtype=int), self.labels, [], "Gene")
        out, calls = self.invoke("--ambient-check", "audit")
        self.assertEqual(calls["status"], "no_positive_counts")
        self.assertEqual(calls["ambient_status"], "no_candidates")
        self.assertEqual(read_mex(out / "matrix/called/gene")[0].shape, (3, 0))
        out, calls = self.invoke("--cell-calling", "off", name="off")
        self.assertIsNone(calls["called_barcodes"])
        self.assertFalse((out / "matrix/called").exists())

    def test_ambient_selection(self):
        m = example()
        _mex(self.genes, m, self.labels, list(map(str, range(m.shape[1]))), "Gene")
        for mode, selected in (("audit", 10), ("require", 1)):
            out, calls = self.invoke("--ambient-check", mode, "--max-mito", 1, name=mode)
            self.assertEqual(calls["method"], "auto")
            self.assertEqual(calls["abundance_candidates"], 10)
            self.assertEqual(calls["enriched_barcodes"], 1)
            self.assertEqual(calls["enriched_qc_pass"], 1)
            self.assertEqual(calls["enriched_top_genes"], "Gene2 (1)")
            self.assertEqual(calls["selected_barcodes"], selected)
            self.assertEqual((out / "qc/enriched_barcodes.txt").read_text(), "0\n")
            with (out / "qc/ambient_evidence.tsv").open() as f:
                rows = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual(len(rows), 10)
            self.assertEqual(rows[0]["top_gene_id"], "h")

    def test_insufficient_background(self):
        m = example(249)
        _mex(self.genes, m, self.labels, list(map(str, range(m.shape[1]))), "Gene")
        for mode, n in (("audit", 10), ("require", 0)):
            out, calls = self.invoke("--ambient-check", mode, name=mode)
            self.assertEqual(calls["ambient_status"], "insufficient_background")
            self.assertIsNone(calls["enriched_barcodes"])
            self.assertEqual(calls["called_barcodes"], n)
            with (out / "qc/ambient_evidence.tsv").open() as f:
                self.assertEqual(next(csv.DictReader(f, delimiter="\t"))["enriched"], "")

    def test_incompatible_arguments(self):
        self.small()
        for args, err in ((["--min-umis", 0], "positive"), (["--cell-calling", "list"], "--cell-list"),
                          (["--cell-calling", "auto", "--min-umis", 5], "neither"),
                          (["--ambient-check", "audit", "--min-umis", 5], "requires")):
            self.invoke(*args, error=err)
