import csv
import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.sparse import csr_matrix

from isoflora.extras import barnyard, cluster


class ExtrasTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)

    def rows(self, name):
        with (self.out / name).open(encoding="utf-8") as f:
            return list(csv.DictReader(f, delimiter="\t"))

    def test_barnyard_boundaries(self):
        matrix = csr_matrix([
            [1800, 0, 1000, 900, 1000, 0],
            [100, 1000, 1000, 900, 0, 0],
            [100, 0, 0, 0, 200, 0],
        ])
        result = barnyard(matrix, ["hs_a", "mm_a", "other"], list("abcdef"), self.out)
        json.dumps(result, allow_nan=False)
        self.assertEqual(result["ambient_removed"], 2)
        self.assertEqual(result["retained"], 4)
        for name in ["human", "mouse", "mixed", "unclassified"]:
            self.assertEqual(result[name], 1)
        self.assertAlmostEqual(result["mixed_rate"], 1 / 3)
        self.assertAlmostEqual(result["overall_purity"], 2800 / 3000)
        rows = self.rows("barnyard_per_cell.tsv")
        self.assertEqual([r["barcode"] for r in rows], list("abcdef"))
        self.assertEqual([r["low_signal"] for r in rows], list("000101"))
        self.assertEqual(rows[0]["human_fraction"], "0.9")
        self.assertEqual(rows[5]["mouse_fraction"], "")

    def test_barnyard_missing_denominators(self):
        result = barnyard(csr_matrix([[99]]), ["g"], ["c"], self.out, ambient=0)
        self.assertIsNone(result["overall_purity"])
        self.assertIsNone(result["mixed_rate"])
        self.assertEqual(result["unclassified"], 1)

    def test_invalid_inputs(self):
        for opts in [{"ambient": -1}, {"threshold": 0.5}, {"threshold": 1.01}]:
            with self.assertRaises(ValueError):
                barnyard(csr_matrix([[1]]), ["hs_a"], ["c"], self.out, **opts)
        for values in [[[1, 2]], [[-1]], [[0.5]]]:
            with self.assertRaises(ValueError):
                cluster(csr_matrix(values), ["g"], ["c"], self.out)

    def test_small_clusters_have_no_coordinates(self):
        for matrix, status in [
            (csr_matrix((0, 0)), "too_few_cells"),
            (csr_matrix([[1, 1, 0, 1]]), "too_few_cells"),
            (csr_matrix([[1, 1, 1, 1], [0, 0, 0, 0]]), "too_few_genes"),
            (csr_matrix([[1, 2, 1, 1], [2, 4, 2, 2]]), "identical_profiles"),
        ]:
            genes = list("ab"[:matrix.shape[0]])
            cells = list("cdef"[:matrix.shape[1]])
            result = cluster(matrix, genes, cells, self.out)
            self.assertEqual(result["status"], status)
            self.assertFalse(result["clustered_cells"])
            rows = self.rows("rna_cluster.tsv")
            self.assertEqual(len(rows), len(cells))
            for row in rows:
                self.assertEqual(row["status"], "unassigned" if row["umis"] == "0" else status)
                self.assertEqual(row["umap_1"] + row["umap_2"] + row["cluster"], "")

    def test_dependency_message(self):
        with patch.dict(sys.modules, {"igraph": None}):
            with self.assertRaisesRegex(RuntimeError, r"pip install 'isoflora\[cluster\]'"):
                cluster(csr_matrix([[0, 1, 2, 3], [1, 1, 1, 1]]),
                        list("ab"), list("cdef"), self.out)

    @unittest.skipUnless(all(importlib.util.find_spec(pkg) for pkg in ["scanpy", "igraph"]),
                         "install isoflora[cluster] for the Scanpy integration test")
    def test_scanpy_embedding(self):
        import anndata

        counts = np.random.default_rng(7).poisson(2, size=(30, 25))
        counts[-1] = 0
        counts[:, 0] = 0
        result = cluster(csr_matrix(counts), [f"g{i}" for i in range(30)],
                         [f"c{i}" for i in range(25)], self.out)
        self.assertEqual(result["status"], "scanpy")
        self.assertEqual(result["clustered_cells"], 24)
        self.assertGreater(result["clusters"], 0)
        adata = anndata.read_h5ad(self.out / "rna_cluster.h5ad")
        np.testing.assert_array_equal(adata.layers["counts"].toarray(), counts[:-1, 1:].T)
        rows = self.rows("rna_cluster.tsv")
        self.assertEqual(rows[0]["status"], "unassigned")
        self.assertEqual(list(adata.obs_names), [r["barcode"] for r in rows[1:]])
        np.testing.assert_allclose(adata.obsm["X_umap"], [
            [float(r["umap_1"]), float(r["umap_2"])] for r in rows[1:]
        ])
