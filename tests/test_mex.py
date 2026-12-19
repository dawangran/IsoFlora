import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from scipy.sparse import csr_matrix

from isoflora.mex import read_mex


HEADER = "%%MatrixMarket matrix coordinate integer general\n"


class MexTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.write("features.tsv", "g1\tAlpha\tGene Expression\ng2\tBeta\tGene Expression\n")
        self.write("barcodes.tsv", "C2\nC1\n")
        self.write("matrix.mtx", HEADER + "% input\n2 2 4\n2 1 1\n1 2 0\n1 1 3\n2 1 4\n")

    def write(self, name, text):
        opener = gzip.open if name.endswith(".gz") else open
        with opener(self.root / name, "wt", encoding="utf-8") as f:
            f.write(text)

    def test_mixed_compression_and_legacy_names(self):
        (self.root / "features.tsv").unlink()
        self.write("genes.tsv.gz", "g1\n二\tβ\n")
        m, features, cells = read_mex(self.root)
        self.assertEqual(features, [("g1", "g1"), ("二", "β")])
        self.assertEqual(cells, ["C2", "C1"])
        self.assertIsInstance(m, csr_matrix)
        self.assertEqual(m.dtype, np.dtype("int64"))
        self.assertEqual(m.nnz, 2)
        self.assertTrue(m.has_canonical_format)
        self.assertTrue((m.data > 0).all())
        np.testing.assert_array_equal(m.toarray(), [[3, 0], [5, 0]])

    def test_transcripts(self):
        with self.assertRaises(ValueError):
            read_mex(self.root, "Transcript")
        for p in self.root.iterdir():
            p.unlink()
        self.write("features.tsv.gz", "t1\t\tTranscript Expression\nt2\tGene|t2\tTranscript Expression\n")
        self.write("barcodes.tsv.gz", "A\n")
        self.write("matrix.mtx.gz", HEADER.replace("integer", "real") + "2 1 2\n1 1 1e1\n2 1 2.000\n")
        m, labels, _ = read_mex(self.root, "Transcript")
        self.assertEqual(labels, [("t1", "t1"), ("t2", "Gene|t2")])
        self.assertEqual(int(m.sum()), 12)
        for kind in ("Gene", "gene", "../"):
            with self.assertRaises(ValueError):
                read_mex(self.root, kind)

    def test_empty_axes(self):
        for m, n in ((2, 2), (0, 2), (2, 0), (0, 0)):
            self.write("features.tsv", "g1\ng2\n" if m else "")
            self.write("barcodes.tsv", "A\nB\n" if n else "")
            self.write("matrix.mtx", HEADER + f"{m} {n} 0\n")
            x, f, c = read_mex(self.root)
            self.assertEqual(x.shape, (m, n))
            self.assertEqual((len(f), len(c), x.nnz), (m, n, 0))

    def test_invalid_labels(self):
        for name, cases in {
            "features.tsv": ["g1\ta\ng1\tb\n", "\ng2\n", "g1\tA\tGene Expression\ng2\tB\tAntibody Capture\n"],
            "barcodes.tsv": ["A\nA\n", "A\n\n", "A\tB\nC\n", "A\nC\0\n"]
        }.items():
            original = (self.root / name).read_text()
            for text in cases:
                self.write(name, text)
                with self.subTest(text=text), self.assertRaises(ValueError):
                    read_mex(self.root)
            self.write(name, original)

    def test_missing_or_ambiguous(self):
        for name in ("features.tsv.gz", "genes.tsv", "barcodes.tsv.gz", "matrix.mtx.gz"):
            self.write(name, "")
            with self.subTest(name=name), self.assertRaises(ValueError):
                read_mex(self.root)
            (self.root / name).unlink()
        (self.root / "barcodes.tsv").unlink()
        with self.assertRaises(ValueError):
            read_mex(self.root)

    def test_invalid_counts(self):
        for value in ("1.5", "2.0000000000000000000001", "-1", "NaN", "inf", "1e999999",
                      "0.1e-999999", "1_000", str(2 ** 63)):
            self.write("matrix.mtx", HEADER.replace("integer", "real") + f"2 2 1\n1 2 {value}\n")
            with self.subTest(value=value), self.assertRaises(ValueError):
                read_mex(self.root)
        self.write("matrix.mtx", HEADER + f"2 2 2\n1 1 {2**63-1}\n1 1 1\n")
        with self.assertRaises(ValueError):
            read_mex(self.root)

    def test_bad_headers_sizes_and_indices(self):
        for text in ("", HEADER.replace("coordinate", "array") + "2 2\n1\n2\n3\n4\n",
                     HEADER.replace("general", "symmetric") + "2 2 0\n",
                     HEADER + "2 3 0\n", HEADER + "2 2 1000000000000\n",
                     HEADER + "2 2 0\n1 1 1\n", HEADER + "2 2 1\n0 1 1\n",
                     HEADER + "2 2 1\n2 3 1\n", HEADER + "2 2 1\n2 2 1.5\n"):
            self.write("matrix.mtx", text)
            with self.subTest(text=text), self.assertRaises(ValueError):
                read_mex(self.root)
