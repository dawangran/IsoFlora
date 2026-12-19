from argparse import Namespace
from importlib.util import find_spec
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from isoflora.workbook import workbook


class WorkbookTests(unittest.TestCase):
    def test_dependency_hint(self):
        with patch.dict(sys.modules, {"openpyxl": None}):
            with self.assertRaisesRegex(RuntimeError, r"pip install 'isoflora\[excel\]'"):
                workbook(Path("."), {}, Namespace())

    @unittest.skipUnless(find_spec("openpyxl"), "install isoflora[excel] to read the workbook")
    def test_summary(self):
        import openpyxl

        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            qc = root / "qc"
            qc.mkdir()
            args = Namespace(sample="=样本", cell_key="DB", umi_method="exact",
                             fastqs=[Path("=1+1"), Path("目录/b.fq.gz")])
            stats = dict(primary_reads=1001, excluded_nonprimary=3, mapped_reads=1001,
                         gene_reads=0, gene_umis=0, transcript_umis=0, corrected_reads=0,
                         conflicting_molecules=0, observed_barcodes=1001, passing_barcodes=0,
                         gene_saturation=None, gene_status={"ambiguous": 1001})
            with (qc / "per_barcode.tsv").open("w", encoding="utf-8") as f:
                f.write("barcode\tprimary_reads\tmapped_reads\tgene_reads\tgene_umis\tgenes\t"
                        "mito_umis\tmito_fraction\ttranscript_umis\tpassed\n")
                for i in range(1000):
                    f.write(f"条码{i:04d}\t1\t1\t0\t0\t0\t0\t\t0\t0\n")
                f.write("=1+2\t1\t1\t0\t0\t0\t0\t\t0\t0\n")
            (qc / "saturation.tsv").write_text(
                "fraction\tgene_reads\texpected_molecules\texpected_saturation\n1\t0\t0.0\t\n",
                encoding="utf-8")
            workbook(root, stats, args)
            book = openpyxl.load_workbook(qc / "metrics_summary.xlsx")
            overview = {k: v for k, v, _ in book["样本概览"].iter_rows(min_row=3, values_only=True)}
            self.assertEqual(overview["样本"], args.sample)
            self.assertEqual(overview["比对率"], 1)
            self.assertEqual(overview["基因归属率"], 0)
            self.assertIsNone(overview["基因测序饱和度"])
            self.assertEqual(book["条码质控"].max_row, 1002)
            self.assertEqual(book["条码质控"]["A3"].value, "=1+2")
            self.assertIsNone(book["条码质控"]["H3"].value)
            self.assertIsNone(book["饱和度"]["D3"].value)
            self.assertEqual(book["饱和度"]["A3"].number_format, "0.00%")
            self.assertFalse(any(c.data_type == "f" for ws in book for row in ws for c in row))
            self.assertIn("目录/b.fq.gz", [c.value for c in book["运行参数"]["B"]])
            book.close()
