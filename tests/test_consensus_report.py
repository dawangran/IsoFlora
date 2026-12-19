"""Consensus reports distinguish molecule-level evidence from read counts."""
from argparse import Namespace
from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from isoflora.report import report
from isoflora.workbook import workbook


class ConsensusReportTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.qc = self.root / "qc"
        self.qc.mkdir()
        self.files = ("paths.tsv.gz", "molecules.tsv.gz", "boundary_exclusions.tsv.gz", "qc/path_support.tsv.gz")
        for path in self.files:
            (self.root / path).touch()
        (self.qc / "per_barcode.tsv").write_text(
            "barcode\tgene_umis\ttranscript_umis\tpassed\nCB1\t8\t3\t1\nCB2\t2\t1\t0\n",
            encoding="utf-8")
        (self.qc / "saturation.tsv").write_text(
            "fraction\tgene_reads\texpected_molecules\texpected_saturation\n1\t20\t10\t0.5\n",
            encoding="utf-8")
        self.args = Namespace(command="run", sample="sample", cell_key="CB", umi_method="exact",
                              min_mapq=20, min_genes=1, max_mito=.2, isoform_mode="consensus")
        self.stats = {
            "gene_umis": 10, "transcript_umis": 4, "gene_saturation": .5, "corrected_reads": 0,
            "conflicting_molecules": 1, "observed_barcodes": 2, "passing_barcodes": 1,
            "transcript_status": {"no_gene": 9},
            "consensus": {
                "raw": dict(unique=3, joint=1, ambiguous=2, conflict=1, unsupported=3),
                "filtered": dict(unique=2, joint=1, ambiguous=2, conflict=0, unsupported=3),
            },
        }

    def html(self):
        report(self.root, self.stats, self.args)
        return (self.root / "report.html").read_text(encoding="utf-8")

    def test_consensus_with_independent_assembly(self):
        self.stats["assembly"] = {"models": 8}
        page = self.html()
        for text in ("分子共识 (consensus)", "共识转录本 UMI<b>4", "样本组装", "转录本判定（读段）",
                     "(joint)</th><td>1</td><td>1", "(ambiguous)</th><td>2</td><td>2",
                     "(conflict)</th><td>1</td><td>0", "(unsupported)</th><td>3</td><td>3",
                     "基因 UMI 总数</th><td>10</td><td>8", "计入转录本矩阵</th><td>4</td><td>3",
                     "计入比例</th><td>40.00%</td><td>37.50%"):
            self.assertIn(text, page)
        for path in self.files:
            self.assertIn(f'href="{path}"', page)
        self.assertNotIn("严格转录本", page)
        self.assertNotIn("组装回贴", page)

    def test_empty_filtered_layer_and_missing_link(self):
        self.stats["passing_barcodes"] = 0
        self.stats["consensus"]["filtered"] = dict.fromkeys(self.stats["consensus"]["raw"], 0)
        (self.root / "paths.tsv.gz").unlink()
        page = self.html()
        self.assertIn("计入比例</th><td>40.00%</td><td>—", page)
        self.assertNotIn("paths.tsv.gz", page)

    @unittest.skipUnless(find_spec("openpyxl"), "install isoflora[excel] to read workbooks")
    def test_workbook(self):
        from openpyxl import load_workbook
        workbook(self.root, self.stats, self.args)
        book = load_workbook(self.qc / "metrics_summary.xlsx")
        self.addCleanup(book.close)
        overview = {k: v for k, v, _ in list(book["样本概览"].values)[2:]}
        self.assertEqual(overview["共识转录本分子"], 4)
        self.assertEqual(overview["转录本归属"], "分子共识 (consensus)")
        self.assertNotIn("组装回贴", book.sheetnames)
        sheet = book["分子共识"]
        values = {k: (a, b) for k, a, b in list(sheet.values)[2:]}
        self.assertEqual(values["计入转录本矩阵"], (4, 3))
        self.assertEqual(values["计入比例"], (.4, .375))
        links = {cell.hyperlink.target for cell in sheet["C"] if cell.hyperlink}
        self.assertEqual(links, {"../" + path for path in self.files})
        self.assertTrue(all((self.qc / path).is_file() for path in links))
        details = set(book["分项统计"].values)
        for layer, counts in self.stats["consensus"].items():
            for key, count in counts.items():
                self.assertIn((f"consensus.{layer}", key, count), details)
