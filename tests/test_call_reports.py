from argparse import Namespace
from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from isoflora.report import report
from isoflora.workbook import workbook


class CallReportsTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.qc = self.root / "qc"
        self.qc.mkdir()
        self.args = Namespace(command="call-cells", sample="<demo>", min_genes=1, max_mito=.2, min_cells=1)
        self.stats = {
            "observed_barcodes": 3, "gene_umis": 205, "transcript_umis": None,
            "passing_barcodes": 1, "gene_matrix": {"features": 20},
            "cell_calling": {"method": "fixed", "status": "called", "threshold_umis": 50,
                             "positive_barcodes": 3, "called_barcodes": 2, "called_umis": 200,
                             "qc_pass_barcodes": 2, "selected_barcodes": 1},
        }
        for name in ("cell_calls.tsv", "called_barcodes.txt", "selected_barcodes.txt"):
            (self.qc / name).touch()
        (self.qc / "per_barcode.tsv").write_text(
            "barcode\tprimary_reads\tmapped_reads\tgene_reads\tgene_umis\tgenes\tmito_umis\tmito_fraction\t"
            "transcript_umis\tpassed\tcalled\tqc_pass\tcall_reason\trank\n"
            "=A\t\t\t\t100\t15\t0\t0\t\t1\t1\t1\tat_or_above_threshold\t1.5\n"
            "B\t\t\t\t100\t14\t45\t0.45\t\t0\t1\t0\tat_or_above_threshold\t1.5\n"
            "C\t\t\t\t5\t3\t0\t0\t\t0\t0\t1\tbelow_threshold\t3\n", encoding="utf-8")

    def html(self):
        report(self.root, self.stats, self.args)
        return (self.root / "report.html").read_text(encoding="utf-8")

    def test_matrix_report(self):
        page = self.html()
        for item in ("&lt;demo&gt;", "固定阈值", "阈值 50 UMI", "MT-", "细胞候选", "最终入选",
                     "qc/cell_calls.tsv", "qc/called_barcodes.txt", "qc/selected_barcodes.txt"):
            self.assertIn(item, page)
        for item in ("主记录", "饱和度", "降采样", "转录本 UMI", "MAPQ"):
            self.assertNotIn(item, page)
        self.assertEqual(page.count("<circle"), 2)

    def test_explicit_mitochondrial_ids(self):
        self.args.mito_genes = Path("mito.txt")
        page = self.html()
        self.assertIn("--mito-genes 提供的基因 ID", page)
        self.assertNotIn("MT-", page)

    def test_no_decision_and_unknown_status(self):
        self.stats["passing_barcodes"] = 0
        calls = self.stats["cell_calling"]
        calls.update(method="auto", status="insufficient_depth", threshold_umis=None,
                     called_barcodes=0, called_umis=0, selected_barcodes=0)
        page = self.html()
        self.assertIn("分子深度不足", page)
        self.assertIn("双峰", page)
        self.assertNotIn("Fisher", page)
        self.assertIn("没有条码入选", page)
        self.assertNotIn("stroke-dasharray", page)
        calls["status"] = "<unrecognized>"
        self.assertIn("&lt;unrecognized&gt;", self.html())

    def test_ambient_modes(self):
        calls = self.stats["cell_calling"]
        calls.update(method="auto", ambient_check="audit", ambient_status="ok", abundance_candidates=2,
                     background_barcodes=500, background_umis=1200, enriched_barcodes=1)
        for name in ("ambient_evidence.tsv", "enriched_barcodes.txt"):
            (self.qc / name).touch()
        page = self.html()
        for item in ("仅展示证据", "显著富集条码</th><td>1", "细胞候选</th><td>2",
                     "1–5", "Fisher", "Bonferroni", "0.05", "双峰", "标记基因",
                     "qc/ambient_evidence.tsv", "qc/enriched_barcodes.txt"):
            self.assertIn(item, page)
        calls.update(ambient_check="require", ambient_status="insufficient_background",
                     status="insufficient_background", background_umis=50, background_barcodes=25,
                     enriched_barcodes=None, called_barcodes=0, called_umis=0, selected_barcodes=0)
        self.stats["passing_barcodes"] = 0
        page = self.html()
        self.assertIn("背景证据不足", page)
        self.assertIn("显著富集条码</th><td>—", page)
        self.assertIn("仅将有显著富集证据", page)
        self.assertNotIn("仅展示证据", page)

    @unittest.skipUnless(find_spec("openpyxl"), "install isoflora[excel] to read the workbook")
    def test_ambient_workbook(self):
        from openpyxl import load_workbook

        self.stats["cell_calling"].update(
            method="auto", ambient_check="require", ambient_status="ok", abundance_candidates=2,
            background_barcodes=500, background_umis=1200, enriched_barcodes=0,
            status="no_enriched_candidates", called_barcodes=0, called_umis=0, selected_barcodes=0)
        self.stats["passing_barcodes"] = 0
        workbook(self.root, self.stats, self.args)
        book = load_workbook(self.qc / "metrics_summary.xlsx")
        self.addCleanup(book.close)
        summary = {k: (value, detail) for k, value, detail in list(book["样本概览"].values)[2:]}
        self.assertEqual(summary["背景检验模式"][0], "require")
        self.assertEqual(summary["丰度初筛条码"][0], 2)
        self.assertEqual(summary["显著富集条码"][0], 0)
        self.assertIn("未发现显著富集", summary["判定状态"][0])
        self.assertIn("双峰", summary["判定方法"][1])
        self.assertIn("Bonferroni", summary["显著富集条码"][1])

    def test_legacy_report(self):
        del self.stats["cell_calling"]
        self.stats.update(primary_reads=210, mapped_reads=208, gene_saturation=.01,
                          corrected_reads=1, conflicting_molecules=0, transcript_umis=5)
        self.args = Namespace(sample="sample", cell_key="CB", umi_method="exact", min_mapq=20,
                              min_genes=1, max_mito=.2)
        (self.qc / "saturation.tsv").write_text(
            "fraction\tgene_reads\texpected_molecules\texpected_saturation\n1\t207\t205\t0.01\n")
        page = self.html()
        self.assertIn("基因测序饱和度 1.00%", page)
        self.assertIn("仅按质控筛选", page)
        self.assertEqual(page.count("<svg"), 2)

    @unittest.skipUnless(find_spec("openpyxl"), "install isoflora[excel] to read the workbook")
    def test_matrix_workbook(self):
        from openpyxl import load_workbook

        workbook(self.root, self.stats, self.args)
        book = load_workbook(self.qc / "metrics_summary.xlsx")
        self.addCleanup(book.close)
        self.assertNotIn("饱和度", book.sheetnames)
        summary = {key: value for key, value, _ in list(book["样本概览"].values)[2:]}
        self.assertNotIn("比对率", summary)
        self.assertNotIn("严格转录本分子", summary)
        self.assertEqual(summary["基因 UMI 阈值"], 50)
        self.assertEqual(summary["细胞候选"], 2)
        self.assertEqual(summary["最终入选"], 1)
        self.assertAlmostEqual(summary["质控通过率"], 2 / 3)
        self.assertAlmostEqual(summary["最终入选率"], 1 / 3)
        barcode = book["条码质控"]
        self.assertEqual(barcode["A3"].data_type, "s")
        fields = list(barcode.values)[1]
        rows = [dict(zip(fields, row)) for row in list(barcode.values)[2:]]
        self.assertIsNone(rows[0]["主记录"])
        self.assertIsNone(rows[0]["转录本分子"])
        self.assertEqual(rows[0]["排名"], 1.5)
        self.assertEqual([r["通过质控"] for r in rows], [True, False, True])
        self.assertEqual([r["细胞候选"] for r in rows], [True, True, False])
        self.assertEqual([r["最终入选"] for r in rows], [True, False, False])
