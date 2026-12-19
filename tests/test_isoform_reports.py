"""Reporting distinguishes reference-guided assembly from assembled-mode quantification."""
from argparse import Namespace
from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from isoflora.report import report
from isoflora.workbook import workbook


class IsoformReportTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.qc = self.root / "qc"
        self.qc.mkdir()
        self.tx = self.root / "transcriptome"
        self.tx.mkdir()
        self.files = ("models.gtf", "models.fa", "model_links.tsv", "realignments.tsv.gz")
        for name in self.files:
            (self.tx / name).touch()
        (self.qc / "per_barcode.tsv").write_text(
            "barcode\tprimary_reads\tmapped_reads\tgene_reads\tgene_umis\tgenes\tmito_umis\tmito_fraction\t"
            "transcript_umis\tpassed\nCB1\t12\t11\t10\t8\t4\t0\t0\t3\t1\n", encoding="utf-8")
        (self.qc / "saturation.tsv").write_text(
            "fraction\tgene_reads\texpected_molecules\texpected_saturation\n1\t10\t8\t0.2\n",
            encoding="utf-8")
        self.args = Namespace(command="run", sample="sample", cell_key="CB", min_mapq=23, min_genes=1,
                              max_mito=.2, umi_method="exact", isoform_mode="assembled", assemble=True)
        self.stats = {
            "primary_reads": 12, "mapped_reads": 11, "gene_reads": 10, "gene_saturation": .2,
            "gene_umis": 8, "transcript_umis": 3, "observed_barcodes": 1, "passing_barcodes": 1,
            "corrected_reads": 0, "conflicting_molecules": 1,
            "assembly": {"models": 5, "stringtie_version": "2.1.1"},
            "realignment": {
                "minimap2_version": "2.31", "models": 5, "linked_models": 4, "linked_genes": 2,
                "linked_transcripts": 3, "queries": 10, "mapped_queries": 9, "assigned_reads": 6,
                "transcript_umis": 3, "conflicts": 1, "min_genome_mapq": 23,
                "min_query_coverage": .4, "min_model_coverage": .65,
            },
            "model_status": {"exact": 2, "single_exon": 1, "chain_match": 1, "ambiguous_gene": 1},
        }

    def html(self):
        report(self.root, self.stats, self.args)
        return (self.root / "report.html").read_text(encoding="utf-8")

    def test_assembled_report(self):
        html = self.html()
        for text in ("回贴转录本 UMI", "组装回贴 (assembled)", "多基因歧义 (ambiguous_gene)",
                     "唯一关联转录本的模型数</th><td>4", "关联参考转录本数</th><td>3",
                     "最低读段覆盖率</th><td>40.00%", "最低模型覆盖率</th><td>65.00%",
                     "最低基因组 MAPQ</th><td>23", "确定转录本的读段（去重前）</th><td>6",
                     "参考转录本 ID", "并列最优", "组装回贴定量", "样本组装", "≤50 bp", "≥90%"):
            self.assertIn(text, html)
        for name in self.files:
            self.assertIn(f'href="transcriptome/{name}"', html)
        self.assertNotIn("严格转录本", html)

    def test_no_links_and_unknown_status(self):
        self.stats["realignment"].update(linked_models=0, linked_genes=0, linked_transcripts=0,
                                         assigned_reads=0, transcript_umis=0, conflicts=0)
        self.stats.update(model_status={"<unknown>": 5}, transcript_umis=0, conflicting_molecules=0)
        (self.tx / "realignments.tsv.gz").unlink()
        page = self.html()
        self.assertIn("没有模型能唯一关联", page)
        self.assertIn("&lt;unknown&gt;", page)
        self.assertIn("回贴转录本 UMI<b>0", page)
        self.assertNotIn("realignments.tsv.gz", page)

    def test_assemble_only_does_not_change_mode(self):
        self.args.isoform_mode = "strict"
        del self.stats["realignment"], self.stats["model_status"]
        html = self.html()
        self.assertIn("严格转录本 UMI", html)
        self.assertIn("样本组装", html)
        self.assertNotIn("组装回贴", html)

    @unittest.skipUnless(find_spec("openpyxl"), "install isoflora[excel] to read workbooks")
    def test_workbook_and_relative_links(self):
        from openpyxl import load_workbook
        self.stats["realignment"]["minimap2_version"] = "=unsafe"
        workbook(self.root, self.stats, self.args)
        book = load_workbook(self.qc / "metrics_summary.xlsx")
        self.addCleanup(book.close)
        summary = {k: v for k, v, _ in list(book["样本概览"].values)[2:]}
        self.assertEqual(summary["回贴转录本分子"], 3)
        self.assertNotIn("严格转录本分子", summary)
        sheet = book["组装回贴"]
        values = {label.value: value for _, label, value in sheet.iter_rows(min_row=3)}
        self.assertEqual(values["minimap2 版本"].data_type, "s")
        self.assertEqual(values["排除的冲突分子"].value, 1)
        self.assertEqual(values["最低模型覆盖率"].number_format, "0.00%")
        self.assertEqual(values["最低模型覆盖率"].value, .65)
        self.assertEqual(values["送入回贴的读段"].value, 10)
        self.assertEqual(values["回贴有比对的读段"].value, 9)
        self.assertEqual(values["确定转录本的读段（去重前）"].value, 6)
        links = {cell.hyperlink.target for cell in sheet["C"] if cell.hyperlink}
        self.assertEqual(links, {"../transcriptome/" + name for name in self.files})
        self.assertTrue(all((self.qc / path).is_file() for path in links))
