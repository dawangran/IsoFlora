"""Coordinate-based sample/reference associations and their audit table."""
import csv
import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from isoflora.features import Annotation
from isoflora.models import Model, link_models


def rows(gene, tx, *exons, strand="+", chrom="chr1", hints=""):
    attrs = f'gene_id "{gene}"; transcript_id "{tx}"; {hints}'
    return "".join(f"{chrom}\ttest\texon\t{lo+1}\t{hi}\t.\t{strand}\t.\t{attrs}\n" for lo, hi in exons)


class LinkTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.gtf = self.folder / "models.gtf.gz"
        self.guide = self.folder / "genes.gtf"
        self.table = self.folder / "links.tsv"
        self.reference = rows("G", "T", (100, 200), (300, 400))

    def link(self, records, reference=None):
        with gzip.open(self.gtf, "wt") as f:
            f.write("# models\n" + records)
        self.guide.write_text(self.reference if reference is None else reference)
        self.annotation = Annotation(self.guide, {"chr1": 10000, "chr2": 10000})
        result = link_models(self.gtf, self.annotation, self.table)
        with self.table.open() as f:
            audit = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual([r["model_id"] for r in audit], sorted(result))
        self.audit = {r["model_id"]: r for r in audit}
        return result

    def test_exact_negative_chain_unsorted_and_aliases(self):
        ref = self.reference + rows("H", "U", (100, 200), (300, 400), strand="-")
        hints = 'reference_id "U"; ref_gene_id "H";'
        models = self.link(rows("m", "b", (300, 400), (100, 200), strand="-", hints=hints)
                           + rows("m", "a", (100, 200), (300, 400), strand="-"), ref)
        self.assertEqual(self.annotation.gene_strands["H"], "-")
        self.assertEqual(models["b"], Model("b", "chr1", "-", 100, 400, 200, "H", "U", "exact"))
        self.assertEqual(models["a"].transcript, "U")
        self.assertEqual(self.audit["b"]["reference_id"], "U")
        self.assertEqual(self.audit["b"]["hint_status"], "consistent")
        self.assertEqual(self.audit["a"]["hint_status"], "absent")

    def test_end_cutoffs_and_intron_identity(self):
        records = (rows("m", "close", (50, 200), (300, 450))
                   + rows("m", "far", (49, 200), (300, 400))
                   + rows("m", "shift", (100, 201), (301, 400))
                   + rows("m", "partial", (100, 200))
                   + rows("m", "other", (100, 200), (300, 400), chrom="chr2"))
        calls = self.link(records)
        self.assertEqual(calls["close"].transcript, "T")
        self.assertEqual(calls["close"].status, "chain_match")
        self.assertEqual(self.audit["close"]["end_distance"], "100")
        for key, status in [("far", "ends_outside"), ("shift", "gene_only"),
                            ("partial", "gene_only"), ("other", "unmatched")]:
            self.assertEqual(calls[key].status, status)
            self.assertIsNone(calls[key].transcript)
            self.assertEqual(calls[key].gene, None if key == "other" else "G")

    def test_single_exon_requires_reciprocal_coverage_and_end_proximity(self):
        ref = rows("G", "T1", (100, 200)) + rows("H", "T2", (1100, 2100))
        calls = self.link(rows("m", "ok", (110, 200)) + rows("m", "short", (111, 200))
                          + rows("m", "long", (88, 200)) + rows("m", "off", (1100, 2049)), ref)
        self.assertEqual(self.annotation.transcript_exons["T1"], ((100, 200),))
        self.assertEqual(calls["ok"].status, "single_exon")
        self.assertEqual(calls["ok"].transcript, "T1")
        for key in ("short", "long", "off"):
            self.assertEqual(calls[key].status, "gene_only")
            self.assertIsNone(calls[key].transcript)

    def test_nearest_end_sum_and_hint_discordance(self):
        ref = (rows("G", "T", (99, 200), (300, 399))
               + rows("G", "U", (100, 200), (300, 403)))
        records = rows("m", "a", (100, 200), (300, 400), hints='reference_id "U";')
        records += rows("m", "b", (100, 200), (300, 400), hints='reference_id "U.2";')
        calls = self.link(records, ref)
        self.assertEqual(calls["a"].transcript, "T")
        self.assertEqual(self.audit["a"]["hint_status"], "conflict")
        self.assertEqual(self.audit["b"]["hint_status"], "unknown_id")

    def test_tied_models_no_hint_tiebreak(self):
        ref = (rows("G", "T2", (90, 200), (300, 400))
               + rows("G", "T1", (100, 200), (300, 410)))
        query = rows("m", "a", (100, 200), (300, 400), hints='reference_id "T1";')
        m = self.link(query, ref)["a"]
        self.assertEqual((m.status, m.gene, m.transcript), ("ambiguous_transcript", "G", None))
        self.assertEqual(self.audit["a"]["candidate_transcripts"], "T1,T2")
        self.assertEqual(self.audit["a"]["hint_status"], "ambiguous")
        m = self.link(query, ref.replace('gene_id "G"; transcript_id "T1"', 'gene_id "H"; transcript_id "T1"'))["a"]
        self.assertEqual((m.status, m.gene, m.transcript), ("ambiguous_gene", None, None))
        self.assertEqual(self.audit["a"]["candidate_genes"], "G,H")

    def test_unknown_and_opposing_strands(self):
        query = rows("m", "a", (100, 200), (300, 400), strand=".")
        m = self.link(query)["a"]
        self.assertEqual((m.status, m.gene, m.transcript), ("unknown_strand", "G", None))
        opposing = rows("H", "U", (100, 200), (300, 400), strand="-")
        self.assertEqual(self.link(query, self.reference + opposing)["a"].status, "ambiguous_gene")
        self.assertEqual(self.link(opposing)["U"].status, "unmatched")
        self.assertEqual(self.link(self.reference, query)["T"].status, "unknown_strand")

    def test_gene_union_does_not_double_count(self):
        ref = rows("G", "A", (8180, 8300)) + rows("G", "B", (8190, 8280))
        calls = self.link(rows("m", "a", (8180, 8420)) + rows("m", "b", (8180, 8421))
                          + rows("m", "c", (8281, 8300)), ref)
        self.assertEqual(calls["a"].status, "gene_only")
        self.assertEqual(calls["b"].status, "unmatched")
        self.assertEqual(calls["c"].status, "unmatched")

    def test_empty_and_invalid(self):
        self.assertEqual(self.link(""), {})
        self.assertEqual(len(self.table.read_text().splitlines()), 1)
        valid = rows("m", "a", (100, 200))
        for records in ("bad\n", valid.replace("exon", "transcript"), valid + valid,
                        valid + rows("m", "a", (300, 400), strand="-"),
                        valid + rows("n", "a", (300, 400))):
            with self.subTest(records=records), self.assertRaises(ValueError):
                self.link(records)
