"""Check ranking, coverage and rejection of ambiguous model hits."""
from contextlib import redirect_stderr
from dataclasses import replace
import io
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from isoflora.cli import main
from isoflora.features import Assignment
from isoflora.models import Model
from isoflora.realign import Hit, _parse, _skip, decide

MODEL = Model("a", "chr", "+", 100, 600, 500, "g", "t1", "exact")
TOP = Hit(MODEL, 600, 200, 500, 200, "+", 60, True)
SECOND = replace(TOP, model=replace(MODEL, model_id="b", transcript="t2"), primary=False, mapq=0)
READ = SimpleNamespace(reference_name="chr", reference_start=100, reference_end=300, is_reverse=False)
ORIG = Assignment("g", None, "assigned", "unspliced")


class DecisionTests(unittest.TestCase):
    def pick(self, *hits, read=READ, original=ORIG):
        return decide(read, original, hits, .4, .4)

    def test_coverage_is_inclusive(self):
        self.assertEqual(self.pick(TOP), ("t1", "assembled_isoform"))
        self.assertEqual(self.pick(replace(TOP, tspan=199))[1], "low_model_coverage")
        self.assertEqual(self.pick(replace(TOP, qspan=199))[1], "low_query_coverage")
        self.assertEqual(self.pick(replace(TOP, mapq=0))[1], "zero_model_mapq")

    def test_tied_targets_and_incomplete_candidates(self):
        for other in (SECOND, replace(SECOND, model=replace(SECOND.model, transcript=None)),
                      replace(SECOND, tspan=100)):
            self.assertEqual(self.pick(TOP, other), (None, "ambiguous_model"))
        self.assertEqual(self.pick(TOP, replace(SECOND, model=MODEL))[0], "t1")
        self.assertEqual(self.pick(TOP, replace(SECOND, score=599))[0], "t1")
        self.assertEqual(self.pick(TOP, replace(SECOND, qspan=199))[0], "t1")
        self.assertEqual(self.pick(TOP, TOP)[1], "split_alignment")
        self.assertEqual(self.pick(TOP, *([SECOND]*20))[1], "candidate_limit")
        self.assertEqual(self.pick()[1], "no_model_hit")
        first = replace(TOP, model=replace(MODEL, transcript=None))
        self.assertEqual(self.pick(first, replace(SECOND, score=599))[1], "unlinked_model")

    def test_conflicting_genomic_evidence(self):
        for original, reason in ((replace(ORIG, gene=None), "no_genome_gene"),
                                 (replace(ORIG, gene="other"), "discordant_gene"),
                                 (replace(ORIG, transcript="other"), "discordant_strict_transcript")):
            self.assertEqual(self.pick(TOP, original=original), (None, reason))
        for change in ({"chrom": "other"}, {"start": 300}):
            self.assertEqual(self.pick(replace(TOP, model=replace(MODEL, **change)))[1], "discordant_locus")

    def test_forward_sequence_orientation(self):
        for reverse in (True, False):
            read = SimpleNamespace(**{**vars(READ), "is_reverse":reverse})
            for strand in "+-":
                for mapped in "+-":
                    hit = replace(TOP, strand=mapped, model=replace(MODEL, strand=strand))
                    tx, status = self.pick(hit, read=read)
                    expect = mapped != strand if reverse else mapped == strand
                    self.assertEqual(tx, "t1" if expect else None)
                    if not expect:
                        self.assertEqual(status, "discordant_orientation")

    def test_paf_score_order_and_validation(self):
        record = "q1 500 1 401 + a 500 2 402 398 400 50 tp:A:P AS:i:750".split()
        other = "q1 500 1 400 + b 500 2 402 398 400 0 tp:A:S AS:i:750".split()
        miss = "q1 500 0 0 * * 0 0 0 0 0 0".split()
        models = {"a":MODEL, "b":SECOND.model}
        parsed = _parse([other, record], models, 500)
        self.assertEqual([h.model.model_id for h in parsed], ["a", "b"])
        self.assertEqual(_parse([miss], models, 500), [])
        for bad in ([miss, record], [record, miss], [record[:-1]], [record[:-4]],
                    [record[:5]+["X"]+record[6:]], [record[:6]+["510"]+record[7:]]):
            with self.assertRaises(ValueError):
                _parse(bad, models, 500)

    def test_skips_missing_and_truncated_reads(self):
        r = SimpleNamespace(is_unmapped=False, mapping_quality=20, query_length=0)
        self.assertEqual(_skip(r,20,{}), "no_models")
        self.assertEqual(_skip(r,20,{"a":MODEL}), "missing_sequence")
        r.query_length, r.cigartuples = 200, [(5,20),(0,200)]
        self.assertEqual(_skip(r,20,{"a":MODEL}), "hard_clipped")
        self.assertEqual(_skip(r,21,{"a":MODEL}), "low_mapq")

    def test_cli_checks_before_output(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "new"
            base = ["run", "--sample","s","--gtf","g","--bam","b","--out-dir",str(path)]
            for args, message in ((["--isoform-mode","assembled"], "requires --ref"),
                                  (["--min-model-coverage","0.5"], "require --isoform-mode"),
                                  (["--isoform-mode","assembled","--ref","x","--min-query-coverage","nan"],
                                   "coverage fractions")):
                stream = io.StringIO()
                with patch("isoflora.cli.shutil.which", return_value="tool"), redirect_stderr(stream):
                    self.assertEqual(main(base + args), 1)
                self.assertIn(message, stream.getvalue())
                self.assertFalse(path.exists())

    def test_genomic_splice_chain(self):
        import pysam
        from isoflora.realign import check_chain
        read = pysam.AlignedSegment()
        read.reference_start = 100
        exons = [(100,200), (300,400), (500,600), (900,1000)]
        for cigar, expect in (("100M", "missing_splice_support"),
                              ("100M100N100M", None),
                              ("100M100N100M100N100M", None),
                              ("100M100N7M", "short_exon_anchor"),
                              ("100M300N100M", "discordant_splice_chain"),
                              ("100M100N100M500N100M", "discordant_splice_chain")):
            read.cigarstring = cigar
            self.assertEqual(check_chain(read, exons), expect)
        self.assertEqual(check_chain(read, exons[:1]), "discordant_splice_chain")
        read.cigarstring = "100M"
        self.assertIsNone(check_chain(read, exons[:1]))
        read.reference_start = 300
        read.cigarstring = "100M100N100M300N100M"
        self.assertIsNone(check_chain(read, exons))
