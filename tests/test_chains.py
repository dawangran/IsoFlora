"""Regression cases for post-consensus chain verification."""
from contextlib import redirect_stderr, redirect_stdout
import io
import json
import unittest

import pysam

from isoflora.cli import main
from isoflora.count import quantify
from isoflora import chains
from isoflora.features import Annotation
import test_fragment_splice as fixture


class ChainTests(unittest.TestCase):
    setUp = fixture.FragmentSpliceTests.setUp
    read = fixture.FragmentSpliceTests.read
    run_case = fixture.FragmentSpliceTests.run_case

    def flags(self):
        return ["--ref", str(self.ref), "--consensus-rescue", "--chain-rescue"]

    def weak(self, **kw):
        return self.read(fixture.WEAK, **kw)

    def check(self, read, mate=None):
        ann = Annotation(self.gtf, {"chr1":1200})
        return chains.inspect(read, "g", ann, self.fa, mate)

    def pair(self):
        a = self.read(fixture.FULL + "200S")
        b = self.read("100M100N100M400S")
        a.query_name = b.query_name = "r"
        rc = lambda s: s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        a.query_sequence = a.query_sequence[:400]+rc(b.query_sequence[:200])
        b.query_sequence = rc(a.query_sequence)
        b.is_supplementary = b.is_reverse = True
        a.set_tag("SA", "chr1,101,-,200M100D400S,60,0;")
        b.set_tag("SA", "chr1,101,+,400M300D200S,60,0;")
        return a, b

    def paired_run(self, reads, name, enabled=True):
        output = self.root/name
        bam = self.root/(name+".bam")
        with pysam.AlignmentFile(bam, "wb", header=self.header) as f:
            for r in reads:
                f.write(r)
        flags = self.flags()
        if not enabled:
            flags.pop()
        with redirect_stderr(io.StringIO()) as err, redirect_stdout(io.StringIO()):
            status = main(["run", "--isoform-mode", "consensus", "--sample", "demo", "--cell-calling", "off",
                           "--gtf", str(self.gtf), "--bam", str(bam), "--out-dir", str(output), *flags])
        self.assertEqual(status, 0, err.getvalue())
        return output

    def test_weak_is_excluded_from_path_support_and_copy_is_counted_once(self):
        result = self.run_case([self.weak(), self.weak()], flags=self.flags())
        row, = fixture.rows(result, "molecules")
        self.assertEqual((row["evidence_reads"], row["transcript_id"]), ("2", "t"))
        self.assertEqual(json.loads(row["junction_runs"]), [[0, 1], [2, 3]])
        s = json.loads((result/"qc/summary.json").read_text())
        self.assertEqual(s["rescues"]["raw"]["chain_anchor"], 1)
        self.assertEqual(s["rescues"]["raw"]["chain_pair"], 0)
        self.assertIn("chain_checks.tsv.gz", (result/"report.html").read_text())
        self.assertEqual([r["clean_junctions"] for r in fixture.rows(result, "chain_checks")], ["2","2"])

    def test_prior_vote_and_mixed_umi_are_preserved(self):
        flags = self.flags()
        out = self.run_case([self.weak(), self.read(), self.weak(cell="C"),
                             self.read("100M", cell="C")], flags=flags)
        self.assertEqual({r["cell"][0]:r["transcript_id"] for r in fixture.rows(out, "molecules")},
                         {"A":"t", "C":""})
        self.assertFalse(fixture.rows(out, "rescues"))

    def test_prior_fragment_wins(self):
        out = self.run_case([self.weak(), self.read(cell="C"), self.read(cell="G")],
                            flags=[*self.flags(),"--fragment-rescue"])
        row, = fixture.rows(out, "rescues")
        self.assertEqual((row["kind"], row["accepted"]), ("fragment_anchor", "1"))

    def test_excluding_weak_site_must_leave_no_rival(self):
        # The rival includes an inserted exon between the two known runs.
        rival = fixture.EXONS[:2]+[(425, 475)]+fixture.EXONS[2:]
        self.gtf.write_text(fixture.model()+fixture.model("r", rival, "-", "other"))
        self.assertEqual(self.check(self.weak())[0], "rival_without_weak_site")

    def test_real_sequence_flanks_on_both_strands(self):
        self.gtf.write_text(fixture.model(strand="-"))
        r = self.weak()
        r.is_reverse = True
        self.assertEqual(self.check(r)[0], "proposed")
        for i in (94,99,100,105):
            r = self.weak()
            r.query_sequence = r.query_sequence[:i]+"N"+r.query_sequence[i+1:]
            self.assertEqual(self.check(r)[0], "insufficient_exact_flanks")

    def test_bad_quality_and_short_anchors(self):
        for tag, value in (("NM",7), ("NM",40), ("NM",None)):
            r = self.weak()
            r.set_tag(tag, value)
            self.assertIsNone(self.check(r)[1])
        for mq in (29,255):
            r = self.weak()
            r.mapping_quality = mq
            self.assertIsNone(self.check(r)[1])
        for cigar in (fixture.WEAK+"100S", fixture.WEAK+"1H", fixture.WEAK.replace("86M8D","77M17D"),
                      fixture.WEAK.replace("100N100M100N","100N86M8D6M100N")):
            self.assertIsNone(self.check(self.read(cigar))[1])
        self.assertIsNone(self.check(self.weak(start=101))[1])

    def test_pair_orders_single_count_and_disabled(self):
        a,b = self.pair()
        for i, records in enumerate(((a,b),(b,a))):
            out = self.paired_run(records, str(i))
            r, = fixture.rows(out, "molecules")
            self.assertEqual((r["reads"],r["transcript_id"],r["junction_runs"]),("1","t","[[0,3]]"))
            self.assertEqual(fixture.rows(out, "assignments")[0]["transcript_status"], "rescued_chain_pair")
            with pysam.AlignmentFile(out/"tagged.bam") as stream:
                only, = stream
                self.assertTrue(only.has_tag("SA"))
                self.assertEqual(only.get_tag("TX"), "t")
        control = self.paired_run([a,b], "control", False)
        self.assertFalse((control/"chain_checks.tsv.gz").exists())
        self.assertEqual(fixture.rows(control, "molecules")[0]["status"], "unsupported")

    def test_missing_duplicate_or_unlinked_segments(self):
        a,b = self.pair()
        for i, records in enumerate(((a,), (a,b,b))):
            out = self.paired_run(records, "bad"+str(i))
            self.assertEqual(fixture.rows(out,"molecules")[0]["status"], "unsupported")
        for tag in ("chr1,102,-,200M100D400S,60,0;", "chr1,101,-,200M101D400S,60,0;",
                    "chr1,101,-,200M100D400S,60,1;", "chr2,101,-,200M100D400S,60,0;",
                    "chr1,101,-,200M100D400S,60,0;"*2, "bad;", 1):
            a.set_tag("SA",tag)
            self.assertIsNone(self.check(a,b)[1])

    def test_mate_must_be_reciprocal_and_same_read(self):
        for change in ("missing","wrong_strand","wrong_umi","wrong_seq","low_mapq","other_read","low_quality"):
            a,b = self.pair()
            if change == "missing":
                b.set_tag("SA",None)
            if change == "wrong_strand":
                b.is_reverse = False
            if change == "wrong_umi":
                b.set_tag("UR","C"*10)
            if change == "wrong_seq":
                b.query_sequence = "A"*600
            if change == "low_mapq":
                b.mapping_quality = 19
                a.set_tag("SA","chr1,101,-,200M100D400S,19,0;")
            if change == "other_read":
                b.query_name = "r2"
            if change == "low_quality":
                b.is_qcfail = True
            self.assertIsNone(self.check(a,b)[1],change)

    def test_nonoverlap_and_path_are_checked(self):
        a,b = self.pair()
        b.cigarstring = "50S100M100N100M350S"
        a.set_tag("SA","chr1,101,-,50S200M100D350S,60,0;")
        self.assertEqual(self.check(a,b)[0], "segment_coverage")
        a,b = self.pair()
        b.cigarstring = "100M96N100M400S"
        a.set_tag("SA","chr1,101,-,200M96D400S,60,0;")
        self.assertIsNone(self.check(a,b)[1])

    def test_cli_and_api_require_reference(self):
        self.run_case([self.weak()],flags=["--chain-rescue"],success=False)
        with self.assertRaisesRegex(ValueError, "Chain rescue"):
            quantify(None,None,None,consensus=True,chain_rescue=True)
