"""The sensitivity layers are additional estimates, never new consensus votes."""
import io
import json
import shutil
import unittest
from unittest.mock import patch
from contextlib import redirect_stderr, redirect_stdout

import pysam

import test_projection
import test_chains
import test_splice
from isoflora import recall, sensitivity
from isoflora.cli import main
from isoflora.consensus import ReferencePaths
from isoflora.features import Annotation
from isoflora.mex import read_mex


class SensitivityTests(unittest.TestCase):
    setUp = test_projection.ProjectionTests.setUp
    setup_ref = test_splice.LocalSequenceTests.setup_ref
    read = test_splice.LocalSequenceTests.read
    shifted = test_projection.ProjectionTests.shifted
    outer = test_projection.ProjectionTests.outer
    annotation = test_projection.ProjectionTests.annotation

    def inspect(self, r, reason="incompatible_path"):
        with pysam.FastaFile(str(self.fa)) as genome:
            paths = ReferencePaths(self.annotation(), genome)
            return sensitivity.inspect(r, "g", reason, paths)

    def test_novel_site_separate_from_supported(self):
        for minus in (False, True):
            self.setup_ref(minus=minus, micro=False)
            p = self.inspect(self.shifted(d=3))[1]
            self.assertEqual((p.kind, p.junction, p.clean), ("near", 1, 2))
            self.assertEqual(sensitivity.select([(p, 10)], 0), "concordant")
            q = self.inspect(self.shifted(raw=True, d=3))[1]
            self.assertGreater(q.model_edits, q.observed_edits)
            self.assertEqual(sensitivity.select([(q, 10)], 3), "sensitive")
            self.assertIsNone(self.inspect(self.shifted(d=7))[1])

    def test_rival_and_multiple_changes_veto(self):
        r = self.shifted(d=3)
        data = self.gtf.read_text()
        self.gtf.write_text(data+data.replace('"tx"', '"rival"').replace('"g"', '"h"').replace('\t+\t','\t-\t'))
        self.assertIsNone(self.inspect(r)[1])
        self.setup_ref(micro=False)
        r.cigarstring = "201M300N202M800N197M300N200M"
        self.assertEqual(self.inspect(r)[0], "multiple_changes")

    def test_missing_copy_disagreement_and_witnesses(self):
        p = self.inspect(self.outer(14))[1]
        self.assertEqual(p.kind, "boundary")
        self.assertEqual(sensitivity.select([(p, None), (None, None)], 10), "missing_copy")
        self.assertEqual(sensitivity.select([(p, 12), (p._replace(tx="other"), 8)], 10), "copy_conflict")
        partial = p._replace(partial=True)
        self.assertEqual(sensitivity.select([(partial, 8)], 1), "insufficient_groups")
        self.assertEqual(sensitivity.select([(partial, 8)], 2), "concordant")
        self.assertEqual(sensitivity.select([(partial, 7)], 2), "sensitive")

    def test_nonunique_local_segment(self):
        r = self.read("180M", [(100,280)], 0)
        self.assertEqual(self.inspect(r, "uninformative_exon")[1].kind, "exon")
        self.gtf.write_text(self.gtf.read_text().splitlines()[0]+"\n")
        self.assertEqual(self.inspect(r, "uninformative_exon")[1].kind, "mono")
        self.gtf.write_text(self.gtf.read_text()+self.gtf.read_text().replace('"tx"', '"alt"'))
        self.assertIsNone(self.inspect(r, "uninformative_exon")[1])

    def test_veto_bad_quality_and_sa(self):
        for key, value in [("SA","chr,10,+,10M,60,0;"), ("NM", 120), ("NM",None)]:
            r = self.outer()
            r.set_tag(key, value)
            self.assertIsNone(self.inspect(r)[1])

    def test_genome_and_transcript_competitors(self):
        p = self.inspect(self.shifted(d=3))[1]
        top = recall.Hit("tx", 1200, True, "+", 800, 0, 800, 800, 800, 60)
        genes = {"tx":"g", "alt":"g", "outside":"h"}
        self.assertEqual(sensitivity.rank(p, [top], 800, genes, False), "genome_failed")
        for name, margin, outcome in [("alt",0,"close_rival"), ("alt",1,"passed"),
                                       ("outside",19,"other_gene_close"), ("outside",20,"passed")]:
            runner = top._replace(tx=name, score=1200-margin, primary=False)
            self.assertEqual(sensitivity.rank(p, [top,runner], 800, genes, True), outcome)

    def test_secondary_requires_same_gene_margin_and_forward_primary(self):
        p = self.inspect(self.shifted(d=3))[1]
        top = recall.Hit("tx", 1200, False, "+", 800, 0, 800, 800, 800, 60)
        genes = {"tx":"g", "alt":"g", "outside":"h"}
        runner = top._replace(tx="alt", primary=True, score=1192)
        def call(other, best=top):
            return sensitivity.rank(p,[best,other],800,genes,True)
        self.assertEqual(call(runner), "secondary_lead")
        for r in (runner._replace(score=1193),runner._replace(tx="outside",score=1100),
                  runner._replace(strand="-"),runner._replace(primary=False)):
            self.assertNotIn(call(r), ("passed","secondary_lead"))
        for hit in (top._replace(strand="-"), top._replace(matches=500), top._replace(qspan=600)):
            self.assertEqual(call(runner, hit), "orientation_or_rank")
        self.assertEqual(sensitivity.rank(self.inspect(self.outer())[1],[top,runner],800,genes,True),
                         "orientation_or_rank")

    def test_boundary_needs_separation(self):
        p = self.inspect(self.outer())[1]
        top = recall.Hit("tx", 1200, True, "+", 800, 0, 800, 800, 800, 60)
        runner = top._replace(tx="alt", score=1193, primary=False)
        self.assertEqual(sensitivity.rank(p,[top,runner],800,{"tx":"g","alt":"g"},True), "close_rival")

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_secondary_estimates_leave_consensus_empty(self):
        # An alternative at a different junction narrows the score lead below 20.
        model = self.gtf.read_text()
        rival = model.replace('"tx"', '"alt"').replace('\t101\t300\t', '\t101\t298\t')
        self.gtf.write_text(model+rival)
        bam = self.root/"test.bam"
        with pysam.AlignmentFile(bam, "wb", header=self.header) as f:
            f.write(self.shifted(raw=True,d=3))
        out = self.root/"out"
        args = ["run","--sample","test","--bam",str(bam),"--gtf",str(self.gtf),"--ref",str(self.fa),
                "--min-genes","1","--isoform-mode","sensitive","--out-dir",str(out)]
        with redirect_stderr(io.StringIO()) as err, redirect_stdout(io.StringIO()):
            self.assertEqual(main(args), 0, err.getvalue())
        s = json.loads((out/"qc/summary.json").read_text())
        self.assertEqual(s["transcript_umis"], 0)
        self.assertEqual(s["sensitivity"]["raw"]["raw_better"], 1)
        self.assertEqual(s["sensitivity"]["filtered"]["concordant"], 0)
        self.assertEqual(s["sensitivity"]["filtered"]["sensitive"], 1)
        self.assertEqual(test_splice.records(out,"molecules")[0]["status"], "unsupported")
        self.assertEqual(test_splice.records(out,"sensitivity_additions")[0]["tier"], "sensitive")
        matrix, features, cells = read_mex(out/"matrix/filtered/transcript_sensitive","Transcript")
        self.assertEqual((matrix.sum(),features[0][0],cells), (1,"tx",["A"*20]))

    def test_preset_requires_reference(self):
        # Isolate the reference check even on hosts without the optional mapper.
        with patch("isoflora.cli.shutil.which", return_value="minimap2"), redirect_stderr(io.StringIO()) as err:
            status = main(["run","--sample","t","--bam","input.bam","--gtf",str(self.gtf),
                           "--out-dir",str(self.root/"test"),"--isoform-mode","sensitive"])
        self.assertEqual(status, 1)
        self.assertIn("--ref", err.getvalue())


class Pairs(unittest.TestCase):
    setUp = test_chains.ChainTests.setUp
    pair = test_chains.ChainTests.pair
    read = test_chains.ChainTests.read

    def test_both_segments_and_reciprocal_sa(self):
        ann = Annotation(self.gtf, {"chr1":1200})
        a,b = self.pair()
        call = lambda: sensitivity.paired(a, b, "g", ann, self.fa)[1]
        self.assertEqual(call().kind, "paired")
        b.set_tag("SA", None)
        self.assertIsNone(call())
        self.assertIsNone(sensitivity.paired(a, None, "g", ann, self.fa)[1])
