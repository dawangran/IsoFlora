"""Regression tests for raw chains and optional evidence from recurrent endpoints."""
from contextlib import redirect_stderr, redirect_stdout
import io
import shutil
from types import SimpleNamespace
import unittest

import pysam
import test_splice as fixture
from isoflora import observed, recall
from isoflora.cli import main
from isoflora.consensus import Evidence
from isoflora.mex import read_mex
from isoflora.sensitivity import Option


class EvidenceTests(unittest.TestCase):
    def test_all_competitors_must_tie_at_the_right_offset(self):
        short = [(600, 800), (1600, 1800), (2100, 2300)]
        ann = SimpleNamespace(transcript_genes={"s":"g", "l":"g", "z":"k"}, gene_strands={"g":"+"},
                              transcript_exons={"s":short, "l":[(100, 300), *short]})
        p = Option("s", "nested_peak", 2, 2, 0, 600, False)
        ev = Evidence("spliced", {"s":0, "l":1}, ["l","s"], 2)
        def rank(*hits, verified=True):
            return observed.rank(ann, p, ev, hits, 600, verified)
        s = recall.Hit("s", 900, True, "+", 600, 0, 600, 599, 600, 0)
        long = s._replace(tx="l", start=200, stop=800, primary=False)
        self.assertEqual(rank(s, long), "tie_verified")
        self.assertEqual(rank(long, s), "tie_verified")
        self.assertEqual(rank(long, s._replace(score=899)), "orientation_or_rank")
        self.assertEqual(rank(long._replace(primary=True), s._replace(primary=False)), "tie_verified")
        self.assertEqual(rank(s, long, verified=False), "genome_check_failed")
        self.assertEqual(rank(s), "incomplete_tie")
        self.assertEqual(rank(s, long, long), "inconsistent_tie")
        self.assertEqual(rank(s, long._replace(score=899)), "inconsistent_tie")
        self.assertEqual(rank(s, long._replace(start=0)), "other_interval")
        self.assertEqual(rank(s, long, long._replace(tx="z", score=881)), "close_rival")
        self.assertEqual(rank(s, long._replace(strand="-")), "inconsistent_tie")

    def test_only_an_observed_adjacent_upstream_junction_vetoes(self):
        import sqlite3
        ann = SimpleNamespace(gene_strands={"g":"+"},
                              transcript_exons={"l":[(0,100), (600,800), (900,1100), (1300,1600)]})
        with sqlite3.connect(":memory:") as db:
            c = observed.Collector(db, ann, True)
            e = Evidence("spliced", {"s":0,"l":1}, ["l","s"], 2)
            c.seen.add(("g", 800, 900))
            self.assertFalse(c._blocked("g", [e], "s", set()))
            self.assertTrue(c._blocked("g", [e], "s", {"l"}))
            c.seen.add(("g", 100, 600))
            self.assertTrue(c._blocked("g", [e], "s", set()))

    def test_distinct_groups_and_all_pairs_without_transitive_expansion(self):
        data = {((1, 10),): ({"a","b"}, {"a"}), ((9, 22),): ({"b","c"}, {"c"}),
                ((10, 10),): ({"d"}, {"d"}), ((1, 10), (1, 23)): ({"e"}, {"e"})}
        self.assertEqual(observed._support(data, "a", ((1, 10),)), (2, 1))
        self.assertEqual(observed._support(data, "a", ((1, 10), (0, 10))), (1, 0))


@unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
class PipelineTests(unittest.TestCase):
    setUp = fixture.LocalSequenceTests.setUp
    setup_ref = fixture.LocalSequenceTests.setup_ref
    read = fixture.LocalSequenceTests.read

    def sample(self, minus=False, nested=True, tails="ACG", veto=False, bad_copy=False, alias=False):
        self.reference[80:100] = self.reference[2300:2320] = "GC"*10
        self.setup_ref(minus=minus, micro=False)
        exons = self.spans[:2]+self.spans[3:]
        short = exons[:-1] if minus else exons[1:]
        alt = exons[:-1]+[(2500, 2700)] if minus else [(10, 210)]+exons[1:]
        lines = []
        for name, model in [("s",short), ("long",exons), ("alt",short if alias else alt)]:
            for a,b in model:
                strand = "-" if minus else "+"
                lines.append(f'chr\ttest\texon\t{a+1}\t{b}\t.\t{strand}\t.\tgene_id "g"; transcript_id "{name}";\n')
        self.gtf.write_text("".join(lines))
        reads = []
        for i, cb in enumerate("ACG"+("A" if bad_copy else "")):
            r = self.read("200M300N200M800N200M" if minus else "200M800N200M300N200M", short, 0)
            r.reference_start = short[0][0]
            r.is_reverse = not minus
            if cb in tails:
                r.cigarstring = "16S"+r.cigarstring if minus else r.cigarstring+"16S"
                r.query_sequence = "T"*16+r.query_sequence if minus else r.query_sequence+"A"*16
            if i == 3:
                r.mapping_quality = 29
            r.query_name = str(i)
            r.set_tag("CB", cb*20)
            reads.append(r)
        if veto:
            spans = exons[-2:] if minus else exons[:2]
            r = self.read("200M300N200M", spans, 0)
            r.reference_start = spans[0][0]
            r.is_reverse = not minus
            r.set_tag("CB", "T"*20)
            reads.append(r)
        bam = self.root/"input.bam"
        with pysam.AlignmentFile(bam,"wb",header=self.header) as f:
            for r in sorted(reads, key=lambda x:x.reference_start):
                f.write(r)
        out = self.root/("run"+str(len(list(self.root.glob("run*")))))
        args = ["run","--sample","test","--bam",str(bam),"--gtf",str(self.gtf),"--ref",str(self.fa),
                "--out-dir",str(out),"--isoform-mode","comprehensive","--min-genes","1","--cell-calling","off"]
        if nested:
            args.append("--infer-nested")
        with redirect_stderr(io.StringIO()) as err, redirect_stdout(io.StringIO()):
            self.assertEqual(main(args), 0, err.getvalue())
        rows = fixture.records(out,"ambiguous_chains")
        for layer in ("raw","filtered"):
            folder = out/"matrix"/layer
            self.assertEqual(read_mex(folder/"ambiguous_chain","Intron Chain")[0].sum(), len(rows))
            for tier in ("transcript","transcript_concordant"):
                mat, ids, _ = read_mex(folder/tier,"Transcript")
                self.assertEqual(mat.sum(), int(veto))
                if veto:
                    self.assertEqual(ids[0][0], "long")
            adds = [r for r in fixture.records(out,"sensitivity_additions") if r["kind"]=="nested_peak"]
            self.assertEqual(read_mex(folder/"transcript_sensitive","Transcript")[0].sum(), len(adds)+int(veto))
            self.assertTrue(all(r["transcript_id"]=="s" and r["tier"]=="sensitive" for r in adds))
        return [r["decision"] for r in rows]

    def test_both_strands_sensitive_only(self):
        for minus in (False, True):
            self.assertEqual(self.sample(minus), ["nested_supported"]*3)

    def test_upstream_partial_read_veto(self):
        self.assertEqual(self.sample(veto=True), ["longer_observed"]*3)

    def test_chain_only_if_disabled_or_multiple_complete_ids(self):
        self.assertEqual(self.sample(nested=False), ["chain_only"]*3)
        self.assertEqual(self.sample(alias=True), ["chain_only"]*3)

    def test_copy_veto_and_no_tail_self_support(self):
        self.assertEqual(self.sample(bad_copy=True), ["insufficient_groups"]*2)
        self.assertEqual(self.sample(tails="A"), ["insufficient_groups","nested_supported","nested_supported"])
