"""Regression tests for end-led decisions and separation of exploratory flags."""
import csv
import io
import json
import unittest

import pysam

import test_end_audit as fixtures
from isoflora.consensus import Evidence
from isoflora.ends import End
from isoflora.resolution import EndResolver, _downstream, _rich, propose


class EndRun(unittest.TestCase):
    setUp = fixtures.EndTests.setUp
    exons = fixtures.EndTests.exons
    read = fixtures.EndTests.read
    tail = fixtures.EndTests.tail
    run_case = fixtures.EndTests.run_case

    def run_group(self, reads, *flags, name="resolved", short=750, long=900):
        self.gtf.write_text(self.exons("g","short",fixtures.EXONS[:2]+[(500,short)])+
                            self.exons("g","long",fixtures.EXONS[:2]+[(500,long)]))
        for r in reads:
            r.set_tag("NM",0)
        return self.run_case(reads,"--consensus-rescue","--ref",str(self.ref),
                             "--resolve-ends",*flags,name=name)

    def test_explicit_flags_and_dependency(self):
        for i, opt in enumerate(("--resolve-ends","--infer-nested","--infer-peaks")):
            out = self.run_case([self.read()],opt,name=str(i),success=False)
            self.assertFalse(out.exists())

    def test_direct_tail_and_retained_ledger(self):
        r = self.tail("A",750)
        out = self.run_group([r])
        old = self.run_case([r],"--consensus-rescue","--ref",str(self.ref),name="control")
        self.assertEqual(fixtures.ledger(old,"molecules")[0]["status"],"ambiguous")
        self.assertFalse((old/"end_resolution.tsv.gz").exists())
        self.assertEqual(fixtures.ledger(old,"paths"),fixtures.ledger(out,"paths"))
        row, = fixtures.ledger(out,"end_resolution")
        self.assertEqual((row["kind"],row["transcript_id"],row["other_groups"]),("tail","short","0"))
        self.assertEqual(json.loads(row["candidates"]),["long","short"])
        self.assertEqual(json.loads(row["sites_5p_3p"]),[[101,750]])
        self.assertEqual(fixtures.ledger(out,"assignments")[0]["transcript_status"],"resolved_end")
        self.assertEqual(fixtures.ledger(out,"molecules")[0]["junction_runs"],"[[0,2]]")
        self.assertIn("end_resolution.tsv.gz",(out/"report.html").read_text())
        with pysam.AlignmentFile(out/"tagged.bam") as bam:
            self.assertEqual(next(bam).get_tag("TX"),"short")

    def test_peak_is_opt_in_and_excludes_self_and_duplicate_copies(self):
        reads=[self.read("A"),self.tail("C",750),self.tail("C",750),self.tail("A",750,umi="G")]
        for i,flags in enumerate(([],["--infer-peaks"])):
            out=self.run_group(reads,*flags,name=str(i))
            stats=json.loads((out/"qc/summary.json").read_text())["end_resolution"]["raw"]
            self.assertEqual((stats["tail"],stats["total"],stats["examined"]),(2,2,3))
        reads.append(self.tail("T",745))
        plain=self.run_group(reads,name="plain")
        self.assertEqual(len(fixtures.ledger(plain)),3)
        out=self.run_group(reads,"--infer-peaks","--min-umis","2")
        stats=json.loads((out/"qc/summary.json").read_text())["end_resolution"]
        self.assertEqual((stats["raw"]["total"],stats["filtered"]["total"]),(4,2))
        row,=[r for r in fixtures.ledger(out,"end_resolution") if r["kind"]=="peak"]
        self.assertEqual(row["other_groups"],"2")

    def test_single_weak_copy_prevents_direct_vote(self):
        out=self.run_group([self.read("A"),self.tail("A",750)])
        self.assertFalse(fixtures.ledger(out))
        self.assertEqual(fixtures.ledger(out,"end_resolution")[0]["rejection"],"missing_tail")

    def test_discordant_copies_remain_ambiguous(self):
        out=self.run_group([self.tail("A",750),self.tail("A",730)])
        self.assertEqual(fixtures.ledger(out,"end_resolution")[0]["rejection"],"discordant_ends")
        self.assertFalse(fixtures.ledger(out))

    def test_protect_close_competitors(self):
        for distance,counts in ((50,0),(51,1)):
            out=self.run_group([self.tail("A",750)],long=750+distance,name=str(distance))
            self.assertEqual(len(fixtures.ledger(out)),counts)

    def test_negative_strand_oriented_coordinates(self):
        self.gtf.write_text(self.exons("g","short",fixtures.EXONS,"-")+
                            self.exons("g","long",[(10,200),*fixtures.EXONS[1:]],"-"))
        r=self.read("A","16S"+fixtures.FULL,"T"*16+self.query)
        r.set_tag("NM",0)
        out=self.run_case([r],"--consensus-rescue","--ref",str(self.ref),"--resolve-ends")
        row,=fixtures.ledger(out,"end_resolution")
        self.assertEqual((row["kind"],row["sites_5p_3p"]),("tail","[[750,101]]"))

    def test_weak_internal_priming_and_unknown_nm(self):
        self.ref.write_text(">chr1\n"+self.seq[:750]+"AAAACGAAAACGAACTGTCG"+self.seq[770:]+"\n")
        out=self.run_group([self.tail("A",750)])
        self.assertFalse(fixtures.ledger(out))
        r=self.tail("A",740)
        out=self.run_case([r],"--consensus-rescue","--ref",str(self.ref),"--resolve-ends",name="nm")
        self.assertFalse(fixtures.ledger(out))

    def test_primer_context_spans_exons(self):
        seq=self.seq
        self.assertEqual(_downstream(self.genome,"chr1",197,False,fixtures.EXONS),seq[197:200]+seq[300:317])
        self.assertEqual(_downstream(self.genome,"chr1",303,True,fixtures.EXONS),
                         (seq[183:200]+seq[300:303])[::-1])
        self.assertTrue(_rich("AAAACGAAAACGAACTGTCG","A"))
        self.assertTrue(_rich("TTTTTTG","T"))
        self.assertFalse(_rich("ACGT"*5,"T"))


class Models:
    gene_strands={"g":"+"}
    transcript_genes={"long":"g","short":"g"}
    transcript_exons={"short":[(800,920),(1000,1200),(1500,1800)],
                      "long":[(100,350),(700,920),(1000,1200),(1500,1800)]}


def vote(five=850,pos=1799):
    return Evidence("spliced",{"long":1,"short":0},["long","short"],2,
                    end=End(pos,16,16,0,"clear",50),five=five)


class NestedTests(unittest.TestCase):
    def test_shared_end_not_resolved_by_tail_alone(self):
        v=vote()
        self.assertEqual(Evidence.decode(v.encode()),v)
        self.assertIsNone(propose(Models(),"g",v.possible,[v],False)[0])
        p,_=propose(Models(),"g",v.possible,[v],True)
        self.assertEqual((p.tx,p.rival),("short","long"))

    def test_partial_or_incomplete_evidence_cannot_identify_nested(self):
        for v in (vote(902),vote(pos=1774),vote()):
            if v.five==850 and v.end.position==1799:
                v.exact.pop("long")
            self.assertIsNone(propose(Models(),"g",v.possible,[v],True)[0])

    def test_independent_sites_and_long_model_veto(self):
        r=EndResolver(Models(),True,csv.writer(io.StringIO()))
        for veto in (False, True):
            if veto:
                r.observed.add("long")
            for cb,start in (("A",850),("B",858),("C",849),("D",870)):
                v=vote(start)
                self.assertTrue(r.stage(cb,"g","u",[None],[v],v.possible))
            output={row[0]:row[-1] for row in r.finish()}
            self.assertEqual(output,{"A":None if veto else "short","B":None,"C":None,"D":None})
            self.assertFalse(r.observed or r.pending or r.witnesses)


if __name__=="__main__":
    unittest.main()
