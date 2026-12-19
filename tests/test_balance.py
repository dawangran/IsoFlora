"""C4 extension and allocation must leave the three original transcript layers intact."""
from contextlib import redirect_stderr, redirect_stdout
import io
import json
import math
import shutil
import unittest

import pysam

import test_comprehensive
import test_splice
from isoflora import balance
from isoflora.cli import main
from isoflora.consensus import Evidence, ReferencePaths
from isoflora.mex import read_expected_mex, read_mex


class WeightTests(unittest.TestCase):
    def test_exclude_query_cell_and_do_not_promote_a_lone_supported_id(self):
        support = {"a":{"u","v","w"}, "b":{"u"}}
        self.assertIsNone(balance.weights(["a","b"], support, "u"))
        self.assertIsNone(balance.weights(["a","c"], support, "other"))
        self.assertIsNone(balance.weights(["a"], support, "other"))
        self.assertIsNone(balance.weights(["a","b"], {"a":{"x"},"b":{"x"}}, "y"))
        votes, weights = balance.weights(["c","a","b"],support,"w")
        self.assertEqual(votes, [0,2,1])
        self.assertEqual(weights,[1/6,1/2,1/3])
        self.assertEqual(math.fsum(weights), 1)


class BalanceTests(unittest.TestCase):
    fixture = test_comprehensive.ComprehensiveTests
    setUp = fixture.setUp
    setup_ref = fixture.setup_ref
    read = fixture.read
    annotation = fixture.annotation
    shifted = fixture.shifted
    outer = fixture.outer
    pair = fixture.pair

    def inspect(self, read, reason, partner=None):
        ann = self.annotation()
        with pysam.FastaFile(str(self.fa)) as genome:
            paths = ReferencePaths(ann, genome)
            return balance.inspect(read, "g", Evidence(reason, {}, [], 0), ann, paths.by_gene, genome, partner)

    def test_raw_sequence_and_known_alternative_veto(self):
        for minus in (False,True):
            self.setup_ref(minus=minus,micro=False)
            r = self.shifted(d=3)
            r.is_reverse = not minus
            status, result = self.inspect(r, "incompatible_path")
            self.assertEqual(status,"candidate")
            self.assertEqual(result.kind, "local_shift")
            raw = self.shifted(raw=True,d=3)
            raw.is_reverse = not minus
            self.assertIsNone(self.inspect(raw,"incompatible_path")[1])
            alt = self.gtf.read_text().replace('"tx"','"alt"').replace("601\t800","601\t803").replace("1601\t1800","1604\t1800")
            self.gtf.write_text(self.gtf.read_text()+alt)
            result = self.inspect(r,"incompatible_path")[1]
            self.assertTrue(result is None or result.tx=="alt")

    def test_split_supplementary_is_mandatory_and_not_a_second_vote(self):
        r, partner = self.pair()
        self.assertEqual(self.inspect(r, "split_genomic", partner)[1].kind, "c4_segment")
        self.assertIsNone(self.inspect(r, "split_genomic")[1])
        partner.set_tag("UR","G"*10)
        self.assertIsNone(self.inspect(r, "split_genomic", partner)[1])

    def test_outer_edge_and_second_candidate(self):
        r = self.outer(40)
        r.is_reverse = True
        self.assertEqual(self.inspect(r,"incompatible_path")[1].kind,"terminal_span")
        self.gtf.write_text(self.gtf.read_text()+self.gtf.read_text().replace('"tx"','"alt"'))
        self.assertIsNone(self.inspect(r,"incompatible_path")[1])

    def test_edge_competition_and_genomic_flank(self):
        r = self.shifted(d=0)
        r.is_reverse = True
        model = self.gtf.read_text()
        self.gtf.write_text(model+model.replace('"tx"','"alt"').replace('101\t300','111\t300'))
        self.assertEqual(self.inspect(r,"spliced")[1].kind,"edge_span")
        r.query_sequence = "N"*9+r.query_sequence[9:]
        self.assertIsNone(self.inspect(r,"spliced")[1])
        self.gtf.write_text(model+model.replace('"tx"','"alt"').replace('101\t300','103\t300'))
        self.assertIsNone(self.inspect(r,"spliced")[1])

    def test_single_exon_coverage_orientation_and_veto(self):
        self.gtf.write_text(self.gtf.read_text().splitlines()[0].replace('101\t300','101\t500')+'\n')
        r = self.read("460M", [(100,560)], 0)
        self.assertIsNone(self.inspect(r,"uninformative_exon")[1])
        r.is_reverse = True
        self.assertEqual(self.inspect(r,"uninformative_exon")[1].kind,"single_model")
        r.mapping_quality = 39
        self.assertIsNone(self.inspect(r,"uninformative_exon")[1])
        r.mapping_quality = 60
        self.gtf.write_text(self.gtf.read_text()+self.gtf.read_text().replace('"tx"','"alt"'))
        self.assertIsNone(self.inspect(r,"uninformative_exon")[1])

    def run_fixture(self, reads, label, mode="balanced"):
        out = self.root/label
        bam = self.root/(label+".bam")
        with pysam.AlignmentFile(bam,"wb",header=self.header) as f:
            for i,r in enumerate(sorted(reads,key=lambda r:r.reference_start)):
                r.query_name = str(i)
                r.is_reverse = True
                f.write(r)
        args = ["run","--sample","test","--bam",str(bam),"--gtf",str(self.gtf),"--ref",str(self.fa),
                "--out-dir",str(out),"--isoform-mode",mode,"--min-genes","1","--cell-calling","off"]
        with redirect_stderr(io.StringIO()) as err, redirect_stdout(io.StringIO()):
            self.assertEqual(main(args),0,err.getvalue())
        return out

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_fractional_pipeline_competing_partial_paths(self):
        alt = self.gtf.read_text().replace('"tx"','"alt"').replace("101\t300","331\t530")
        self.gtf.write_text(self.gtf.read_text()+alt)
        a = self.shifted(d=0)
        b = self.read("200M70N200M800N200M300N200M",[(330,530)]+self.x[1:],0)
        b.reference_start = 330
        b.set_tag("CB","C"*20)
        c = self.read("200M800N200M300N200M",self.x[1:],0)
        c.reference_start = 600
        c.set_tag("CB","G"*20)
        out = self.run_fixture([a,b,c],"new")
        shares = test_splice.records(out,"allocation")
        self.assertEqual([float(r["weight"]) for r in shares],[.5,.5])
        self.assertEqual(test_splice.records(out,"balanced_additions"),[])
        for layer in ["raw","filtered"]:
            folder = out/"matrix"/layer
            self.assertEqual(read_mex(folder/"transcript_balanced","Transcript")[0].sum(),2)
            m, labels, cells = read_expected_mex(folder/"transcript_expected")
            self.assertEqual(m.sum(),3)
            self.assertEqual(m[:,cells.index("G"*20)].toarray().ravel().tolist(),[.5,.5])
            with self.assertRaises(ValueError):
                read_mex(folder/"transcript_expected","Transcript")
        prior = self.run_fixture([a,b,c],"old","comprehensive")
        self.assertFalse((prior/"allocation.tsv.gz").exists())
        for name in ["molecules","assignments","sensitivity_additions"]:
            self.assertEqual(test_splice.records(out,name),test_splice.records(prior,name))

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_all_copies_must_pass_and_corrected_ub_counts_once(self):
        self.gtf.write_text(self.gtf.read_text().splitlines()[0].replace('101\t300','101\t500')+'\n')
        reads = [self.read("460M", [(100,560)], 0) for _ in range(4)]
        for r in reads[2:]:
            r.set_tag("CB","G"*20)
        reads[-1].mapping_quality = 35
        out = self.run_fixture(reads,"multi")
        s = json.loads((out/"qc/summary.json").read_text())
        self.assertEqual(s["balance"]["raw"]["single_model"],1)
        self.assertEqual(s["balance"]["raw"]["balanced"],1)
        addition, = test_splice.records(out,"balanced_additions")
        self.assertEqual((addition["cell"],addition["reads"]),("A"*20,"2"))
        self.assertTrue(all(not r["transcript_id"] for r in test_splice.records(out,"molecules")))
