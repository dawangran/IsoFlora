"""Independent C4 primary segment, interval, competing sequence and molecule controls."""
from contextlib import redirect_stderr, redirect_stdout
import io
import shutil
import unittest
import pysam

import test_projection
import test_splice
from isoflora import comprehensive as review, sensitivity, splice
from isoflora.cli import main
from isoflora.consensus import ReferencePaths
from isoflora.mex import read_mex


class ComprehensiveTests(unittest.TestCase):
    setUp = test_projection.ProjectionTests.setUp
    setup_ref = test_splice.LocalSequenceTests.setup_ref
    read = test_splice.LocalSequenceTests.read
    annotation = test_projection.ProjectionTests.annotation
    shifted = test_projection.ProjectionTests.shifted
    outer = test_projection.ProjectionTests.outer

    def inspect(self, read, reason="incompatible_path"):
        with pysam.FastaFile(str(self.fa)) as genome:
            return review.propose(read, "g", reason, ReferencePaths(self.annotation(), genome))

    def test_single_exon_requires_unique_interval(self):
        r = self.read("234M", [(100,334)], 0)
        reason = "uninformative_exon"
        self.assertIsNone(self.inspect(r, reason))
        model = self.gtf.read_text()
        self.gtf.write_text(model.splitlines()[0]+"\n")
        p = self.inspect(r, reason)
        self.assertEqual((p.kind,p.start,p.stop), ("single_span",0,200))
        self.assertEqual(sensitivity.select([(p,20)],0), "sensitive")
        self.gtf.write_text(self.gtf.read_text()+model.replace('"tx"', '"other"'))
        self.assertIsNone(self.inspect(r, reason))

    def test_interval_length_quality_and_two_ends(self):
        self.assertEqual(self.inspect(self.outer(35)).kind, "full_span")
        self.assertIsNone(self.inspect(self.outer(51)))
        r = self.outer(35)
        r.mapping_quality = 255
        self.assertIsNone(self.inspect(r))
        r = self.outer(35)
        r.set_tag("NM",150)
        self.assertIsNone(self.inspect(r))
        r = self.outer(35)
        r.cigarstring = r.cigarstring[:-4]+"201M"
        r.query_sequence += "A"
        self.assertIsNone(self.inspect(r))

    def test_local_sequence_and_both_strands(self):
        for minus in (False, True):
            self.setup_ref(minus=minus, micro=False)
            p = self.inspect(self.shifted(d=8))
            self.assertEqual((p.kind,p.junction,p.clean), ("refit",1,2))
            self.assertLess(p.model_edits, p.observed_edits)
            self.assertIsNone(self.inspect(self.shifted(raw=True,d=8)))
            self.assertIsNone(self.inspect(self.shifted(d=13)))
            self.assertEqual(sensitivity.select([(p,10)],0), "sensitive")
            self.assertEqual(sensitivity.select([(p._replace(clean=1),10)],1), "insufficient_groups")

    def test_full_path_cannot_override_partial_competitor(self):
        model = self.gtf.read_text().replace('"tx"', '"alt"')
        self.gtf.write_text(self.gtf.read_text()+model+model.splitlines()[0].replace("101\t300","3001\t3200")+"\n")
        self.assertIsNone(self.inspect(self.outer(35)))
        self.assertIsNone(self.inspect(self.shifted(d=8)))

    def pair(self, minus=False):
        self.setup_ref(minus=minus, micro=False)
        core = self.shifted(d=0)
        clip = self.seq[3300:3500]
        cigar = core.cigarstring
        seq = core.query_sequence
        core.is_reverse = not minus
        core.cigarstring = cigar+"200S" if minus else "200S"+cigar
        core.query_sequence = seq+clip if minus else clip+seq
        mate = self.read("800S200M" if minus else "200M800S", [(0,1000)], 0)
        mate.reference_start = 3300
        mate.is_supplementary = True
        mate.is_reverse = core.is_reverse
        mate.query_sequence = core.query_sequence
        sign = "+" if minus else "-"
        core.set_tag("SA",f"chr,3301,{sign},{mate.cigarstring},60,0;")
        mate.set_tag("SA",f"chr,101,{sign},{core.cigarstring},60,0;")
        return core, mate

    def test_barcode_end_requires_disjoint_reciprocal_same_tags(self):
        for minus in (True,False):
            a,b = self.pair(minus)
            p = self.inspect(a,"split_genomic")
            self.assertEqual(p.kind, "c4_prefix")
            self.assertEqual(sensitivity.select([(p,None)],1),"insufficient_groups")
            self.assertEqual(sensitivity.select([(p,None)],2),"sensitive")
            ann = self.annotation()
            self.assertTrue(review.confirm_prefix(a,b,ann,"g"))
            self.assertFalse(review.confirm_prefix(a,None,ann,"g"))
            b.set_tag("UR","T"*10)
            self.assertFalse(review.confirm_prefix(a,b,ann,"g"))
            b.set_tag("UR","C"*10)
            b.set_tag("SA",None)
            self.assertFalse(review.confirm_prefix(a,b,ann,"g"))
            a.is_reverse = not a.is_reverse
            self.assertIsNone(self.inspect(a,"split_genomic"))

    def test_overlapping_segments_and_multiple_partners(self):
        a,b = self.pair(True)
        b.cigarstring = "798S202M"
        a.set_tag("SA","chr,3301,+,798S202M,60,0;")
        self.assertFalse(review.confirm_prefix(a,b,self.annotation(),"g"))
        a.set_tag("SA",a.get_tag("SA")*2)
        self.assertIsNone(self.inspect(a,"split_genomic"))

    def test_spliced_remap_requires_junction_positions(self):
        r = [""]*12+["tp:A:P","cg:Z:10M2I5M50N5M2D3M"]
        r[7:9] = ["10","85"]
        self.assertTrue(splice._reproduces_chain([r], [[25,75]]))
        self.assertFalse(splice._reproduces_chain([r], [[26,76]]))
        self.assertFalse(splice._reproduces_chain([r[:-1]], [[25,75]]))
        self.assertFalse(splice._reproduces_chain([r,r], [[25,75]]))

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_split_umi_only_in_comprehensive_with_valid_partner(self):
        a,b = self.pair()
        missing,_ = self.pair()
        missing.query_name = "missing"
        missing.set_tag("UR","T"*10)
        supporters = []
        for cell in ["C","G"]:
            r = self.shifted(d=0)
            r.query_name = cell
            r.set_tag("CB",cell*20)
            r.is_reverse = True
            supporters.append(r)
        bam = self.root/"test.bam"
        with pysam.AlignmentFile(bam,"wb",header=self.header) as f:
            for r in [a,missing,*supporters,b]:
                f.write(r)
        for mode in ("sensitive","comprehensive"):
            out = self.root/mode
            args = ["run","--sample","test","--bam",str(bam),"--gtf",str(self.gtf),"--ref",str(self.fa),
                    "--out-dir",str(out),"--isoform-mode",mode,"--min-genes","1"]
            with redirect_stderr(io.StringIO()) as err, redirect_stdout(io.StringIO()):
                self.assertEqual(main(args),0,err.getvalue())
            rows = test_splice.records(out,"sensitivity_additions")
            self.assertEqual([r["kind"] for r in rows],["c4_prefix"] if mode=="comprehensive" else [])
            for layer in ["transcript","transcript_concordant","transcript_sensitive"]:
                mat,_,_ = read_mex(out/"matrix/raw"/layer,"Transcript")
                self.assertEqual(mat.sum(), 2+int(mode=="comprehensive" and layer=="transcript_sensitive"))
            if rows:
                self.assertEqual(rows[0]["UB"],"C"*10)
                self.assertEqual(rows[0]["other_full_groups"],"2")
