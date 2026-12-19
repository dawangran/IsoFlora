"""An ambiguous candidate needs sequence evidence against every rival."""
from contextlib import redirect_stderr, redirect_stdout
import io
import shutil
import unittest
import pysam

import test_projection
import test_splice
from isoflora import edges, sensitivity, recall
from isoflora.cli import main
from isoflora.consensus import ReferencePaths, decide
from isoflora.mex import read_mex


class EdgeTests(unittest.TestCase):
    setUp = test_projection.ProjectionTests.setUp
    setup_ref = test_splice.LocalSequenceTests.setup_ref
    annotation = test_projection.ProjectionTests.annotation
    read = test_splice.LocalSequenceTests.read
    shifted = test_projection.ProjectionTests.shifted

    def rival(self, name="r", left=0, right=0, extra=None, gene="g", strand="+"):
        x = [(100+left,300), *self.x[1:3], (2100,2300-right)]
        if extra:
            x.append(extra)
        with self.gtf.open("a") as f:
            for lo,hi in sorted(x):
                f.write(f'chr\ttest\texon\t{lo+1}\t{hi}\t.\t{strand}\t.\tgene_id "{gene}"; transcript_id "{name}";\n')

    def assess(self, r=None):
        if r is None:
            r = self.shifted(d=0)
        with pysam.FastaFile(str(self.fa)) as fasta:
            paths = ReferencePaths(self.annotation(), genome=fasta, end_audit=True, resolve_ends=True)
            e = paths.observe(r,"g")
            self.assertEqual(decide([e])[0],"ambiguous")
            return edges.evaluate(r,"g",e,paths)

    def test_terminal_sequence_both_strands_and_sides(self):
        for strand in "+-":
            for left,right in [(15,0),(0,15)]:
                self.setup_ref(minus=strand=="-",micro=False)
                self.rival(left=left,right=right,strand=strand)
                status,p = self.assess()
                self.assertEqual(status,"candidate")
                self.assertEqual((p.tx,p.kind,p.start,p.stop,p.partial),("tx","edge",0,800,False))

    def test_all_rivals_checked_and_equal_paths_rejected(self):
        self.rival(left=15)
        self.rival("r2",right=3)
        self.assertEqual(self.assess()[0],"edge_rival")
        self.rival("same")
        self.assertIsNone(self.assess()[1])

    def test_internal_splice_alternative_sequence(self):
        self.rival(left=7,extra=(5,60))
        self.assertEqual(self.assess()[0],"candidate")
        self.reference[53:60] = self.reference[100:107]
        self.setup_ref(micro=False)
        self.rival(left=7,extra=(5,60))
        self.assertEqual(self.assess()[0],"edge_rival")

    def test_antisense_competitor(self):
        self.rival(left=12)
        self.rival("antisense",gene="g2",strand="-")
        self.assertEqual(self.assess()[0],"edge_cross_gene")

    def test_read_and_quality_veto(self):
        self.rival(left=12)
        for field,value in [("is_qcfail",True),("mapping_quality",22)]:
            r = self.shifted(d=0)
            setattr(r,field,value)
            self.assertIsNone(self.assess(r)[1])
        r = self.shifted(d=0)
        r.query_sequence = 'N'*10+r.query_sequence[10:]
        self.assertEqual(self.assess(r)[0],"edge_rival")
        r = self.shifted(d=0)
        r.cigarstring = '12M1I188M300N200M800N200M300N200M'
        r.query_sequence = r.query_sequence[:12]+'C'+r.query_sequence[12:]
        r.set_tag('NM',1)
        self.assertEqual(self.assess(r)[0],"edge_rival")

    def test_support_cannot_override_ties(self):
        self.rival(left=12)
        _,p = self.assess()
        self.assertEqual(sensitivity.select([(p,8)],0),"sensitive")
        for weak in [p._replace(clean=1),p._replace(partial=True)]:
            self.assertEqual(sensitivity.select([(weak,8)],1),"insufficient_groups")
            self.assertEqual(sensitivity.select([(weak,8)],2),"sensitive")
        self.assertEqual(sensitivity.select([(p,8),(None,None)],100),"missing_copy")
        top=recall.Hit("tx",1200,True,"+",800,0,800,800,800,60)
        for margin in (0,7,8):
            hits=[top,top._replace(tx="r",primary=False,score=1200-margin)]
            status=sensitivity.rank(p,hits,800,{"tx":"g","r":"g"},True)
            self.assertEqual(status, "close_rival" if margin<8 else "passed")

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_ambiguous_matrix_all_copies(self):
        self.rival(left=15)
        bam = self.root/"edges.bam"
        with pysam.AlignmentFile(bam,"wb",header=self.header) as f:
            for j,cell in enumerate("ACC"):
                r=self.shifted(d=0)
                if j==2:
                    # The second C copy fits both models exactly.
                    r.reference_start=120
                    r.cigarstring='180M300N200M800N200M300N200M'
                    r.query_sequence=r.query_sequence[20:]
                r.query_name=str(j)
                r.set_tag("CB",cell*20)
                f.write(r)
        out=self.root/"res"
        args=["run","--sample","edge","--bam",str(bam),"--gtf",str(self.gtf),"--ref",str(self.fa),
              "--min-genes","1","--isoform-mode","sensitive","--out-dir",str(out)]
        with redirect_stderr(io.StringIO()) as err, redirect_stdout(io.StringIO()):
            self.assertEqual(main(args),0,err.getvalue())
        self.assertEqual([x["status"] for x in test_splice.records(out,"molecules")],["ambiguous"]*2)
        added=test_splice.records(out,"sensitivity_additions")
        self.assertEqual([(r["cell"],r["kind"],r["tier"]) for r in added],[("A"*20,"edge","sensitive")])
        for layer,total in [("transcript",0),("transcript_concordant",0),("transcript_sensitive",1)]:
            mx,_,_=read_mex(out/"matrix/raw"/layer,"Transcript")
            self.assertEqual(mx.sum(),total)
