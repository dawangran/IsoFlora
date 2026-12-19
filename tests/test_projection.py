"""Controlled checks for local splice, clipped-prefix and outer-edge evidence."""
import io
import json
import shutil
import sqlite3
import unittest
from contextlib import redirect_stderr, redirect_stdout
import pysam

import test_splice as fixture
from isoflora import projection, recall
from isoflora.cli import main
from isoflora.consensus import Evidence, ReferencePaths, CrossGroupSupport
from isoflora.count import quantify
from isoflora.features import Annotation
from isoflora.rescue import Rescue


class ProjectionTests(unittest.TestCase):
    setup_ref = fixture.LocalSequenceTests.setup_ref
    read = fixture.LocalSequenceTests.read

    def setUp(self):
        fixture.LocalSequenceTests.setUp(self)
        self.setup_ref(micro=False)
        self.x = self.spans[:2]+self.spans[3:]

    def annotation(self):
        return Annotation(self.gtf, {"chr": 5000})

    def inspect(self, r):
        with pysam.FastaFile(str(self.fa)) as genome:
            return projection.inspect(r, "g", ReferencePaths(self.annotation(), genome))

    def shifted(self, raw=False, d=8):
        spans = [(100,300),(600,800+d),(1600+d,1800),(2100,2300)] if raw else self.x
        return self.read(f"200M300N{200+d}M800N{200-d}M300N200M", spans, 0 if raw else d)

    def outer(self, over=3):
        r = self.read(f"{200+over}M300N200M800N200M300N200M",
                      [(100-over,300)]+self.x[1:], 0)
        r.reference_start = 100-over
        return r

    def prefix(self, minus=False, over=1, intron=False):
        # Last overhang base aligns perfectly in the intron as well as in the query.
        self.reference[299] = "G"
        self.reference[2100] = "C"
        self.setup_ref(minus=minus, micro=False)
        if minus:
            seq = self.seq[1800:1808] if intron else self.seq[2100:2108]
            r = self.read(f"200M300N200M800N{200+over}M{8-over}S",
                          self.x[:3]+[(1800,1808)], 0)
            r.query_sequence = r.query_sequence[:-8]+seq
        else:
            seq = self.seq[592:600] if intron else self.seq[292:300]
            r = self.read(f"{8-over}S{200+over}M800N200M300N200M",
                          [(592,600)]+self.x[1:], 0)
            r.reference_start = 600-over
            r.query_sequence = seq+r.query_sequence[8:]
        return r

    def test_shift_strands_and_local_support(self):
        for strand in (False, True):
            self.setup_ref(minus=strand, micro=False)
            state, p = self.inspect(self.shifted())
            self.assertEqual(state, "candidate")
            self.assertEqual(p.rescue.kind, "path_shift")
            self.assertEqual(p.rescue.runs(3), [(0,1),(2,3)])
            self.assertGreaterEqual(p.rescue.observed_edits-p.rescue.model_edits, 2)
            self.assertTrue(p.needs_groups)
            self.assertEqual(self.inspect(self.shifted(raw=True))[0], "no_local_gain")
            self.assertIsNone(self.inspect(self.shifted(d=21))[1])

    def test_annotated_raw_junction_and_micro_rivals(self):
        r = self.shifted()
        with self.gtf.open("a") as f:
            for a,b in [(600,808),(1608,1800)]:
                f.write(f'chr\ttest\texon\t{a+1}\t{b}\t.\t-\t.\tgene_id "h"; transcript_id "alt";\n')
        self.assertIsNone(self.inspect(r)[1])
        self.setup_ref(micro=False)
        with self.gtf.open("a") as f:
            for a,b in self.spans:
                f.write(f'chr\ttest\texon\t{a+1}\t{b}\t.\t+\t.\tgene_id "g"; transcript_id "micro";\n')
        self.assertEqual(self.inspect(r)[0], "possible_skipped_exon")

    def test_prefix_for_both_strands_no_inferred_splice(self):
        for minus in (False,True):
            state, p = self.inspect(self.prefix(minus))
            self.assertEqual(state, "candidate")
            self.assertEqual(p.rescue.kind, "path_prefix")
            self.assertTrue(p.needs_groups)
            self.assertEqual(p.upstream_edits, 0)
            self.assertEqual(p.rescue.runs(2), [(0,2)] if minus else [(1,3)])
            self.assertIsNone(self.inspect(self.prefix(minus, intron=True))[1])
            self.assertIsNone(self.inspect(self.prefix(minus, over=4))[1])

    def test_outer_one_side_and_limits(self):
        for over in (1,10):
            state,p = self.inspect(self.outer(over))
            self.assertEqual(state, "candidate")
            self.assertEqual(p.rescue.kind, "path_outer")
            self.assertFalse(p.needs_groups)
            self.assertEqual(p.rescue.runs(3), [(0,3)])
        self.assertIsNone(self.inspect(self.outer(11))[1])
        r=self.outer()
        r.cigarstring=r.cigarstring[:-4]+"201M"
        r.query_sequence=self.outer().query_sequence+"A"
        self.assertIsNone(self.inspect(r)[1])

    def test_rival_overhang_ineligible_but_protected(self):
        for order in (False,True):
            self.setup_ref(micro=False)
            data=self.gtf.read_text()
            other=data.replace('"tx"','"alt"').replace('\texon\t101\t','\texon\t102\t')
            self.gtf.write_text(other+data if order else data+other)
            self.assertEqual(self.inspect(self.outer(10))[0], "structural_rival")

    def test_quality_nm_and_contiguous_flanks(self):
        for value in (29,255):
            r=self.outer()
            r.mapping_quality=value
            self.assertIsNone(self.inspect(r)[1])
        for value in (-1,81,None):
            r=self.outer()
            r.set_tag("NM",value)
            self.assertIsNone(self.inspect(r)[1])
        r=self.shifted()
        r.query_sequence=r.query_sequence[:198]+"N"+r.query_sequence[199:]
        self.assertEqual(self.inspect(r)[0], "weak_flanks")

    def test_rank_thresholds_primary_interval_and_cross_gene(self):
        p=self.inspect(self.outer())[1]
        genes={"tx":"g","near":"g","outside":"h"}
        top=recall.Hit("tx",1250,True,"+",800,0,800,797,800,60)
        for label,margin,expected in (("near",7,False),("near",8,True),("outside",19,False),("outside",20,True)):
            runner=top._replace(tx=label,score=1250-margin,primary=False)
            self.assertEqual(projection.compete([top,runner],803,p,genes)=="passed",expected)
        for h in (top._replace(primary=False),top._replace(strand="-"),top._replace(start=26),
                  top._replace(tx="near"),top._replace(qspan=180)):
            self.assertNotEqual(projection.compete([h],803,p,genes),"passed")

    def test_no_self_support_or_contradictory_copy(self):
        db=sqlite3.connect(":memory:")
        self.addCleanup(db.close)
        ann=self.annotation()
        support=CrossGroupSupport(ann)
        review=projection.Review(db,ann)
        p=self.inspect(self.prefix())[1]
        e=Evidence("incompatible_path",{},[],2)
        db.executemany("INSERT INTO projections VALUES(?,?,?,NULL)",
                       [(i,"passed",json.dumps(p)) for i in (1,2)])
        rows=[(1,"one",e.encode()),(2,"two",e.encode())]
        support.groups["tx"].update(("self","other"))
        self.assertIsNone(review.decide("self",rows,support))
        support.groups["tx"].add("independent")
        self.assertEqual(review.decide("self",rows,support)[0],"tx")
        e.rescue=Rescue("recall_chain","other",0)
        self.assertIsNone(review.decide("self",[rows[0],(2,"two",e.encode())],support))
        review.rank(2,[],608,False)
        self.assertIsNone(review.decide("self",rows,support))

    def test_flags(self):
        with self.assertRaisesRegex(ValueError,"requires splice rescue"):
            quantify(None,None,None,path_rescue=True)

    @unittest.skipUnless(shutil.which("minimap2"),"minimap2 required")
    def test_old_terminal_vote_retained_and_both_remaps_recorded(self):
        bam=self.root/"reads.bam"
        with pysam.AlignmentFile(bam,"wb",header=self.header) as f:
            f.write(self.outer())
        args=["run","--sample","test","--bam",str(bam),"--gtf",str(self.gtf),"--ref",str(self.fa),
              "--cell-calling","off","--isoform-mode","consensus","--consensus-rescue","--recall-rescue"]
        for tag,flags,expected in (("bad",["--path-rescue"],1),("before",["--splice-rescue"],0),
                                   ("after",["--splice-rescue","--path-rescue"],0)):
            out=self.root/tag
            with redirect_stderr(io.StringIO()) as err,redirect_stdout(io.StringIO()):
                self.assertEqual(main([*args,*flags,"--out-dir",str(out)]),expected,err.getvalue())
        self.assertFalse((self.root/"before/path_checks.tsv.gz").exists())
        self.assertEqual(fixture.records(self.root/"before","molecules"),fixture.records(out,"molecules"))
        row,=fixture.records(out,"path_checks")
        self.assertEqual((row["accepted"],row["final_status"]),("0","rescued_terminal"))
        self.assertEqual(fixture.records(out,"splice_alignments")[0]["status"],"path_only")
        self.assertEqual(fixture.records(out,"splice_genome")[0]["status"],"passed")
