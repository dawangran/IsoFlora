"""Boundary, realignment and group independence checks for incompatible paths."""
import json
import shutil
import unittest
from unittest.mock import patch

import pysam

import test_balance
import test_splice
from isoflora import balance, unassigned
from isoflora.consensus import ReferencePaths
from isoflora.mex import read_mex


class UnassignedTests(unittest.TestCase):
    fixture = test_balance.BalanceTests
    setUp = fixture.setUp
    setup_ref = fixture.setup_ref
    read = fixture.read
    annotation = fixture.annotation
    shifted = fixture.shifted
    run_fixture = fixture.run_fixture

    def inspect(self, read, target=None):
        ann = self.annotation()
        with pysam.FastaFile(str(self.fa)) as genome:
            paths = ReferencePaths(ann, genome)
            e = paths.observe(read, "g")
            return unassigned.inspect(read, "g", e, ann, genome, target)

    def tip(self, left=2, right=0):
        r = self.read(f"{200+left}M800N200M300N{200+right}M",
                      [(600-left,800),(1600,1800),(2100,2300+right)], 0)
        r.reference_start = 600-left
        r.is_reverse = True
        return r

    def test_exact_partial_chain_and_boundary(self):
        for n in (1, 4):
            call, observation = self.inspect(self.tip(n))
            self.assertEqual((call.tx,call.kind,call.clean,call.overhang), ("tx","path_tip",2,n))
            self.assertIsNone(observation)
        for read in [self.tip(5),self.tip(1,1),self.tip(0),self.tip(0,9)]:
            self.assertEqual(self.inspect(read),(None,None))
        self.assertEqual(self.inspect(self.tip(), target="unknown"), (None,None))

    def test_rival_end_and_terminal_signal_veto(self):
        model = self.gtf.read_text()
        self.gtf.write_text(model+model.replace('"tx"', '"alt"').replace('601\t800','604\t800'))
        self.assertEqual(self.inspect(self.tip()),(None,None))
        self.setup_ref(minus=True, micro=False)
        r = self.tip()
        r.is_reverse = False
        self.assertEqual(self.inspect(r)[0].kind,"path_tip")
        r.cigarstring = "16S"+r.cigarstring
        r.query_sequence = "T"*16+r.query_sequence
        self.assertEqual(self.inspect(r),(None,None))

    def test_two_windows_and_competing_microexon(self):
        for minus in (True,False):
            self.setup_ref(minus=minus, micro=False)
            r = self.shifted(d=4)
            r.is_reverse = not minus
            result = self.inspect(r)[0]
            self.assertEqual((result.tx, result.kind, result.shift), ("tx","path_refit",8))
            self.assertLess(result.model_edits,result.raw_edits)
            with patch.object(unassigned.splice,"_improvement",return_value=None):
                self.assertIsNone(self.inspect(r)[0])
            with patch.object(unassigned,"_local",return_value=(1,1)):
                self.assertIsNone(self.inspect(r)[0])
            s = self.gtf.read_text()
            self.setup_ref(minus=minus,micro=True)
            self.gtf.write_text(s+self.gtf.read_text().replace('"tx"','"micro"'))
            self.assertIsNone(self.inspect(r)[0])

    def test_raw_junction_annotation_veto(self):
        r = self.shifted(d=3)
        r.is_reverse = True
        s = self.gtf.read_text().replace('"tx"','"alt"').replace('601\t800','601\t803').replace('1601\t1800','1604\t1800')
        self.gtf.write_text(self.gtf.read_text()+s)
        self.assertEqual(self.inspect(r),(None,None))

    def novel(self, cell, ub, d=24, minus=False):
        self.reference[800+d:802+d] = "CT" if minus else "GT"
        self.reference[1598+d:1600+d] = "AC" if minus else "AG"
        self.setup_ref(minus=minus,micro=False)
        r = self.shifted(raw=True, d=d)
        r.is_reverse = not minus
        r.set_tag("CB",cell*20)
        r.set_tag("UR",ub*10)
        return r

    def test_true_raw_sequence_is_protected_and_retained(self):
        for minus in (False,True):
            r = self.novel("A","C",d=4,minus=minus)
            call, observation = self.inspect(r)
            self.assertIsNone(call)
            self.assertEqual(observation,("300-600,804-1604,1800-2100",1))
            r.query_sequence = r.query_sequence[:401]+"N"+r.query_sequence[402:]
            self.assertIsNone(self.inspect(r)[1])

    def test_noncanonical_and_wrong_orientation(self):
        r = self.novel("A","C")
        r.is_reverse = False
        self.assertEqual(self.inspect(r),(None,None))
        r.is_reverse = True
        self.reference[824:826] = "AA"
        self.setup_ref(micro=False)
        self.assertEqual(self.inspect(r),(None,None))

    @unittest.skipUnless(shutil.which("minimap2"),"minimap2 required")
    def test_separate_matrix_never_counts_in_transcripts(self):
        reads = [self.novel("A","T"),self.novel("A","T"),self.novel("C","G")]
        out = self.run_fixture(reads,"supported")
        added = test_splice.records(out,"unassigned_chains")
        self.assertEqual([(r["reads"],r["groups"]) for r in added],[("2","2"),("1","2")])
        for layer in ("raw","filtered"):
            matrix = out/"matrix"/layer
            counts,ids,cells = read_mex(matrix/"unassigned_chain","Intron Chain")
            self.assertEqual((counts.sum(),len(ids),len(cells)),(2,1,2))
            self.assertEqual(read_mex(matrix/"transcript_balanced","Transcript")[0].sum(),0)
        self.assertFalse(test_splice.records(out,"allocation"))
        self.assertFalse(test_splice.records(out,"balanced_additions"))
        info = json.loads((out/"qc/summary.json").read_text())["balance"]["raw"]
        self.assertEqual((info["chain_umis"], info["chain_ids"]),(2,1))

    @unittest.skipUnless(shutil.which("minimap2"),"minimap2 required")
    def test_distinct_groups_umis_and_all_copies_required(self):
        for i,pairs in enumerate([["AT","AG"],["AT","CT"],["AT","CG","CG"],["AT","CG"]]):
            reads = [self.novel(*pair) for pair in pairs]
            if i==2:
                reads[-1].mapping_quality = 29
            with patch.object(balance, "_compared", return_value=({"1"} if i==3 else set(),{})):
                out = self.run_fixture(reads,"reject"+str(i))
            self.assertFalse(test_splice.records(out,"unassigned_chains"))

    @unittest.skipUnless(shutil.which("minimap2"),"minimap2 required")
    def test_tip_integration_and_target_veto(self):
        for i,target in enumerate([{}, {"0":"other"}]):
            with patch.object(balance, "_compared", return_value=(set(),target)):
                out = self.run_fixture([self.tip(4)], "tip"+str(i))
            additions=test_splice.records(out,"balanced_additions")
            self.assertEqual([r["kind"] for r in additions], [] if i else ["path_tip"])
            self.assertFalse(test_splice.records(out,"unassigned_chains"))

    @unittest.skipUnless(shutil.which("minimap2"),"minimap2 required")
    def test_group_and_umi_must_differ_in_the_same_witness(self):
        reads = [self.novel("A","T"),self.novel("A","G"),self.novel("C","T")]
        out = self.run_fixture(reads,"intersection")
        records = test_splice.records(out,"unassigned_chains")
        self.assertCountEqual([(r["cell"],r["UB"]) for r in records],
                              [("A"*20,"G"*10),("C"*20,"T"*10)])
