"""Independent evidence for the extra C4 estimates in the balanced layer."""
import shutil
import unittest
from unittest.mock import patch

import pysam

import test_balance
import test_splice
from isoflora import balance
from isoflora.consensus import ReferencePaths


class RecheckTests(unittest.TestCase):
    fixture = test_balance.BalanceTests
    setUp = fixture.setUp
    setup_ref = fixture.setup_ref
    read = fixture.read
    annotation = fixture.annotation
    shifted = fixture.shifted
    pair = fixture.pair
    run_fixture = fixture.run_fixture

    def proposal(self, r, partner=None):
        ann = self.annotation()
        with pysam.FastaFile(str(self.fa)) as genome:
            paths = ReferencePaths(ann, genome)
            e = paths.observe(r, "g")
            return balance._supplement(r, "g", e, ann, paths.by_gene, genome, partner)

    def mono(self, mq, cell="A", length=460, ur="A"):
        r = self.read(f"{length}M", [(100, 100+length)], 0)
        r.mapping_quality = mq
        r.is_reverse = True
        r.set_tag("CB", cell*20)
        r.set_tag("UR", ur*10)
        return r

    def one_exon(self):
        self.gtf.write_text(self.gtf.read_text().splitlines()[0].replace('101\t300','101\t500')+'\n')

    def test_overhang_across_slop_and_limits(self):
        self.one_exon()
        for n in (420, 421, 500):
            p = self.proposal(self.mono(25, length=n))
            self.assertEqual((p.kind, p.overhang), ("single_supported", n-400))
        self.assertIsNone(self.proposal(self.mono(25, length=501)))
        self.assertIsNone(self.proposal(self.mono(24)))
        r = self.mono(25)
        r.set_tag("NM", 37)
        self.assertIsNone(self.proposal(r))
        self.gtf.write_text(self.gtf.read_text()+self.gtf.read_text().replace('"tx"', '"rival"'))
        self.assertIsNone(self.proposal(self.mono(25)))

    @staticmethod
    def link(r, other):
        for a, b in ((r, other), (other, r)):
            sign = "-" if b.is_reverse else "+"
            a.set_tag("SA", f"chr,{b.reference_start+1},{sign},{b.cigarstring},"
                            f"{b.mapping_quality},{b.get_tag('NM')};")

    def test_remote_requires_live_reciprocal_and_verified_tags(self):
        for minus in (False, True):
            r, partner = self.pair(minus)
            partner.mapping_quality = 9
            self.assertIsNone(self.proposal(r, partner))
            self.link(r, partner)
            self.assertEqual(self.proposal(r, partner).kind, "c4_supported")
            partner.set_tag("UR", "G"*10)
            self.assertIsNone(self.proposal(r, partner))
            partner.set_tag("UR", r.get_tag("UR"))
            partner.query_sequence = "N"+partner.query_sequence[1:]
            self.assertIsNone(self.proposal(r, partner))
            self.assertIsNone(self.proposal(r))

    def test_insertions_and_overlap_cannot_inflate_coverage(self):
        r, partner = self.pair()
        for cigar, nm, valid in (("212M788S",0,True), ("213M787S",0,False),
                                 ("1M199I800S",199,False), ("1M199I800S",0,False),
                                 ("99M901S",0,False), ("100M900S",0,True)):
            partner.cigarstring = cigar
            partner.set_tag("NM", nm)
            self.link(r, partner)
            self.assertEqual(bool(self.proposal(r, partner)), valid, cigar)

    def test_rival_and_dirty_junctions_veto(self):
        r, partner = self.pair()
        self.assertEqual(self.proposal(r, partner).kind, "c4_full")
        self.gtf.write_text(self.gtf.read_text()+self.gtf.read_text().replace('"tx"', '"alt"'))
        self.assertIsNone(self.proposal(r, partner))
        r, partner = self.pair()
        r.query_sequence = "N"*610+r.query_sequence[610:]
        partner.query_sequence = r.query_sequence
        self.assertIsNone(self.proposal(r, partner))

    def test_same_locus_requires_consistent_inverted_spliced_partner(self):
        r = self.shifted(d=0)
        r.is_reverse = True
        partner = self.shifted(d=0)
        partner.is_supplementary = True
        r.query_sequence = r.get_forward_sequence()+r.query_sequence
        partner.query_sequence = r.get_forward_sequence()
        r.cigarstring = partner.cigarstring = "800S"+r.cigarstring
        self.link(r, partner)
        self.assertEqual(self.proposal(r, partner).kind, "paired_chain")
        partner.cigarstring = "800S200M301N200M799N200M300N200M"
        self.link(r, partner)
        self.assertIsNone(self.proposal(r, partner))

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_strong_groups_are_frozen_across_copies(self):
        self.one_exon()
        reads = [self.mono(60, "A"), self.mono(60, "A", ur="G"), self.mono(60, "C"),
                 self.mono(25, "C", ur="G"), self.mono(25, "G"), self.mono(25, "G"),
                 self.mono(25, "T"), self.mono(24, "T")]
        out = self.run_fixture(reads, "support")
        calls = test_splice.records(out, "balanced_additions")
        self.assertEqual([(r["cell"],r["reads"]) for r in calls if r["kind"]=="single_supported"],
                         [("G"*20, "2")])
        self.assertEqual([r["cell"] for r in test_splice.records(out, "balanced_checks")
                          if r["check"]=="insufficient_other_groups"], ["C"*20])

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_no_self_bootstrap_or_remap_override(self):
        self.one_exon()
        reads = [self.mono(60,"A"), self.mono(60,"C"), self.mono(25,"G"), self.mono(25,"T")]
        with patch.object(balance, "_compared", return_value=({"1"}, {"3": "different"})):
            out = self.run_fixture(reads, "remap")
        calls = test_splice.records(out, "balanced_additions")
        self.assertEqual([r["cell"] for r in calls], ["A"*20])
        checks = test_splice.records(out, "balanced_checks")
        self.assertCountEqual([r["check"] for r in checks],
                              ["candidate", "insufficient_other_groups", "remap_conflict", "remap_conflict"])

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_weak_partner_needs_two_other_direct_groups(self):
        from contextlib import redirect_stderr, redirect_stdout
        import io
        from isoflora.cli import main

        r, partner = self.pair()
        partner.mapping_quality = 8
        self.link(r, partner)
        supporters = []
        for cell in ("A", "C", "G"):
            x = self.shifted(d=0)
            x.is_reverse = True
            x.query_name = cell
            x.set_tag("CB", cell*20)
            x.set_tag("UR", "T"*10)
            supporters.append(x)
        for n in (2, 3):
            out = self.root/f"groups-{n}"
            bam = out.with_suffix(".bam")
            with pysam.AlignmentFile(bam, "wb", header=self.header) as f:
                for item in [r, *supporters[:n], partner]:
                    f.write(item)
            args = ["run", "--sample", "test", "--bam", str(bam), "--gtf", str(self.gtf),
                    "--ref", str(self.fa), "--out-dir", str(out), "--isoform-mode", "balanced",
                    "--min-genes", "1", "--cell-calling", "off"]
            with redirect_stderr(io.StringIO()) as err, redirect_stdout(io.StringIO()):
                self.assertEqual(main(args), 0, err.getvalue())
            added = test_splice.records(out, "balanced_additions")
            self.assertEqual([a["kind"] for a in added], ["c4_supported"] if n == 3 else [])
            self.assertEqual(len(test_splice.records(out, "molecules")), n+1)
