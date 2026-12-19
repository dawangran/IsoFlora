"""Barcode-side decisions with a true supplementary record and known transcript."""
from contextlib import redirect_stderr, redirect_stdout
import io
import shutil
import unittest

import pysam
import test_projection
import test_splice
from isoflora import balance
from isoflora.cli import main
from isoflora.consensus import Evidence
from isoflora.mex import read_mex


def reverse(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def link(a, b):
    for r, other in ((a, b), (b, a)):
        sign = "-" if other.is_reverse else "+"
        r.set_tag("SA", f"chr,{other.reference_start+1},{sign},{other.cigarstring},"
                        f"{other.mapping_quality},{other.get_tag('NM')};")


class SplitEvidence(unittest.TestCase):
    fixture = test_projection.ProjectionTests
    setUp = fixture.setUp
    setup_ref = fixture.setup_ref
    read = fixture.read
    annotation = fixture.annotation
    shifted = fixture.shifted

    def pair(self, minus=False, broken=False):
        # Deliberately noisier second pass. Keep both sides of each junction intact.
        a = self.shifted(d=0)
        b = self.shifted(d=0)
        seq = list(b.query_sequence)
        changes = {i for i in range(12, 790, 7) if 10 <= i % 200 < 190}
        if broken:
            changes.update((200, 400, 600))
        for i in changes:
            seq[i] = "ACGT"[("ACGT".index(seq[i])+1) % 4]
        b.set_tag("NM", len(changes))
        b.is_supplementary = True
        a.is_reverse, b.is_reverse = not minus, minus
        a.cigarstring = a.cigarstring+"800S" if minus else "800S"+a.cigarstring
        b.cigarstring = "800S"+b.cigarstring if not minus else b.cigarstring+"800S"
        extra = reverse("".join(seq))
        a.query_sequence = a.query_sequence+extra if minus else extra+a.query_sequence
        b.query_sequence = reverse(a.query_sequence)
        link(a, b)
        return a, b

    def call(self, a, b, reason="split_genomic"):
        with pysam.FastaFile(str(self.fa)) as genome:
            e = Evidence(reason, {}, [], 0)
            return balance._split_chain(a, b, "g", e, self.annotation(), genome)

    def test_both_orientations_and_reference_anchors(self):
        for minus in (True, False):
            self.setup_ref(minus=minus, micro=False)
            pair = self.pair(minus)
            call = self.call(*pair)
            self.assertEqual((call.tx, call.kind, call.clean), ("tx", "paired_junction", 3))
            self.assertIsNone(self.call(*pair, "incompatible_path"))
            self.assertIsNone(self.call(*self.pair(minus, broken=True)))

    def test_reject_competing_full_or_partial_chain(self):
        text = self.gtf.read_text()
        rival = text.replace('"tx"', '"other"')
        for extra in ("", rival.splitlines()[0].replace("101\t300","3001\t3200")+"\n"):
            self.gtf.write_text(text+rival+extra)
            self.assertIsNone(self.call(*self.pair()))

    def test_missing_or_conflicting_segment(self):
        a, b = self.pair()
        self.assertIsNone(self.call(a, None))
        for key, value in (("UR", "G"*10), ("CB", "C"*20), ("SA", None)):
            a, b = self.pair()
            b.set_tag(key, value)
            self.assertIsNone(self.call(a, b))
        a, b = self.pair()
        b.query_sequence = "N"+b.query_sequence[1:]
        self.assertIsNone(self.call(a, b))
        for idx, mq, nm in ((0, 29, 0), (0, 60, 65), (1, 19, 98), (1, 60, 121)):
            pair = self.pair()
            pair[idx].mapping_quality = mq
            pair[idx].set_tag("NM", nm)
            link(*pair)
            self.assertIsNone(self.call(*pair))

    def run_bam(self, reads, label, method="exact"):
        bam = self.root/(label+".bam")
        out = self.root/label
        with pysam.AlignmentFile(bam, "wb", header=self.header) as stream:
            for r in sorted(reads, key=lambda r:r.reference_start):
                stream.write(r)
        args = ["run","--sample","demo","--bam",str(bam),"--gtf",str(self.gtf),
                "--ref",str(self.fa),"--out-dir",str(out),"--isoform-mode","balanced",
                "--umi-method",method,"--min-genes","1","--cell-calling","off","--threads","2"]
        with redirect_stderr(io.StringIO()) as err, redirect_stdout(io.StringIO()):
            self.assertEqual(main(args), 0, err.getvalue())
        return out

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_unanimity_and_one_vote_per_corrected_umi(self):
        reads = []
        for i in range(5):
            for r in self.pair(broken=i==4):
                r.query_name = f"r{i}"
                r.set_tag("CB", ("A" if i < 3 else "G")*20)
                if i == 2:
                    r.set_tag("UR", "C"*9+"A")
                reads.append(r)
        for mode, total in (("exact", 2), ("directional", 1)):
            out = self.run_bam(reads, mode, mode)
            rows = test_splice.records(out, "balanced_additions")
            self.assertEqual(len(rows), total)
            self.assertEqual({(r["kind"], r["transcript_id"], r["cell"]) for r in rows},
                             {("paired_junction","tx","A"*20)})
            self.assertEqual(sum(int(r["reads"]) for r in rows), 3)
            self.assertTrue(all(not r["transcript_id"] for r in test_splice.records(out, "molecules")))
            self.assertEqual(read_mex(out/"matrix/raw/transcript_balanced","Transcript")[0].sum(),total)

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_single_intron_needs_two_other_barcode_groups(self):
        self.gtf.write_text("\n".join(self.gtf.read_text().splitlines()[:2])+"\n")
        a = self.read("500S200M300N200M", [(3200,3700)]+self.x[:2], 0)
        b = self.read("500M400S", [(3200,3700)]+self.x[:2], 0)
        a.is_reverse = b.is_reverse = b.is_supplementary = True
        b.reference_start = 3200
        link(a, b)
        self.assertEqual(self.call(a,b).kind, "c4_one_junction")
        reads = [a, b]
        for i, base in enumerate("ACG"):
            r = self.read("200M300N200M", self.x[:2], 0)
            r.is_reverse = True
            r.query_name = "direct"+base
            r.set_tag("CB", base*20)
            r.set_tag("UR", "T"*10)
            reads.append(r)
            out = self.run_bam(reads, "support"+base)
            rows = test_splice.records(out, "balanced_additions")
            self.assertEqual([r["kind"] for r in rows], ["c4_one_junction"] if i == 2 else [])
