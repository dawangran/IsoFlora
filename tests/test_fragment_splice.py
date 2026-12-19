"""Check fragment rescue against indexed sequence and known splice paths."""
from contextlib import redirect_stderr, redirect_stdout
import csv
import gzip
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import pysam

from isoflora.cli import main
from isoflora.consensus import Evidence, ReferencePaths
from isoflora.features import Annotation


EXONS = [(100, 200), (300, 400), (500, 600), (700, 800)]
FULL = "100M100N100M100N100M100N100M"
WEAK = "100M100N86M8D6M100N100M100N100M"


def model(tx="t", exons=EXONS, strand="+", gene="g"):
    return "".join(f'chr1\ttest\texon\t{a+1}\t{b}\t.\t{strand}\t.\tgene_id "{gene}"; '
                   f'transcript_id "{tx}";\n' for a, b in exons)


def rows(root, name):
    with gzip.open(root / (name + ".tsv.gz"), "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class FragmentSpliceTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.header = pysam.AlignmentHeader.from_dict(
            {"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1200}]})
        self.gtf = self.root / "genes.gtf"
        self.gtf.write_text(model())
        self.ref = self.root / "ref.fa"
        bases = list("ACGT"*300)
        # The first three bases nearest either edge are identical in the
        # preceding exon and the intron. Only the soft clip distinguishes them.
        bases[192:200], bases[292:300] = "CCGATAAG", "TTACCAAG"
        bases[700:708], bases[600:608] = "CTAGGCAA", "CTATTTGT"
        self.seq = "".join(bases)
        self.ref.write_text(">chr1\n" + self.seq + "\n")
        pysam.faidx(str(self.ref))
        self.fa = pysam.FastaFile(str(self.ref))
        self.addCleanup(self.fa.close)

    def read(self, cigar=FULL, cell="A", umi="T", start=100):
        r = pysam.AlignedSegment(self.header)
        r.reference_id, r.reference_start, r.mapping_quality = 0, start, 60
        r.cigarstring = cigar
        query, nm = [], 0
        for op, length in r.cigartuples:
            if op == pysam.CMATCH:
                query.append(self.seq[start:start+length])
            if op in (pysam.CSOFT_CLIP, pysam.CINS):
                query.append("C"*length)
            if op in (pysam.CDEL, pysam.CINS):
                nm += length
            if op in (pysam.CMATCH, pysam.CDEL, pysam.CREF_SKIP):
                start += length
        r.query_sequence = "".join(query)
        r.set_tag("NM", nm)
        r.set_tag("CB", cell*20)
        r.set_tag("UR", umi*10)
        return r

    def partial(self, minus=False, over=2, cell="G"):
        # Give both reads a longer clip than the actual 8-base test window.
        if minus:
            r = self.read(f"100M100N100M100N{100+over}M10S", cell)
            r.query_sequence = r.query_sequence[:300] + self.seq[700:708] + "C"*(2+over)
        else:
            r = self.read(f"10S{100+over}M100N100M100N100M", cell, start=300-over)
            r.query_sequence = "C"*(2+over) + self.seq[192:200] + r.query_sequence[-300:]
        self.assertEqual(r.infer_query_length(), r.query_length)
        return r

    def paths(self, annotation=None):
        if annotation:
            self.gtf.write_text(annotation)
        return ReferencePaths(Annotation(self.gtf, {"chr1": 1200}), self.fa, fragment_rescue=True)

    def run_case(self, reads, name="out", flags=None, success=True):
        root = self.root / name
        bam = self.root / (name + ".bam")
        with pysam.AlignmentFile(bam, "wb", header=self.header) as f:
            for i, r in enumerate(sorted(reads, key=lambda r: r.reference_start)):
                r.query_name = str(i)
                f.write(r)
        if flags is None:
            flags = ["--consensus-rescue", "--ref", str(self.ref), "--fragment-rescue"]
        with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()) as err:
            rc = main(["run", "--isoform-mode", "consensus", "--sample", "tiny",
                       "--cell-calling", "off", "--min-genes", "1", "--gtf", str(self.gtf), "--bam", str(bam),
                       "--out-dir", str(root), *flags])
        self.assertEqual(rc, 0 if success else 1, err.getvalue())
        return root

    def test_opt_in_cli_and_direct_junction_counts(self):
        reads = [self.read(WEAK), self.partial(), self.read(cell="C"), self.read(cell="T")]
        before = self.run_case(reads, "before", ["--consensus-rescue", "--ref", str(self.ref)])
        self.assertFalse(rows(before, "rescues"))
        self.assertEqual(sum(bool(r["transcript_id"]) for r in rows(before, "molecules")), 2)
        root = self.run_case(reads)
        stats = json.loads((root / "qc/summary.json").read_text())
        self.assertEqual((stats["gene_umis"], stats["transcript_umis"]), (4, 4))
        self.assertEqual({(r["kind"], r["accepted"], r["other_groups"]) for r in rows(root, "rescues")},
                         {("fragment_anchor", "1", "2"), ("fragment_partial", "1", "2")})
        for kind in ("fragment_anchor", "fragment_partial"):
            self.assertEqual(stats["rescues"]["filtered"][kind], 1)
        runs = {r["cell"][0]: json.loads(r["junction_runs"]) for r in rows(root, "molecules")}
        self.assertEqual(runs, {"A": [[0, 1], [2, 3]], "G": [[1, 3]], "C": [[0, 3]], "T": [[0, 3]]})
        support, = rows(root, "qc/path_support")
        self.assertEqual((support["raw_full_chain_umis"], support["raw_partial_only_umis"]), ("2", "2"))
        end = {r["cell"][0]: r["full_exact_chain"] for r in rows(root, "end_evidence")}
        self.assertEqual(end, {"A": "0", "G": "0", "C": "1", "T": "1"})

    def test_no_self_votes_repeated_groups_or_chaining(self):
        root = self.run_case([self.read(WEAK), self.read(cell="A", umi="C"), self.partial(),
                              self.read(cell="C"), self.read(cell="C", umi="A")])
        calls = {r["kind"]: (r["accepted"], r["other_groups"]) for r in rows(root, "rescues")}
        self.assertEqual(calls, {"fragment_anchor": ("0", "1"), "fragment_partial": ("1", "2")})
        root = self.run_case([self.read(WEAK), self.partial(), self.read(cell="T"),
                              self.read("100M100N100M100N100M", "C")], "partial_support")
        self.assertEqual([r["accepted"] for r in rows(root, "rescues")], ["0", "0"])

    def test_fragment_cannot_override_a_direct_vote_or_a_conflict(self):
        reads = [self.read(WEAK), self.read(), self.partial(), self.read(cell="G"),
                 self.read(cell="C"), self.read(cell="T")]
        root = self.run_case(reads)
        result = {r["cell"][0]: (r["status"], r["transcript_id"]) for r in rows(root, "molecules")}
        self.assertEqual(result["A"], ("unique", "t"))
        self.assertEqual(result["G"], ("conflict", ""))
        self.assertFalse(any(r["accepted"] == "1" for r in rows(root, "rescues")))

    def test_all_copies_must_qualify_and_agree_on_kind(self):
        bad = self.partial()
        bad.set_tag("NM", None)
        root = self.run_case([self.read(WEAK), self.read(WEAK), self.partial(), bad,
                              self.read(WEAK, "G", "C"), self.read(cell="C"), self.read(cell="T")])
        result = {(r["cell"][0], r["UB"][0]): (r["transcript_id"], r["evidence_reads"])
                  for r in rows(root, "molecules")}
        self.assertEqual(result["A", "T"], ("t", "2"))
        self.assertEqual(result["G", "T"], ("", "0"))
        self.assertEqual(result["G", "C"], ("t", "1"))
        mixed = self.run_case([self.read(WEAK, "G"), self.partial(),
                               self.read(cell="C"), self.read(cell="T")], "mixed")
        self.assertEqual([r["accepted"] for r in rows(mixed, "rescues")], ["0", "0"])
        stats = json.loads((root / "qc/summary.json").read_text())
        self.assertEqual(stats["rescues"]["raw"]["fragment_anchor"], 2)

    def test_weak_side_requires_the_remaining_runs_to_be_unique_together(self):
        left, right = model("left", EXONS[:2]), model("right", EXONS[2:])
        p = self.paths(model() + left + right)
        e = p.observe(self.read(WEAK), "g")
        self.assertEqual(e, Evidence.decode(e.encode()))
        self.assertEqual((e.rescue.kind, e.rescue.junction_index), ("fragment_anchor", 1))
        retained = model("retained", [(100, 200), (300, 600), (700, 800)], "-", "other")
        self.assertIsNone(self.paths(model()+retained).observe(self.read(WEAK), "g").rescue)

    def test_single_weak_side_gap_and_anchor_thresholds(self):
        p = self.paths()
        for cigar in ("100M100N82M12D6M100N100M100N100M", "94M8I6M100N100M100N100M100N100M"):
            self.assertEqual(p.observe(self.read(cigar), "g").rescue.kind, "fragment_anchor")
        for r in (self.read("100M100N81M13D6M100N100M100N100M"),
                  self.read("86M8D6M100N86M8D6M100N100M100N100M"),
                  self.read("19M100N86M8D6M100N100M100N100M", start=181),
                  self.read("100M100N86M8D6M100N100M")):
            with self.subTest(cigar=r.cigarstring):
                self.assertIsNone(p.observe(r, "g").rescue)

    def test_partial_both_strands_and_observed_runs(self):
        for minus, expected in ((False, [(1, 3)]), (True, [(0, 2)])):
            p = self.paths(model(strand="-" if minus else "+"))
            for over in (1, 2, 3):
                r = self.partial(minus, over)
                for reverse in (True, False):
                    r.is_reverse = reverse
                    e = p.observe(r, "g")
                    self.assertEqual(e.rescue.kind, "fragment_partial")
                    self.assertEqual(e.rescue.runs(e.size), expected)
            self.assertIsNone(p.observe(self.partial(minus, 4), "g").rescue)
            self.assertIsNone(p.observe(self.partial(not minus), "g").rescue)

    def test_partial_requires_distinct_sequence_and_unique_placement(self):
        p = self.paths()
        r = self.partial()
        r.query_sequence = r.query_sequence[:4] + "A" + r.query_sequence[5:]
        self.assertIsNone(p.observe(r, "g").rescue)
        for cigar, clip in (("5S102M100N100M100N100M", 5), ("6S102M100N100M", 6),
                            ("6S102M100N100M100N101M", 6), ("6S9M1I93M100N100M100N100M", 6)):
            r = self.read(cigar, start=298)
            r.query_sequence = self.seq[198-clip:198] + r.query_sequence[clip:]
            self.assertIsNone(p.observe(r, "g").rescue)
        rival = model("rival", EXONS[1:], "-", "other")
        self.assertIsNone(self.paths(model()+rival).observe(self.partial(), "g").rescue)
        similar = self.root / "similar.fa"
        similar.write_text(">chr1\n"+self.seq[:292]+"TCGATAAG"+self.seq[300:]+"\n")
        pysam.faidx(str(similar))
        with pysam.FastaFile(str(similar)) as fa:
            self.assertIsNone(ReferencePaths(p.ann, fa, fragment_rescue=True).observe(self.partial(), "g").rescue)

    def test_partial_and_weak_proposals_reject_distant_tail_signals(self):
        p = self.paths()
        for r in (self.partial(), self.read(WEAK)):
            r.cigarstring = r.cigarstring.removesuffix("100M") + "40M16S"
            r.query_sequence = r.query_sequence[:-60] + "A"*16
            self.assertIsNone(p.observe(r, "g").rescue)
            r.query_sequence = r.query_sequence[:-16] + "C"*16
            self.assertIsNotNone(p.observe(r, "g").rescue)

    def test_quality_guards_apply_to_both_proposals(self):
        p = self.paths()
        for make in (lambda: self.read(WEAK), self.partial):
            r = make()
            r.mapping_quality = 29
            self.assertIsNone(p.observe(r, "g").rescue)
            r.mapping_quality = 30
            self.assertIsNotNone(p.observe(r, "g").rescue)
            for nm in (None, -1, 42):
                r.set_tag("NM", nm)
                self.assertIsNone(p.observe(r, "g").rescue)
            r = make()
            r.set_tag("s1", 100)
            r.set_tag("s2", 90)
            self.assertIsNone(p.observe(r, "g").rescue)
        r = self.read(WEAK)
        r.set_tag("NM", 7)
        self.assertIsNone(p.observe(r, "g").rescue)
        self.assertIsNone(p.observe(self.read(WEAK+"80S"), "g").rescue)

    def test_cli_rejects_missing_prerequisites(self):
        self.run_case([], "no_consensus", ["--fragment-rescue", "--ref", str(self.ref)], success=False)
        self.run_case([], "no_ref", ["--fragment-rescue", "--consensus-rescue"], success=False)
