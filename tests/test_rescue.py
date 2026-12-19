"""Verify that optional evidence cannot override a baseline molecule decision."""
import csv
import gzip
import io
import json
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import pysam

from isoflora.cli import main
from isoflora.consensus import Evidence, ReferencePaths, decide
from isoflora.features import Annotation
from isoflora.rescue import Rescue, _distance


EXONS = [(100, 200), (300, 400), (500, 600)]
CIGAR = "100M100N100M100N100M"
HEADER = pysam.AlignmentHeader.from_dict(
    {"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1100}]})


def read(cigar=CIGAR, start=100, seq=None, name="r", mapq=60):
    r = pysam.AlignedSegment(HEADER)
    r.query_name = name
    r.reference_id = 0
    r.reference_start = start
    r.mapping_quality = mapq
    r.cigarstring = cigar
    if seq is not None:
        r.query_sequence = seq
    r.set_tag("CB", "A"*20)
    r.set_tag("UR", "T"*10)
    return r


def records(path):
    with gzip.open(path, "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class RescueTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.gtf = self.root / "models.gtf"
        self.ref = self.root / "genome.fa"
        self.sequence = list("ACCT"*275)
        for pos, bases in [(200, "GT"), (298, "AG"), (400, "GT"), (498, "AG")]:
            self.sequence[pos:pos+2] = bases
        self.sequence = "".join(self.sequence)
        self.ref.write_text(">chr1\n"+self.sequence+"\n")
        pysam.faidx(str(self.ref))
        self.fa = pysam.FastaFile(str(self.ref))
        self.addCleanup(self.fa.close)
        self.query = "".join(self.sequence[a:b] for a, b in EXONS)
        self.altered = read("99M1I101N100M100N100M", seq=self.query)
        self.paths = self.reference(A=EXONS)

    def reference(self, **models):
        self.gtf.write_text("".join(
            f'chr1\ttest\texon\t{a+1}\t{b}\t.\t+\t.\tgene_id "g"; transcript_id "{tx}";\n'
            for tx, exons in models.items() for a, b in exons))
        self.ann = Annotation(self.gtf, {"chr1": 1100})
        return ReferencePaths(self.ann, genome=self.fa)

    def test_optional_and_evidence_roundtrip(self):
        self.assertIsNone(ReferencePaths(self.ann).observe(self.altered, "g").rescue)
        e = self.paths.observe(self.altered, "g")
        self.assertEqual(e, Evidence.decode(e.encode()))
        self.assertFalse(e.exact)
        self.assertEqual(e.rescue, Rescue("junction", "A", 0, 0, 0, 0, 199, 300, 200, 300, 1, 0))
        self.assertEqual(decide([e]), ("unique", "A", ["A"]))
        self.assertEqual(e.rescue.runs(2), [(1, 2)])

    def test_no_substitution_for_raw_splice_or_noisy_window(self):
        for seq in (self.query[:99]+self.query[100:], self.query[:90]+"N"+self.query[91:],
                    self.query[:90]+"A"+self.query[91:], None):
            cigar = "99M101N100M100N100M" if seq and len(seq)==299 else self.altered.cigarstring
            self.assertIsNone(self.paths.observe(read(cigar, seq=seq), "g").rescue)
        self.assertEqual(_distance("CAC", "CC"), 1)
        self.assertEqual(_distance("ACGT", "ATGT"), 1)

    def test_competing_near_model_or_known_splice(self):
        for rival in ([(100, 203), *EXONS[1:]], [(100, 199), (300, 460)]):
            e = self.reference(A=EXONS, B=rival).observe(self.altered, "g")
            self.assertIsNone(e.rescue)

    def test_requires_two_junctions_and_one_small_discrepancy(self):
        for cigar in ("99M1I101N100M", "95M5I105N100M100N100M", "99M1I101N99M1I101N100M"):
            r = read(cigar, seq=self.query[:200] if cigar.count("N")==1 else self.query)
            self.assertIsNone(self.paths.observe(r, "g").rescue)

    def test_terminal_limits_and_complete_chain(self):
        for start, n, ok in ((90, 110, True), (89, 111, False), (99, 101, True)):
            e = self.paths.observe(read(f"{n}M100N100M100N100M", start), "g")
            self.assertEqual(bool(e.rescue), ok)
        for r in (read("100M100N101M"), read("100M100N100M100N101M", mapq=19)):
            self.assertIsNone(self.paths.observe(r, "g").rescue)
        paths = self.reference(A=EXONS, B=[(150, 200), *EXONS[1:]])
        self.assertIsNone(paths.observe(read("100M100N100M100N101M"), "g").rescue)

    def test_partial_mono_exon_only_for_single_model_gene(self):
        r = read("200M")
        p = self.reference(A=[(100, 500)])
        self.assertEqual(p.observe(r, "g").rescue.kind, "mono_exon")
        for other in (read("199M"), read("200M", start=99), read("199M1D")):
            self.assertIsNone(p.observe(other, "g").rescue)
        self.assertIsNone(self.reference(A=[(100, 500)], B=[(700, 1000)]).observe(r, "g").rescue)

    def test_weak_evidence_never_changes_prior_votes(self):
        e = self.paths.observe(self.altered, "g")
        strong = self.paths.observe(read(), "g")
        self.assertEqual(decide([e, strong])[0], "conflict")
        self.assertEqual(decide([e, Evidence("incompatible_path", {}, [], 1)])[0], "unsupported")
        self.assertEqual(decide([e, Evidence("uninformative_exon", {}, ["B"], 0)])[0], "unsupported")
        other = Evidence("incompatible_path", {}, [], 1, rescue=Rescue("terminal", "B", 0))
        self.assertEqual(decide([e, other])[0], "unsupported")
        self.assertEqual(decide([e, e])[1], "A")

    def test_inferred_junction_is_never_observed(self):
        self.assertEqual(Rescue("junction", "T", 3, junction_index=1).runs(3), [(3, 4), (5, 6)])
        self.assertEqual(Rescue("mono_exon", "T", 0).runs(0), [])
        self.assertEqual(Rescue("terminal", "T", 0).runs(2), [(0, 2)])

    def run_cli(self, mode, *args):
        bam = self.root/"source.bam"
        with pysam.AlignmentFile(bam, "wb", header=HEADER) as f:
            f.write(self.altered)
            f.write(read(self.altered.cigarstring, seq=self.query, name="copy"))
        with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
            return main(["run", "--sample", "test", "--bam", str(bam), "--gtf", str(self.gtf),
                         "--out-dir", str(self.root/"out"), "--min-genes", "1",
                         "--isoform-mode", mode, "--consensus-rescue", *args])

    def test_cli_requires_reference_and_consensus(self):
        self.assertNotEqual(self.run_cli("strict", "--ref", str(self.ref)), 0)
        self.assertNotEqual(self.run_cli("consensus"), 0)
        wrong = self.root/"other.fa"
        wrong.write_text(">chr1\nACCT\n")
        pysam.faidx(str(wrong))
        self.assertNotEqual(self.run_cli("consensus", "--ref", str(wrong)), 0)

    def test_end_to_end_dedup_and_audit(self):
        self.assertEqual(self.run_cli("consensus", "--ref", str(self.ref)), 0)
        out = self.root/"out"
        stats = json.loads((out/"qc/summary.json").read_text())
        self.assertEqual(stats["transcript_umis"], 1)
        self.assertEqual(stats["rescues"]["filtered"]["junction"], 1)
        self.assertEqual(stats["transcript_status"], {"rescued_junction": 2})
        self.assertEqual([r["accepted"] for r in records(out/"rescues.tsv.gz")], ["1", "1"])
        m, = records(out/"molecules.tsv.gz")
        self.assertEqual(m["junction_runs"], "[[1,2]]")
        self.assertEqual(m["evidence_reads"], "2")
        self.assertIn("rescues.tsv.gz", (out/"report.html").read_text())
        with pysam.AlignmentFile(out/"tagged.bam") as bam:
            for r in bam:
                self.assertEqual(r.get_tag("TX"), "A")
                self.assertEqual(r.cigarstring, self.altered.cigarstring)
