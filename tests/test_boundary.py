"""Only local, uninterrupted matches into an intron can lift end ambiguity."""
import csv
import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import pysam

from isoflora.consensus import ReferencePaths, _verified_crossing, decide
from isoflora.count import quantify
from isoflora.features import Annotation


HEADER = pysam.AlignmentHeader.from_references(["chr1"], [3000])
MAIN = [(100, 200), (300, 400)]
LEFT = [(0, 60), (108, 200), (300, 400)]
RIGHT = [(100, 200), (300, 392), (430, 550)]


def read(cigar="100M100N100M", md=None, nm=None, reverse=False, name="r"):
    r = pysam.AlignedSegment(HEADER)
    r.query_name = name
    r.reference_id = 0
    r.reference_start = 100
    r.cigarstring = cigar
    r.is_reverse = reverse
    r.mapping_quality = 60
    r.set_tag("CB", "A" * 20)
    r.set_tag("UR", "G" * 10)
    if md is not None:
        r.set_tag("MD", md)
    if nm is not None:
        r.set_tag("NM", nm)
    return r


class BoundaryTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def reference(self, models, strand="+"):
        gtf = self.root / "models.gtf"
        gtf.write_text("".join(
            f'chr1\ttest\texon\t{a+1}\t{b}\t.\t{strand}\t.\tgene_id "g"; transcript_id "{tx}";\n'
            for tx, exons in models.items() for a, b in exons))
        return ReferencePaths(Annotation(gtf, {"chr1": 3000}))

    def test_both_internal_edges_on_either_strand(self):
        for strand in "+-":
            paths = self.reference({"A": MAIN, "L": LEFT, "R": RIGHT}, strand)
            for r in (read(md="200", nm=0), read("100=100N100=", reverse=True), read(nm=0)):
                e = paths.observe(r, "g")
                self.assertEqual(e.exact, {"A": 0})
                self.assertEqual(e.excluded, [("L", "left", 108, 8), ("R", "right", 392, 8)])
                self.assertEqual(decide([e]), ("unique", "A", ["A"]))

    def test_genuine_ends_and_short_introns_still_compete(self):
        paths = self.reference({"A": MAIN, "L": LEFT[1:], "R": RIGHT[:-1],
                                "micro": [(0, 103), *LEFT[1:]],
                                "short": [(0, 50), (107, 200), (300, 400)]})
        e = paths.observe(read(md="200"), "g")
        self.assertFalse(e.excluded)
        self.assertEqual(e.possible, ["A", "L", "R", "micro", "short"])
        self.assertEqual(decide([e])[0], "ambiguous")

    def test_unverified_or_interrupted_bridge_keeps_the_competitor(self):
        paths = self.reference({"A": MAIN, "L": LEFT})
        for r in (read(), read(nm=1), read(md="7T192", nm=1), read(md="8A191"),
                  read(md="199"), read(md="200", nm=1), read(md="broken"),
                  read("7=1X92=100N100="), read("8M20I92M100N100M", md="200", nm=20),
                  read("7M2D91M100N100M", md="7^CA191", nm=2),
                  read("8=1I92=100N100="), read("8M1D91M100N100M", nm=0)):
            with self.subTest(cigar=r.cigarstring, tags=r.get_tags()):
                e = paths.observe(r, "g")
                self.assertFalse(e.excluded)
                self.assertEqual(decide([e])[0], "ambiguous")

    def test_md_coordinates_skip_N_and_I_but_count_D(self):
        r = read("10M2I40M3D47M100N100M", md="10A39^TGA147", nm=6)
        self.assertTrue(_verified_crossing(r, 392))
        self.assertFalse(_verified_crossing(read(r.cigarstring, md="50^TGA139A7", nm=6), 392))
        self.assertFalse(_verified_crossing(read(r.cigarstring, md="49^TGA148", nm=5), 392))
        self.assertTrue(_verified_crossing(read("4=12M84=100N100M", md="16A183"), 108))
        self.assertFalse(_verified_crossing(read("100=100N100="), 200))

    def test_no_new_vote_when_read_lacks_an_exact_candidate(self):
        paths = self.reference({"B": RIGHT})
        e = paths.observe(read(md="200"), "g")
        self.assertEqual((e.reason, e.possible, e.excluded), ("incompatible_path", ["B"], []))
        self.assertEqual(decide([e])[0], "unsupported")

    def test_multiple_exact_models_and_unspliced_evidence_stay_ambiguous(self):
        paths = self.reference({"A": MAIN, "B": [(80, 200), (300, 420)], "C": RIGHT})
        e = paths.observe(read(md="200"), "g")
        self.assertEqual(decide([e]), ("ambiguous", None, ["A", "B"]))
        paths = self.reference({"mono": [(100, 300)], "alt": [(100, 292), (400, 500)]})
        e = paths.observe(read("200="), "g")
        self.assertFalse(e.excluded)
        self.assertEqual(decide([e])[0], "ambiguous")

    def test_alignment_evidence_is_not_pooled_between_reads(self):
        paths = self.reference({"A": MAIN, "B": LEFT})
        support = [paths.observe(read(md=md), "g") for md in ("3A196", "10T189")]
        self.assertEqual(decide(support)[0], "ambiguous")
        support.append(paths.observe(read(md="200"), "g"))
        self.assertEqual(decide(support), ("unique", "A", ["A"]))

    def test_full_run_audit_and_umi_deduplication(self):
        paths = self.reference({"A": MAIN, "B": RIGHT})
        bam = self.root / "source.bam"
        with pysam.AlignmentFile(bam, "wb", header=HEADER) as f:
            for name in ("first", "copy"):
                f.write(read(md="200", name=name))
        counts = quantify(bam, paths.ann, self.root, consensus=True)
        self.assertEqual(dict(counts.transcripts), {("A", "A"*20): 1})
        with gzip.open(self.root/"boundary_exclusions.tsv.gz", "rt") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual([r["read_id"] for r in rows], ["first", "copy"])
        self.assertTrue(all((r["excluded_tx"], r["side"], r["edge_0based"], r["overhang_bp"],
                            r["status"], r["transcript_id"]) == ("B", "right", "392", "8", "unique", "A")
                            for r in rows))


if __name__ == "__main__":
    unittest.main()
