"""No borrowed ends, UMI inflation, or silent reassignment in discovery."""
from contextlib import redirect_stderr, redirect_stdout
import csv
import gzip
import io
import itertools
import json
import shutil
import unittest

import pysam

import test_unassigned
from isoflora.cli import main
from isoflora.discovery import Pair, _cluster, _representative, discover
from isoflora.features import Annotation
from isoflora.mex import read_mex


class Windows(unittest.TestCase):
    def group(self, coords, tails=(), cells="ABCDEFG", ubs="1234567"):
        return {(cells[i], "g", ubs[i]): [Pair(x, y, i in tails, str(i))]
                for i, (x, y) in enumerate(coords)}

    def test_no_transitive_link_or_independent_endpoint_votes(self):
        for points in [[(10, 110), (35, 110), (36, 110)],
                       [(10, 110), (11, 130), (10, 131)],
                       [(10, 110), (10, 220), (60, 110), (60, 220)]]:
            self.assertEqual(_cluster(self.group(points)), ("no_joint_support", set()))

    def test_closed_bounds_and_independent_tail_witnesses(self):
        points = [(10, 101), (35, 121), (20, 110)]
        for tails, expected in [((), "paired"), ((0,), "paired"), ((0, 1), "tail_supported")]:
            group = self.group(points, tails)
            self.assertEqual(_cluster(group), (expected, set(group)))
        for args in [dict(cells="AAB"), dict(ubs="112")]:
            group = self.group(points, (0, 1), **args)
            self.assertEqual(_cluster(group), ("paired", set(group)))

    def test_same_group_or_umi_cannot_validate_itself(self):
        for args in [dict(cells="AAA"), dict(ubs="111"), dict(cells="AAB", ubs="121")]:
            self.assertFalse(_cluster(self.group([(20, 110)]*3, **args))[1])

    def test_two_windows_ambiguous_and_order_independent(self):
        group = self.group([(10, 101)]*3 + [(100, 210)]*3)
        for order in [group, dict(reversed(group.items()))]:
            self.assertEqual(_cluster(order), ("tied_windows", set()))
        group[("G", "g", "7")] = [Pair(10, 101, False, "r")]
        status, support = _cluster(group)
        self.assertEqual(status, "paired")
        self.assertEqual(len(support), 4)

    def test_copies_must_fit_inside_the_same_window(self):
        group = self.group([(10, 101), (10, 102), (35, 110)])
        group[("A", "g", "1")].append(Pair(9, 102, True, "p"))
        self.assertEqual(_cluster(group)[0], "no_joint_support")
        group[("A", "g", "1")].append(Pair(99, 101, True, "q"))
        self.assertEqual(_cluster(group)[0], "copy_conflict")

    def test_never_invent_an_endpoint_pair(self):
        observations = [Pair(1, 101, False, "a"), Pair(3, 110, False, "b"), Pair(2, 115, True, "c")]
        for order in itertools.permutations(observations):
            self.assertEqual(_representative(order), observations[2])

    def test_duplicates_do_not_raise_number_of_molecules(self):
        group = self.group([(1, 101)]*2, (0, 1))
        group[("A", "g", "1")] *= 50
        self.assertEqual(_cluster(group), ("too_few", set()))


class DiscoveryCLI(unittest.TestCase):
    fixture = test_unassigned.UnassignedTests
    setUp = fixture.setUp
    setup_ref = fixture.setup_ref
    shifted = fixture.shifted
    read = fixture.read
    novel = fixture.novel

    def _run(self, name, minus=False, db=False, mode="balanced", count=4):
        out = self.root/name
        bam = self.root/(name+".bam")
        with pysam.AlignmentFile(bam, "wb", header=self.header) as f:
            for i, pair in enumerate(["AT","AT","CG","GA"][:count]):
                r = self.novel(*pair, minus=minus)
                r.query_name = str(i)
                r.set_tag("DB", "db"+pair[0])
                f.write(r)
        args = ["run","--sample","test","--bam",str(bam),"--gtf",str(self.gtf),"--ref",str(self.fa),
                "--out-dir",str(out),"--isoform-mode",mode,"--min-genes","1","--min-umis","2",
                "--cell-key", "DB" if db else "CB","--discover"]
        with redirect_stderr(io.StringIO()) as err, redirect_stdout(io.StringIO()):
            rc = main(args)
        if mode == "balanced":
            self.assertEqual(rc, 0, err.getvalue())
        else:
            self.assertEqual(rc, 1)
            self.assertIn("--discover requires", err.getvalue())
            self.assertFalse(out.exists())
        return out

    def test_reject_nonbalanced(self):
        self._run("strict", mode="strict")

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_both_strands_and_filtered_subset(self):
        for minus in [False, True]:
            out = self._run("strand"+str(minus), minus=minus, db=minus)
            cat = out/"discovery"
            info = json.loads((cat/"summary.json").read_text())
            self.assertEqual(info["input_reads"], 4)
            self.assertEqual(info["models"], 1)
            self.assertEqual(info["raw"]["umis"], 3)
            self.assertEqual(info["filtered"]["umis"], 0)
            self.assertIn("双端复现候选数", (out/"report.html").read_text())
            with (cat/"chains.tsv").open() as f:
                row, = csv.DictReader(f, delimiter="\t")
            with gzip.open(cat/"evidence.tsv.gz", "rt") as f:
                evidence = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual(len(evidence), 4)
            self.assertTrue(all(e["transcript_id"] == row["transcript_id"] for e in evidence))
            self.assertEqual((row["five_prime"],row["three_prime"]),
                             ("2300","101") if minus else ("101","2300"))
            a = Annotation(cat/"candidates.gtf", {row["chrom"]: 10000})
            self.assertEqual(a.transcript_exons[row["transcript_id"]],
                             ((100,300),(600,824),(1624,1800),(2100,2300)))
            for layer in ("raw", "filtered"):
                mat, names, cells = read_mex(cat/"matrix"/layer/"candidate", "Candidate")
                self.assertEqual(mat.sum(), info[layer]["umis"])
                self.assertEqual(names[0][0], row["transcript_id"])
                ref = read_mex(out/"matrix"/layer/"transcript_balanced", "Transcript")
                self.assertEqual(ref[0].sum(), 0)
                self.assertEqual(cells, ref[2])
            dest = self.root/("replay"+str(minus))
            with redirect_stdout(io.StringIO()):
                self.assertEqual(main(["discover","--run-dir",str(out),"--out-dir",str(dest)]), 0)
            for file in ("chains.tsv","summary.json","candidates.gtf"):
                self.assertEqual((cat/file).read_bytes(), (dest/file).read_bytes())
            with self.assertRaisesRegex(ValueError, "new output"):
                discover(out, dest)

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_too_few_and_source_safeguards(self):
        out = self._run("two", count=3)
        dest = self.root/"review"
        self.assertEqual((out/"discovery/candidates.gtf").read_bytes(), b"")
        with gzip.open(out/"balanced_checks.tsv.gz", "rt") as f:
            data = f.read()
        with gzip.open(out/"balanced_checks.tsv.gz", "wt") as f:
            f.write(data.replace("\tunassigned\n", "\tfractional\n", 1))
        with self.assertRaisesRegex(ValueError, "Conflicting"):
            discover(out, dest)
        self.assertFalse(dest.exists())
        (out/"manifest.json").write_text('{"status":"failed","parameters":{}}')
        with self.assertRaisesRegex(ValueError, "complete balanced"):
            discover(out, dest)
