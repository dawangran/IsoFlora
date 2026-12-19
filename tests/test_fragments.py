"""Unspliced fragments with known 3' coordinates and primary alignment evidence."""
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


MONO = [(100, 700)]
MINUS = [(900, 1500)]
SPLICED = [(1700, 1800), (1900, 2000), (2100, 2500)]
REVERSE = [(2700, 3100), (3200, 3300), (3400, 3500)]


def model(tx, exons, strand="+", gene=None):
    return "".join(
        f'chr1\ttest\texon\t{a+1}\t{b}\t.\t{strand}\t.\tgene_id "{gene or tx}"; transcript_id "{tx}";\n'
        for a, b in exons)


def rows(root, name):
    with gzip.open(root / (name+".tsv.gz"), "rt") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def stats(root):
    return json.loads((root / "qc/summary.json").read_text())


class FragmentTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.header = pysam.AlignmentHeader.from_dict({
            "HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 4000}]})
        self.gtf = self.root / "genes.gtf"
        self.gtf.write_text(model("a", MONO) + model("b", MINUS, "-") +
                            model("c", SPLICED) + model("d", REVERSE, "-"))
        self.ref = self.root / "ref.fa"
        seq = list("ATCAGCTG"*500)
        for x, y, s in [(1800, 1900, "+"), (2000, 2100, "+"),
                        (3100, 3200, "-"), (3300, 3400, "-")]:
            seq[x:x+2], seq[y-2:y] = ("GT", "AG") if s == "+" else ("CT", "AC")
        self.seq = "".join(seq)
        self.ref.write_text(">chr1\n"+self.seq+"\n")
        pysam.faidx(str(self.ref))

    def read(self, spans, cb="A", umi="C", *, left="", right="", mismatches=0):
        r = pysam.AlignedSegment(self.header)
        r.reference_id, r.reference_start, r.mapping_quality = 0, spans[0][0], 60
        ops = [(4, len(left))] if left else []
        for i, (a, b) in enumerate(spans):
            if i:
                ops.append((3, a-spans[i-1][1]))
            ops.append((0, b-a))
        r.cigartuples = ops + ([(4, len(right))] if right else [])
        seq = "".join(self.seq[a:b] for a, b in spans)
        changed = seq[:mismatches].translate(str.maketrans("ACGT", "CGTA"))
        r.query_sequence = left+changed+seq[mismatches:]+right
        r.set_tag("NM", mismatches)
        r.set_tag("CB", cb*20)
        r.set_tag("UR", umi*10)
        return r

    def run_case(self, reads, *extra, name="out", enabled=True, mode="consensus",
                 rescue=True, reference=True, error=False):
        bam = self.root / (name+".bam")
        out = self.root / name
        with pysam.AlignmentFile(bam, "wb", header=self.header) as stream:
            for i, r in enumerate(sorted(reads, key=lambda r: r.reference_start)):
                r.query_name = f"r{i}"
                self.assertEqual(r.query_length, r.infer_query_length())
                stream.write(r)
        args = ["run", "--sample", "test", "--bam", str(bam), "--out-dir", str(out),
                "--gtf", str(self.gtf), "--min-genes", "1", "--isoform-mode", mode]
        if reference:
            args += ["--ref", str(self.ref)]
        if rescue:
            args += ["--consensus-rescue"]
        if enabled:
            args += ["--fragment-rescue"]
        with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()) as stderr:
            status = main([*args, *extra])
        self.assertEqual(status, int(error), stderr.getvalue())
        return out

    def test_opt_in_dedup_end_audit_and_bam(self):
        reads = [self.read([(500, 700)], right="A"*16) for _ in range(2)]
        reads[0].is_reverse = True
        baseline = self.run_case(reads, enabled=False, name="before")
        self.assertEqual(stats(baseline)["transcript_umis"], 0)
        self.assertFalse((baseline / "end_evidence.tsv.gz").exists())
        out = self.run_case(reads)
        qc = stats(out)
        self.assertEqual((qc["gene_umis"], qc["transcript_umis"]), (1, 1))
        self.assertEqual(qc["rescues"]["filtered"]["fragment_mono"], 1)
        self.assertEqual(qc["end_audit"]["raw"]["near"], 1)
        self.assertEqual(qc["transcript_status"], {"rescued_fragment_mono": 2})
        molecule, = rows(out, "molecules")
        self.assertEqual((molecule["evidence_reads"], molecule["junction_runs"]), ("2", "[]"))
        end, = rows(out, "end_evidence")
        self.assertEqual((end["tail_reads"], end["full_exact_chain"]), ("2", "0"))
        with pysam.AlignmentFile(out / "tagged.bam") as bam:
            self.assertEqual([(r.get_tag("TX"), r.cigarstring) for r in bam], [("a", "200M16S")]*2)

    def test_3p_inclusive_limits_on_both_strands(self):
        reads = []
        for cb, distance in zip("ACGT", (25, 26, -10, -11)):
            reads += [self.read([(500-distance, 700-distance)], cb),
                      self.read([(900+distance, 1100+distance)], cb, left="T"*16)]
        out = self.run_case(reads, "--supported-rescue", "junction")
        ends = rows(out, "end_evidence")
        self.assertEqual({(r["cell"][0], r["transcript_id"], r["observed_3p"]) for r in ends},
                         {("A", "a", "675"), ("G", "a", "710"),
                          ("A", "b", "926"), ("G", "b", "891")})
        self.assertEqual(stats(out)["end_audit"]["raw"]["near"], 2)

    def test_5p_overhang_and_terminal_deletion(self):
        plus = self.read([(500, 699)])
        minus = self.read([(901, 1100)])
        plus.cigarstring = "199M1D"
        minus.cigarstring = "1D199M"
        minus.reference_start = 900
        for r in (plus, minus):
            r.set_tag("NM", 1)
        out = self.run_case([self.read([(99, 700)], "C"), self.read([(900, 1501)], "C"),
                             plus, minus])
        self.assertEqual(stats(out)["gene_umis"], 4)
        self.assertEqual(stats(out)["transcript_umis"], 0)

    def test_ambiguous_strand_and_downstream_genomic_tails(self):
        self.gtf.write_text(model("a", MONO) + model("b", MINUS, "-") +
                            model("c", [(1700, 2300)], "."))
        seq = self.seq[:700]+"A"*6+self.seq[706:894]+"T"*6+self.seq[900:]
        self.ref.write_text(">chr1\n"+seq+"\n")
        pysam.faidx(str(self.ref))
        out = self.run_case([self.read([(500, 700)], right="A"*16),
                             self.read([(900, 1100)], left="T"*16),
                             self.read([(2100, 2300)])])
        self.assertEqual(stats(out)["gene_umis"], 3)
        self.assertEqual(stats(out)["transcript_umis"], 0)

    def test_mapping_error_coverage_and_competing_alignment_limits(self):
        reads = []
        for cb, umi, nm, mq, s2, clip in [
                ("A", "A", 20, 30, 89, 0), ("A", "C", 21, 60, 0, 0),
                ("C", "A", 0, 29, 0, 0), ("C", "C", 0, 60, 90, 0),
                ("G", "A", 0, 60, 0, 30), ("G", "C", 0, 60, 0, 31)]:
            start = 530 if clip else 500
            r = self.read([(start, 700)], cb, umi, left="C"*clip, mismatches=nm)
            r.mapping_quality = mq
            r.set_tag("s1", 100)
            r.set_tag("s2", s2)
            reads.append(r)
        missing = self.read([(500, 700)], "T")
        missing.set_tag("NM", None)
        out = self.run_case([*reads, missing])
        self.assertEqual(stats(out)["gene_umis"], 7)
        self.assertEqual({(r["cell"][0], r["UB"][0]) for r in rows(out, "end_evidence")},
                         {("A", "A"), ("G", "A")})

    def test_competition_includes_internal_exons_and_both_strands(self):
        self.gtf.write_text(model("a", MONO) +
                            model("b", [(10, 60), (490, 680), (800, 850)], gene="a") +
                            model("c", MINUS, "-") + model("d", [(890, 1160)]))
        out = self.run_case([self.read([(500, 700)]), self.read([(900, 1100)])],
                            "--resolve-overlapping-genes")
        self.assertEqual(stats(out)["transcript_umis"], 0)
        self.assertEqual(stats(out)["gene_umis"], 1)
        path, = rows(out, "paths")
        self.assertEqual(json.loads(path["candidates"]), ["a", "b"])

    def test_all_copies_required_and_prior_rescue_preserved(self):
        self.gtf.write_text(model("a", MONO) + model("b", MINUS, gene="a"))
        reads = [self.read([(500, 700)], "A"), self.read([(1300, 1500)], "A"),
                 self.read([(500, 700)], "C"), self.read([(420, 620)], "C")]
        out = self.run_case(reads, name="mixed")
        self.assertEqual(stats(out)["gene_umis"], 2)
        self.assertEqual(stats(out)["transcript_umis"], 0)
        self.gtf.write_text(model("a", MONO))
        old = [self.read([(300, 700)]), self.read([(500, 700)])]
        before = self.run_case(old, enabled=False, name="before")
        after = self.run_case(old)
        self.assertEqual(rows(before, "molecules"), rows(after, "molecules"))
        self.assertEqual(stats(after)["rescues"]["raw"]["mono_exon"], 1)
        self.assertEqual(stats(after)["rescues"]["raw"]["fragment_mono"], 0)

    def test_full_chain_support_distinct_groups_and_no_invented_splice(self):
        reads = [self.read(SPLICED, "A", "G"), self.read(SPLICED, "C"),
                 self.read(SPLICED, "C", "T"), self.read([(2300, 2500)], "A"),
                 self.read([(2300, 2500)], "G"), self.read(REVERSE, "G"),
                 self.read(REVERSE, "T"), self.read([(2700, 2900)], "A")]
        out = self.run_case(reads, "--min-umis", "3")
        accepted = {(r["candidate_tx"], r["cell"][0], r["other_groups"])
                    for r in rows(out, "rescues") if r["accepted"] == "1"}
        self.assertEqual(accepted, {("c", "G", "2"), ("d", "A", "2")})
        counts = stats(out)["rescues"]
        self.assertEqual((counts["raw"]["fragment_terminal"], counts["filtered"]["fragment_terminal"]),
                         (2, 1))
        for r in rows(out, "qc/path_support"):
            self.assertEqual((r["raw_no_junction_umis"], r["raw_partial_only_umis"]), ("1", "0"))
            self.assertEqual(r["raw_full_chain_umis"], {"c": "3", "d": "2"}[r["transcript_id"]])
            self.assertEqual(r["filtered_no_junction_umis"], {"c": "0", "d": "1"}[r["transcript_id"]])
        unsupported = [r for r in rows(out, "molecules") if not r["transcript_id"]]
        self.assertEqual([(r["cell"][0], r["gene_id"]) for r in unsupported], [("A", "c")])
        self.assertEqual(sum(r["full_exact_chain"] == "0" for r in rows(out, "end_evidence")), 2)

    def test_fallback_never_supplies_direct_support(self):
        extended = [*SPLICED[:-1], (2100, 2505)]
        out = self.run_case([self.read(SPLICED, "A"), self.read(extended, "C"),
                             self.read([(2300, 2500)], "G"), self.read([(2300, 2500)], "T")])
        self.assertEqual(stats(out)["transcript_umis"], 2)
        self.assertEqual(stats(out)["rescues"]["raw"]["terminal"], 1)
        self.assertEqual(stats(out)["rescues"]["raw"]["fragment_terminal"], 0)

    def test_cli_requires_consensus_rescue_and_reference(self):
        for name, options in [("strict", {"mode": "strict"}), ("rescue", {"rescue": False}),
                              ("reference", {"reference": False})]:
            self.run_case([self.read([(500, 700)])], name=name, error=True, **options)
