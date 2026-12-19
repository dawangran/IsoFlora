"""Ranking, splice accounting and opt-in behavior of full-reference recall."""
from contextlib import redirect_stderr, redirect_stdout
import csv
import gzip
import io
import json
from pathlib import Path
import random
import shutil
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import pysam

from isoflora import recall
from isoflora.cli import main
from isoflora.consensus import ReferencePaths
from isoflora.features import Annotation
from isoflora.rescue import Rescue


class RankingTests(unittest.TestCase):
    best = recall.Hit("target", 300, True, "+", 200, 120, 320, 195, 200, 60)
    rival = best._replace(tx="rival", score=280, primary=False)
    placement = recall.Placement(Rescue("recall_mono", "target", 0), 120, 320)

    def test_repeated_target_interval_and_runner_up(self):
        for hits, choices, expected in [
                ([], [self.placement], "no_hit"),
                ([self.best], [self.placement] * 2, "other_model"),
                ([self.best], [self.placement._replace(start=146)], "other_interval"),
                ([self.best, self.rival._replace(score=300)], [self.placement], "close_rival"),
                ([self.best, self.rival._replace(score=281)], [self.placement], "close_rival"),
                ([self.best, self.rival._replace(tx="target", score=300, start=0, stop=200)],
                 [self.placement], "close_rival"),
                ([self.best._replace(tx="rival"), self.rival._replace(tx="target")],
                 [self.placement], "other_model"),
                ([self.best._replace(primary=False), self.rival._replace(primary=True)],
                 [self.placement], "orientation_or_rank"),
                ([self.best._replace(strand="-")], [self.placement], "orientation_or_rank"),
                ([self.best, self.rival._replace(primary=True)], [self.placement], "split"),
                ([self.best] + [self.rival] * 20, [self.placement], "hit_limit")]:
            with self.subTest(expected=expected):
                self.assertEqual(recall.compete(hits, choices, 200), (expected, None))

    def test_inclusive_alignment_limits(self):
        boundary = self.best._replace(qspan=170, matches=154, length=175, start=120, stop=295)
        self.assertEqual(recall.compete([boundary, self.rival], [self.placement], 200),
                         ("passed", self.placement.rescue))
        for hit in (boundary._replace(qspan=169), boundary._replace(matches=153)):
            self.assertEqual(recall.compete([hit], [self.placement], 200),
                             ("low_coverage_or_identity", None))

    def test_paf_validation_and_score_sort(self):
        targets = {"t0": ("target", 800), "t1": ("rival", 800)}
        good = "q1 200 0 200 + t0 800 120 320 195 200 60 AS:i:300 tp:A:P".split()
        other = "q1 200 0 200 + t1 800 120 320 195 200 60 AS:i:280 tp:A:S".split()
        missed = "q1 200 0 0 * * 0 0 0 0 0 0".split()
        self.assertEqual(recall._hits([other, good], targets, 200), [self.best, self.rival])
        self.assertEqual(recall._hits([missed], targets, 200), [])
        for group in ([], [good[:10]], [missed, missed], [missed, good], [good[:-1]]):
            with self.assertRaises(ValueError):
                recall._hits(group, targets, 200)
        for i, bad in ((1,"201"), (4,"."), (5,"bad"), (6,"999"), (8,"810"), (9,"201"), (11,"256")):
            with self.assertRaises(ValueError):
                recall._hits([good[:i] + [bad] + good[i+1:]], targets, 200)


def records(out, name):
    with gzip.open(out / (name + ".tsv.gz"), "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class RecallTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.gtf = self.root / "genes.gtf"
        self.fasta = self.root / "genome.fa"
        self.header = pysam.AlignmentHeader.from_dict(
            {"HD":{"SO":"coordinate"}, "SQ":[{"SN":"chr", "LN":4800}]})
        seq = random.Random(481).choices("ACGT", k=4800)
        seq[360:362], seq[698:700] = "GT", "AG"
        seq[3000:4250] = seq[1500:2750]
        self.seq = "".join(seq)
        self.fasta.write_text(">chr\n"+self.seq+"\n")
        pysam.faidx(str(self.fasta))
        self.gtf.write_text(self.exon("g","tx",100,360)+self.exon("g","tx",700,1100)
                            +self.exon("u","mono",1500,2750))

    def exon(self, gene, tx, a, b):
        return f'chr\ttest\texon\t{a+1}\t{b}\t.\t+\t.\tgene_id "{gene}"; transcript_id "{tx}";\n'

    def read(self, cell="A", umi="A", start=1800, n=300, delta=None):
        r = pysam.AlignedSegment(self.header)
        r.reference_id = 0
        r.mapping_quality = 60
        if delta is None:
            r.reference_start = start
            r.cigarstring = f"{n}M"
            ref = self.seq[start:start+n]
            r.query_sequence = ref
        else:
            r.reference_start = 100
            r.cigarstring = f"{260+delta}M340N{400-delta}M"
            r.query_sequence = self.seq[100:360]+self.seq[700:1100]
            ref = self.seq[100:360+delta]+self.seq[700+delta:1100]
        r.set_tag("NM", sum(x != y for x,y in zip(ref, r.query_sequence, strict=True)))
        r.set_tag("CB", cell*20)
        r.set_tag("UR", umi*10)
        return r

    def invoke(self, reads, name="run", enabled=True, error=None, base=True, genome=False):
        bam = self.root / (name+".bam")
        out = self.root / name
        with pysam.AlignmentFile(bam,"wb",header=self.header) as stream:
            for i, read in enumerate(sorted(reads, key=lambda r:r.reference_start)):
                read.query_name = f"read{i}"
                stream.write(read)
        args = ["run","--bam",str(bam),"--sample","test","--ref",str(self.fasta),"--gtf",str(self.gtf),
                "--out-dir",str(out),"--isoform-mode","consensus","--cell-calling","off"]
        if base:
            args += ["--consensus-rescue"]
        if enabled:
            args += ["--recall-rescue"]
        if genome:
            args += ["--recall-genome-check"]
        with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()) as err:
            status = main(args)
        self.assertEqual(status, 1 if error else 0, err.getvalue())
        if error:
            self.assertIn(error, err.getvalue())
            self.assertFalse(out.exists())
        return out

    def test_disabled_requires_no_executable(self):
        with patch("shutil.which", return_value=None):
            out = self.invoke([self.read()], enabled=False)
        self.assertFalse((out/"recall_alignments.tsv.gz").exists())
        self.assertFalse((out/"end_evidence.tsv.gz").exists())
        self.assertEqual(records(out,"molecules")[0]["status"], "unsupported")

    def test_missing_executable_or_base_mode(self):
        with patch("shutil.which", return_value=None):
            self.invoke([], name="no_tool", error="minimap2")
            self.invoke([], name="no_base", base=False, error="--consensus-rescue")
            self.invoke([], name="no_recall", enabled=False, genome=True, error="--recall-rescue")

    def test_competing_exons_and_quality_gates(self):
        with pysam.FastaFile(str(self.fasta)) as genome:
            def propose(r):
                paths = ReferencePaths(Annotation(self.gtf,{"chr":4800}), genome, end_audit=True)
                return recall.candidates(r,"u",paths.observe(r,"u"),paths)
            self.assertIsNotNone(propose(self.read()))
            for nm in (None, -1, 46):
                r = self.read()
                r.set_tag("NM",nm)
                self.assertIsNone(propose(r))
            r = self.read()
            r.set_tag("SA","chr,100,+,300M,60,0;")
            self.assertIsNone(propose(r))
            with self.gtf.open("a") as gtf:
                gtf.write(self.exon("u","alt",1700,2300))
            self.assertIsNone(propose(self.read()))

    def test_one_shift_only_if_canonical_and_within_radius(self):
        ann = Annotation(self.gtf,{"chr":4800})
        with pysam.FastaFile(str(self.fasta)) as genome:
            paths = ReferencePaths(ann, genome)
            for d in (-7,-6,6,7):
                r = self.read(delta=d)
                result = recall.candidates(r, "g", paths.observe(r,"g"), paths)
                self.assertEqual(result is not None, abs(d)<=6)
            r = self.read(delta=4)
            noncanonical = self.root / "other.fa"
            noncanonical.write_text(">chr\n"+self.seq[:360]+"AA"+self.seq[362:]+"\n")
            pysam.faidx(str(noncanonical))
            with pysam.FastaFile(str(noncanonical)) as other:
                invalid = ReferencePaths(ann, other)
                self.assertIsNone(recall.candidates(r,"g",invalid.observe(r,"g"),invalid))
            with self.gtf.open("a") as gtf:
                gtf.write(self.exon("other","rival",100,364)+self.exon("other","rival",704,1100))
            alt = ReferencePaths(Annotation(self.gtf,{"chr":4800}),genome)
            r = self.read(delta=4)
            self.assertIsNone(recall.candidates(r,"g",alt.observe(r,"g"),alt))

    def test_external_extension_uses_only_observed_chain(self):
        ann = Annotation(self.gtf,{"chr":4800})
        with pysam.FastaFile(str(self.fasta)) as genome:
            paths = ReferencePaths(ann, genome)
            for extension in (10,11,20,21):
                r = self.read(delta=0)
                r.cigarstring = f"260M340N{400+extension}M"
                r.query_sequence = self.seq[100:360]+self.seq[700:1100+extension]
                candidate = recall.candidates(r,"g",paths.observe(r,"g"),paths)
                # Base consensus already owns the first ten bases.
                if not 10 < extension <= 20:
                    self.assertIsNone(candidate)
                    continue
                placement, = candidate[1]
                self.assertEqual((placement.start, placement.stop), (0,660))
                self.assertEqual(placement.rescue.kind,"recall_chain")
                self.assertEqual(placement.rescue.runs(1),[(0,1)])

    @unittest.skipUnless(shutil.which("minimap2"), "requires minimap2")
    def test_true_mono_duplicate_and_homolog_veto(self):
        out = self.invoke([self.read(),self.read(),self.read(umi="C",n=800)])
        mol = {r["UB"][0]:r for r in records(out,"molecules")}
        self.assertEqual((mol["A"]["reads"],mol["A"]["transcript_id"]), ("2","mono"))
        self.assertEqual(len(records(out,"recall_alignments")), 2)
        q = json.loads((out/"qc/summary.json").read_text())
        self.assertEqual(q["rescues"]["raw"]["recall_mono"],1)
        self.assertEqual(q["rescues"]["raw"]["mono_exon"],1)
        self.assertEqual(q["end_audit"]["raw"]["total"],2)
        with self.gtf.open("a") as gtf:
            gtf.write(self.exon("other","rival",3000,4250))
        tied = self.invoke([self.read()],name="tie")
        self.assertEqual(records(tied,"recall_alignments")[0]["status"],"close_rival")
        self.assertFalse(records(tied,"molecules")[0]["transcript_id"])

    @unittest.skipUnless(shutil.which("minimap2"), "requires minimap2")
    def test_genomic_duplicate_not_in_annotation(self):
        # The second genomic copy has no GTF entry. A spliced record before
        # the unspliced one also checks non-contiguous genomic query ordinals.
        out=self.invoke([self.read(delta=3), self.read()],genome=True)
        entry, = records(out,"recall_genome")
        self.assertEqual((entry["read_id"],entry["status"]),("read1","close_rival"))
        ledger = {r["read_id"]:r["status"] for r in records(out,"recall_alignments")}
        self.assertEqual(ledger,{"read0":"passed","read1":"genome_check_failed"})
        self.assertFalse(any(r["transcript_id"] for r in records(out,"molecules")))

    @unittest.skipUnless(shutil.which("minimap2"), "requires minimap2")
    def test_supported_shift_and_exon_do_not_create_junctions(self):
        reads=[self.read(c,delta=0) for c in "AC"]
        reads += [self.read("C","T",delta=0)]
        for c in "AG":
            reads += [self.read(c,"G",delta=3), self.read(c,"C",start=730,n=230)]
        out=self.invoke(reads)
        evidence={(r["kind"],r["cell"][0]):(r["other_groups"],r["accepted"])
                  for r in records(out,"rescues")}
        for kind in ("recall_exon","recall_shift"):
            self.assertEqual(evidence[kind,"A"],("1","0"))
            self.assertEqual(evidence[kind,"G"],("2","1"))
        new=[r for r in records(out,"molecules") if r["cell"][0]=="G"]
        self.assertEqual([(r["transcript_id"],r["junction_runs"]) for r in new],[("tx","[]")]*2)
        support,=records(out,"qc/path_support")
        self.assertEqual((support["raw_umis"],support["raw_full_chain_umis"],
                          support["raw_partial_only_umis"],support["raw_no_junction_umis"]),
                         ("5","3","0","2"))
        self.assertTrue(all(r["full_exact_chain"]=="0" for r in records(out,"end_evidence")
                            if r["cell"][0]=="G"))
