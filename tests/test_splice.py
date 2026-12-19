"""Independent insertions, local competing splice paths and fallback precedence."""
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

import pysam

from isoflora import recall, splice
from isoflora.cli import main
from isoflora.consensus import (CrossGroupSupport, Evidence, ReferencePaths, _splice_fallback,
                                assign_molecule, ledgers)
from isoflora.count import Counts
from isoflora.ends import End
from isoflora.features import Annotation
from isoflora.rescue import Rescue


def records(folder, name):
    with gzip.open(folder/(name+".tsv.gz"), "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class FallbackTests(unittest.TestCase):
    hit = recall.Hit("tx", 310, True, "+", 197, 0, 200, 188, 200, 60)
    runner = hit._replace(tx="rival", score=298, primary=False)
    option = splice.Candidate(Rescue("splice_shift", "tx", 0, 0, 0, 1), 0, 200, True, None)

    def test_disjoint_junction_runs(self):
        for offset, site, expect in ((2, 0, [(4, 6)]), (1, 1, [(1, 2), (4, 5)]),
                                     (0, 2, [(0, 2)])):
            r = Rescue("splice_micro", "tx", offset, 0, 0, site)
            self.assertEqual(r.runs(3), expect)
        self.assertEqual(Rescue("splice_anchor", "tx", 2, 0, 0, 1).runs(3), [(2, 3), (4, 5)])

    def test_score_margin_and_cap(self):
        hits = [self.hit, self.runner]
        self.assertEqual(splice.compete(hits, [self.option], 200, 2), ("passed", self.option, True))
        for options, n in (([self.option._replace(unique_anchors=False)], 2), ([self.option], 1)):
            self.assertEqual(splice.compete(hits, options, 200, n)[0], "close_rival")
        for margin in (0, 11, 12, 19, 20):
            runner = self.runner._replace(score=310-margin)
            status, _, need = splice.compete([self.hit, runner], [self.option], 200, 3)
            self.assertEqual(status, "close_rival" if margin < 12 else "passed")
            if margin >= 12:
                self.assertEqual(need, margin < 20)
        self.assertEqual(splice.compete([self.hit]+[self.runner]*100, [self.option], 200, 2)[0], "hit_limit")
        self.assertEqual(splice.compete(hits, [self.option]*2, 200, 3)[0], "other_model")

    def test_competitor_at_another_position_or_gene(self):
        for hit, why in ((self.hit._replace(tx="elsewhere"), "other_model"),
                         (self.hit._replace(stop=226), "other_interval"),
                         (self.hit._replace(strand="-"), "orientation_or_rank")):
            self.assertEqual(splice.compete([hit], [self.option], 200, 3)[0], why)

    def test_short_or_adjacent_flanks(self):
        self.assertEqual(splice._weak_site([(0, 4), (3, 30), (0, 150)]), 0)
        self.assertIsNone(splice._weak_site([(0, 3), (3, 30), (0, 150)]))
        self.assertIsNone(splice._weak_site([(0, 20), (3, 30), (0, 6), (3, 30), (0, 150)]))
        self.assertIsNone(splice._weak_site([(0, 20), (1, 20), (3, 30), (0, 150)]))
        self.assertEqual(splice._weak_site([(0, 20), (1, 20), (3, 30), (0, 150)], 48), 0)

    def test_secondary_evidence_survives_storage(self):
        end = End(200, 0, 0, None, "unchecked", 60)
        extra = splice.Fallback(self.option.rescue, end, 3, True)
        e = Evidence("incompatible_path", {}, [], 3, splice=extra)
        for old in (None, Rescue("recall_shift", "tx", 0)):
            e.rescue = old
            e.end = end if old else None
            self.assertEqual(Evidence.decode(e.encode()), e)

    def test_cross_group_copies_and_legacy_veto(self):
        class Models:
            gene_strands = {"g": "+"}
            transcript_genes = {"tx": "g"}
            transcript_exons = {"tx": [(0, 50), (110, 210)]}
        support = CrossGroupSupport(Models())
        end = End(200, 0, 0, None, "unchecked", 60)
        proposal = splice.Fallback(self.option.rescue, end, 2, True)
        e = Evidence("incompatible_path", {}, [], 2, splice=proposal)
        support.groups["tx"].update(["c", "d"])
        self.assertIsNone(_splice_fallback([e], "c", support))
        support.groups["tx"].add("e")
        self.assertEqual(_splice_fallback([e, e], "c", support)[0], "tx")
        for alt in (None, proposal._replace(rescue=self.option.rescue._replace(candidate_tx="alt")),
                    proposal._replace(rescue=self.option.rescue._replace(kind="splice_micro")),
                    proposal._replace(tail=End(200, 18, 14, 1, "rich", 60))):
            self.assertIsNone(_splice_fallback([e, Evidence("incompatible_path", {}, [], 2, splice=alt)],
                                               "c", support))
        other = Evidence("incompatible_path", {}, [], 2, rescue=Rescue("recall_shift", "other", 0),
                         end=end, splice=proposal)
        with TemporaryDirectory() as tmp:
            with ledgers(Path(tmp), True) as writers:
                counts = Counts()
                members = [(1, "a", e.encode()), (2, "b", other.encode())]
                assign_molecule(writers, counts, "c", "g", "u", members, support=support)
                list(support.finish(writers, counts, None))
            self.assertFalse(counts.transcripts)
            self.assertEqual(records(Path(tmp), "molecules")[0]["status"], "unsupported")


class LocalSequenceTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.gtf, self.fa = self.root/"input.gtf", self.root/"ref.fa"
        self.header = pysam.AlignmentHeader.from_dict(
            {"HD":{"SO":"coordinate"}, "SQ":[{"SN":"chr", "LN":5000}]})
        self.reference = random.Random(1509).choices("ACGT", k=5000)
        self.spans = [(100, 300), (600, 800), (1200, 1214), (1600, 1800), (2100, 2300)]
        self.setup_ref()

    def setup_ref(self, minus=False, micro=True, duplicate=False):
        spans = self.spans if micro else self.spans[:2]+self.spans[3:]
        for a,b in zip(spans, spans[1:]):
            self.reference[a[1]:a[1]+2] = "CT" if minus else "GT"
            self.reference[b[0]-2:b[0]] = "AC" if minus else "AG"
        if duplicate:
            self.reference[2500:4900] = self.reference[:2400]
        self.seq = "".join(self.reference)
        self.fa.write_text(">chr\n"+self.seq+"\n")
        pysam.faidx(str(self.fa))
        strand = "-" if minus else "+"
        self.gtf.write_text("".join(f'chr\ttest\texon\t{a+1}\t{b}\t.\t{strand}\t.\tgene_id "g"; transcript_id "tx";\n'
                                    for a,b in spans))

    def read(self, cigar, spans, nm):
        r = pysam.AlignedSegment(self.header)
        r.reference_id, r.reference_start = 0, 100
        r.query_name, r.mapping_quality = "test", 60
        r.cigarstring = cigar
        r.query_sequence = "".join(self.seq[a:b] for a,b in spans)
        r.set_tag("NM", nm)
        r.set_tag("CB", "A"*20)
        r.set_tag("UR", "C"*10)
        self.assertEqual(r.infer_query_length(), r.query_length)
        return r

    def propose(self, r):
        with pysam.FastaFile(str(self.fa)) as genome:
            paths = ReferencePaths(Annotation(self.gtf, {"chr":5000}), genome, end_audit=True)
            return splice.candidates(r, "g", paths.observe(r, "g"), paths)

    def missed(self):
        return self.read("200M300N200M14I800N200M300N200M", self.spans, 14)

    def test_missed_small_exon_on_both_strands(self):
        for minus in (False, True):
            self.setup_ref(minus=minus)
            read = self.missed()
            read.is_reverse = minus
            end, n, options = self.propose(read)
            self.assertEqual((n, end.position), (3, 101 if minus else 2300))
            p, = options
            self.assertEqual((p.rescue.kind, p.micro), ("splice_micro", (1200, 1214)))
            self.assertEqual((p.rescue.observed_edits, p.rescue.model_edits), (14, 0))
            self.assertEqual(p.rescue.runs(n), [(0, 1), (3, 4)])

    def test_real_skip_and_known_alternative_are_protected(self):
        read = self.read("200M300N200M800N200M300N200M", self.spans[:2]+self.spans[3:], 0)
        self.assertIsNone(self.propose(read))
        with self.gtf.open("a") as out:
            for a,b in ((600, 800), (1600, 1800)):
                out.write(f'chr\ttest\texon\t{a+1}\t{b}\t.\t-\t.\tgene_id "h"; transcript_id "other";\n')
        self.assertIsNone(self.propose(self.missed()))

    def test_inserted_sequence_must_match_missing_exon(self):
        r = self.missed()
        seq = r.query_sequence
        r.query_sequence = seq[:400]+"N"*14+seq[414:]
        self.assertIsNone(self.propose(r))
        self.reference[1214:1216] = "AA"
        self.fa.write_text(">chr\n"+"".join(self.reference)+"\n")
        self.assertIsNone(self.propose(self.missed()))

    def test_single_shift_requires_local_gain_and_valid_radius(self):
        self.setup_ref(micro=False)
        for d in (10, 20, 21):
            cigar = f"200M300N{200+d}M800N{200-d}M300N200M"
            truth = self.spans[:2]+self.spans[3:]
            raw = [(100,300), (600,800+d), (1600+d,1800), (2100,2300)]
            r = self.read(cigar, truth, d)
            self.assertEqual(self.propose(r) is not None, d <= 20)
            self.assertIsNone(self.propose(self.read(cigar, raw, 0)))

    def test_no_hard_clips_split_or_invalid_nm(self):
        for tag, value in (("NM", None), ("NM", 13), ("NM", 200), ("SA", "chr,9,-,100M,60,1;")):
            r = self.missed()
            r.set_tag(tag,value)
            self.assertIsNone(self.propose(r))
        r = self.missed()
        r.cigarstring = "10H" + r.cigarstring
        self.assertIsNone(self.propose(r))

    def invoke(self, name, recall_flag=True):
        folder = self.root/name
        bam = self.root/"input.bam"
        with pysam.AlignmentFile(bam, "wb", header=self.header) as out:
            out.write(self.missed())
        args = ["run", "--sample", "case", "--bam", str(bam), "--out-dir", str(folder),
                "--gtf", str(self.gtf), "--ref", str(self.fa), "--cell-calling", "off",
                "--isoform-mode", "consensus", "--consensus-rescue", "--splice-rescue"]
        if recall_flag:
            args.append("--recall-rescue")
        with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()) as err:
            rc = main(args)
        self.assertEqual(rc, 0 if recall_flag else 1, err.getvalue())
        if not recall_flag:
            self.assertIn("--splice-rescue requires --recall-rescue", err.getvalue())
            self.assertFalse(folder.exists())
        return folder

    def test_cli_dependency(self):
        self.invoke("no_recall", False)

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_only_splice_batch_without_prior_candidates(self):
        folder = self.invoke("run")
        self.assertEqual(records(folder, "recall_alignments"), [])
        self.assertEqual(records(folder, "splice_genome")[0]["status"], "passed")
        self.assertEqual(records(folder, "rescues")[0]["kind"], "splice_micro")
        self.assertEqual(json.loads(records(folder, "molecules")[0]["junction_runs"]), [[0,1],[3,4]])
        self.assertIn("小外显子序列支持", (folder/"report.html").read_text())

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_unannotated_genome_competitor_vetoes_splice(self):
        self.setup_ref(duplicate=True)
        folder = self.invoke("repeat")
        self.assertNotEqual(records(folder, "splice_genome")[0]["status"], "passed")
        self.assertEqual(records(folder, "splice_alignments")[0]["status"], "genome_check_failed")
        self.assertEqual(records(folder, "molecules")[0]["status"], "unsupported")
