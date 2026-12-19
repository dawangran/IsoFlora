"""Exercise the assembled CLI using native tools and known genomic alignments."""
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

from isoflora.cli import main
from isoflora.mex import read_mex


E1, E2, E3 = (200, 500), (900, 1100), (1500, 1800)
MODELS = {"T1": (E1, E2, E3), "T2": (E1, E3)}
TOOLS = all(shutil.which(name) for name in ("minimap2", "stringtie"))


def records(path):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return {r["read_id"]: r for r in csv.DictReader(f, delimiter="\t")}


@unittest.skipUnless(TOOLS, "requires StringTie and minimap2")
class AssembledRunTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory(prefix="isoform run ")
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.bam = self.root / "source.bam"
        self.ref = self.root / "genome.fa"
        self.gtf = self.root / "reference.gtf"
        bases = random.Random(5024).choices("ACGT", k=3200)
        for left, right in ((500, 900), (1100, 1500)):
            bases[left:left+2] = "CT"
            bases[right-2:right] = "AC"
        self.genome = "".join(bases)
        self.ref.write_text(">chr1\n" + self.genome + "\n")
        self.gtf.write_text("".join(self.exons("G", tx, spans) for tx, spans in MODELS.items()))

    @staticmethod
    def exons(gene, tx, spans):
        return "".join(f'chr1\tfixture\texon\t{lo+1}\t{hi}\t.\t-\t.\t'
                       f'gene_id "{gene}"; transcript_id "{tx}";\n' for lo, hi in spans)

    def write_bam(self, reads):
        header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": len(self.genome)}]}
        with pysam.AlignmentFile(self.bam, "wb", header=header) as out:
            for name, spans, reverse, barcode, ur in reads:
                r = pysam.AlignedSegment(out.header)
                r.query_name = name
                # BAM stores the sequence in alignment orientation for both input directions.
                r.query_sequence = "".join(self.genome[lo:hi] for lo, hi in spans)
                r.reference_id, r.reference_start = 0, spans[0][0]
                r.is_reverse = reverse
                r.mapping_quality = 60
                r.cigarstring = "".join((f"{lo-spans[i-1][1]}N" if i else "") + f"{hi-lo}M"
                                        for i, (lo, hi) in enumerate(spans))
                r.set_tag("XS", "-", "A")
                r.set_tag("CB", barcode, "Z")
                r.set_tag("UR", ur, "Z")
                out.write(r)

    def invoke(self, mode="assembled", method="exact"):
        out = self.root / mode
        args = ["run", "--sample", "synthetic", "--bam", str(self.bam), "--gtf", str(self.gtf),
                "--out-dir", str(out), "--isoform-mode", mode, "--umi-method", method,
                "--min-genes", "1", "--min-cells", "1", "--threads", "1"]
        if mode == "assembled":
            args.extend(["--ref", str(self.ref)])
        err = io.StringIO()
        with redirect_stderr(err), redirect_stdout(io.StringIO()):
            status = main(args)
        self.assertEqual(status, 0, err.getvalue())
        self.assertEqual(json.loads((out / "manifest.json").read_text())["status"], "complete")
        return out, json.loads((out / "qc/summary.json").read_text())

    def test_negative_strand_both_read_directions_and_conflict(self):
        # One UR supports both transcript IDs. All other reads are repeated supports.
        rows = [(f"{tx}_{i}", spans, bool(i % 2), "A"*20, ("A" if i == 0 else base)*10)
                for (tx, spans), base in zip(MODELS.items(), "GT") for i in range(8)]
        rows.append(("shared", (E1,), False, "A"*20, "G"*10))
        self.write_bam(rows)
        out, stats = self.invoke()
        self.assertEqual(stats["assembly"]["minus_strand"], 2)
        self.assertEqual(stats["realignment"]["linked_transcripts"], 2)
        self.assertEqual(stats["realignment"]["assigned_reads"], 16)
        self.assertEqual(stats["conflicting_molecules"], 1)
        self.assertEqual((stats["gene_umis"], stats["transcript_umis"]), (3, 2))
        hits = records(out / "transcriptome/realignments.tsv.gz")
        calls = records(out / "assignments.tsv.gz")
        self.assertEqual(hits["shared"]["status"], "ambiguous_model")
        self.assertFalse(calls["shared"]["transcript_id"])
        with pysam.AlignmentFile(out / "tagged.bam", require_index=True) as stream:
            for read in stream.fetch():
                key = read.query_name
                if key == "shared":
                    self.assertFalse(read.has_tag("TX"))
                    continue
                tx, i = key.split("_")
                self.assertEqual(read.is_reverse, bool(int(i) % 2))
                self.assertEqual(read.get_tag("TX"), tx)
                self.assertEqual(hits[key]["transcript_id"], tx)
                self.assertEqual(calls[key]["tx_conflict"], "1" if i == "0" else "0")
        matrix, labels, _ = read_mex(out / "matrix/raw/transcript", "Transcript")
        self.assertEqual([key for key, _ in labels], ["T1", "T2"])
        self.assertEqual(matrix.toarray().tolist(), [[1], [1]])

    def test_no_models(self):
        # Short isolated alignment away from annotation, below StringTie's model length.
        self.write_bam([("isolated", ((2700, 2740),), False, "A"*20, "T"*10)])
        out, stats = self.invoke()
        self.assertEqual(stats["assembly"]["models"], 0)
        self.assertEqual(stats["realignment"]["queries"], 0)
        self.assertEqual(stats["transcript_status"], {"no_models": 1})
        self.assertEqual(records(out / "transcriptome/realignments.tsv.gz")["isolated"]["status"],
                         "no_models")
        self.assertEqual(read_mex(out / "matrix/raw/transcript", "Transcript")[0].shape, (0, 1))

    def test_directional_bridge_survives_rejected_transcript(self):
        # The second gene covers exactly half of T2. Its supporting read is
        # gene-ambiguous but establishes the middle UR of a directional chain.
        with self.gtf.open("a") as f:
            f.write(self.exons("H", "T3", (E3,)))
        rows = [(f"train{i}", MODELS["T2"], True, "A"*20, "G"*10) for i in range(8)]
        rows.extend([("first", (E1,), False, "C"*20, "A"*10),
                     ("bridge", MODELS["T2"], True, "C"*20, "AC" + "A"*8),
                     ("last", (E1,), False, "C"*20, "CC" + "A"*8)])
        self.write_bam(rows)
        strict, old = self.invoke("strict", "directional")
        assembled, new = self.invoke("assembled", "directional")
        self.assertEqual(old["gene_umis"], 1)
        self.assertEqual(new["gene_umis"], old["gene_umis"])
        self.assertEqual(new["corrected_reads"], 2)
        for root in (strict, assembled):
            calls = records(root / "assignments.tsv.gz")
            self.assertEqual(calls["bridge"]["gene_status"], "multi_gene")
            self.assertEqual({calls[k]["UB"] for k in ("first", "bridge", "last")}, {"A"*10})
        hits = records(assembled / "transcriptome/realignments.tsv.gz")
        self.assertEqual(hits["bridge"]["strict_transcript_id"], "T2")
        self.assertEqual(hits["bridge"]["status"], "no_genome_gene")
        self.assertFalse(hits["bridge"]["transcript_id"])
