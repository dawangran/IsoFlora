"""End-to-end check of the demo through the native IsoPrep tools and CLI."""

import gzip
from inspect import signature
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import pysam
from scipy.io import mmread


PROJECT = Path(__file__).resolve().parents[1]
TOOLS = ("isoprep", "cutadapt", "tsoclip", "pigz", "minimap2", "samtools")
MISSING = [tool for tool in TOOLS if not shutil.which(tool)]


@unittest.skipIf(MISSING, "Missing FASTQ tools: " + ", ".join(MISSING))
class FastqTests(unittest.TestCase):
    def test_demo_from_two_fastqs(self):
        for command, option in ((["isoprep", "--help"], "--resolve-supported-ties"),
                                (["samtools", "merge", "--help"], "-o ")):
            usage = subprocess.run(command, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if option not in usage.stdout:
                self.skipTest(f"{command[0]} lacks required option {option}")

        with TemporaryDirectory() as tmp:
            data, out = Path(tmp) / "demo inputs", Path(tmp) / "demo output"
            subprocess.run([sys.executable, PROJECT / "examples/demo.py", data],
                           check=True, stdout=subprocess.PIPE)
            cmd = [
                sys.executable, "-m", "isoflora", "run", "--sample", "demo",
                "--fastqs", data / "reads1.fastq.gz", data / "reads2.fastq.gz",
                "--ref", data / "reference.fa", "--gtf", data / "genes.gtf",
                "--whitelist", data / "whitelist.txt", "--valid-list", data / "valid.cell.tsv",
                "--out-dir", out, "--min-genes", "1", "--min-cells", "1",
                "--threads", "2", "--resolve-supported-ties",
            ]
            result = subprocess.run(cmd, text=True, capture_output=True)
            if result.returncode:
                log = out / "isoprep/isoprep.log"
                self.fail(result.stderr + (log.read_text()[-3000:] if log.exists() else ""))

            self.assertTrue((out / "report.html").is_file())
            stats = json.loads((out / "qc/summary.json").read_text())
            self.assertEqual(stats["isoprep"]["raw_fastq_reads"], 8)
            self.assertEqual(stats["mapped_reads"], 8)
            self.assertEqual(stats["passing_barcodes"], 2)
            self.assertEqual(stats["gene_umis"], 6)
            self.assertEqual(stats["transcript_umis"], 5)
            self.assertEqual(stats["transcript_status"], {"strict_isoform": 6, "unspliced": 2})
            with pysam.AlignmentFile(out / "tagged.bam", "rb", require_index=True) as reads:
                self.assertEqual({r.get_tag("DB") for r in reads.fetch()}, {"demo_alpha", "demo_beta"})

            # SciPy added the sparse array return option after our minimum version.
            options = {"spmatrix": False} if "spmatrix" in signature(mmread).parameters else {}
            for kind, ids, expected in (("gene", ["G1", "G2"], [[3, 2], [0, 1]]),
                                        ("transcript", ["T1", "T2"], [[2, 1], [1, 1]])):
                folder = out / "matrix/raw" / kind
                with gzip.open(folder / "features.tsv.gz", "rt") as f:
                    self.assertEqual([line.split("\t")[0] for line in f], ids)
                with gzip.open(folder / "barcodes.tsv.gz", "rt") as f:
                    self.assertEqual(f.read().splitlines(), ["ACGTACGTAATGCATGCACC", "TGCATGCACCACGTACGTAA"])
                with gzip.open(folder / "matrix.mtx.gz", "rb") as f:
                    self.assertEqual(mmread(f, **options).toarray().tolist(), expected)
