import gzip
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import pysam

from isoflora.assembly import _export, assemble


def row(tx, start, end, strand, feature="exon"):
    return (f'chr1\ttest\t{feature}\t{start}\t{end}\t.\t{strand}\t.\t'
            f'gene_id "gene_{tx}"; transcript_id "{tx}";\n')


def sequences(path):
    with pysam.FastxFile(str(path)) as seqs:
        return {record.name: record.sequence for record in seqs}


class AssemblyTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory(prefix="IsoFlora test ")
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.ref = self.root / "reference.fa"
        self.ref.write_text(">chr1\n" + "N" * 100 + "A" * 200 + "N" * 100 + "T" * 200
                            + "N" * 600 + "A" * 200 + "N" * 100 + "C" * 200 + "N" * 300 + "\n")
        self.models = self.root / "models.gtf"
        self.fasta = self.root / "models.fa"

    def export(self, contents):
        self.models.write_text(contents)
        pysam.faidx(str(self.ref))
        with pysam.FastaFile(str(self.ref)) as genome:
            return _export(self.models, self.fasta, genome)

    def test_unsorted_exons_and_unknown_strand(self):
        gtf = row("m", 1501, 1505, "-") + row("p", 101, 103, "+")
        gtf += row("m", 1201, 1204, "-") + row("u", 401, 402, ".")
        result = self.export(gtf)
        self.assertEqual(sequences(self.fasta), {"m": "GGGGGTTTT", "p": "AAA", "u": "TT"})
        self.assertEqual(result, dict(models=3, bases=14, multi_exon=1, minus_strand=1, unstranded=1))

    def test_no_models(self):
        self.assertEqual(self.export("# empty\n")["models"], 0)
        self.assertEqual(self.fasta.read_bytes(), b"")

    def test_bad_models(self):
        for bad in (
            row("x", 1, 2001, "+"), row("x", 1, 5, "-", "transcript"),
            row("x", 1, 10, "+") + row("x", 10, 12, "+"),
            row("x", 1, 10, "+") + row("x", 20, 22, "-"),
        ):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                self.export(bad)

    def test_missing_executable(self):
        with patch("isoflora.assembly.shutil.which", return_value=None):
            with self.assertRaisesRegex(RuntimeError, "stringtie"):
                assemble(self.root / "reads.bam", self.models, self.ref, self.root, 1)

    @unittest.skipUnless(shutil.which("stringtie"), "optional StringTie executable unavailable")
    def test_stringtie_with_gzipped_guide(self):
        bam = self.root / "reads.bam"
        guide = self.root / "guide.gtf.gz"
        header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 2000}]}
        with pysam.AlignmentFile(bam, "wb", header=header) as target, gzip.open(guide, "wt") as gtf:
            for start, strand in ((100, "+"), (1200, "-")):
                tx = f"t{start}"
                gtf.write(row(tx, start + 1, start + 500, strand, "transcript"))
                gtf.write(row(tx, start + 1, start + 200, strand))
                gtf.write(row(tx, start + 301, start + 500, strand))
                for i in range(8):
                    read = pysam.AlignedSegment(target.header)
                    read.query_name = f"r{start}_{i}"
                    read.query_sequence = "A" * 400
                    read.reference_id = 0
                    read.reference_start = start
                    read.mapping_quality = 60
                    read.cigarstring = "200M100N200M"
                    read.is_reverse = strand == "-"
                    read.set_tag("XS", strand, "A")
                    target.write(read)
        index = self.ref.with_suffix(".fa.fai")
        index.write_text("unrelated index\n")
        before = {p: p.read_bytes() for p in self.root.iterdir()}
        stats = assemble(bam, guide, self.ref, self.root, 1)
        out = self.root / "transcriptome"
        self.assertEqual({p: p.read_bytes() for p in self.root.iterdir() if p.is_file()}, before)
        self.assertEqual(stats["models"], 2)
        self.assertEqual(stats["multi_exon"], 2)
        self.assertEqual(stats["minus_strand"], 1)
        self.assertEqual(stats["bases"], 800)
        self.assertTrue(stats["stringtie_version"])
        self.assertEqual(json.loads((out / "summary.json").read_text()), stats)
        self.assertIn("-L -G", (out / "stringtie.log").read_text())
        self.assertIn("transcript_id", (out / "models.gtf").read_text())
        self.assertCountEqual(sequences(out / "models.fa").values(),
                              ["A" * 200 + "T" * 200, "G" * 200 + "T" * 200])

        empty = self.root / "empty.bam"
        with pysam.AlignmentFile(empty, "wb", header=header):
            pass
        stats = assemble(empty, guide, self.ref, self.root / "empty", 1)
        self.assertEqual(stats["models"], 0)
        self.assertEqual((self.root / "empty/transcriptome/models.fa").stat().st_size, 0)
