from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import pysam

from isoflora.inputs import read_tags, run_isoprep


CB = "ACGTACGTAATGCATGCACC"
UR = "AACCGGTTAC"
QNAME = f"r9|||CB:Z:{CB}|||UR:Z:{UR}"


class TagTests(unittest.TestCase):
    def test_qname_and_matching_auxiliary_tags(self):
        read = pysam.AlignedSegment()
        read.query_name = QNAME
        self.assertEqual(read_tags(read), (CB, UR, None))
        self.assertEqual(read.get_tags(), [])
        read.query_name += "|||DB:Z:sample_cell1"
        read.set_tag("CB", CB)
        self.assertEqual(read_tags(read), (CB, UR, "sample_cell1"))
        self.assertEqual(read.query_name, QNAME + "|||DB:Z:sample_cell1")
        self.assertEqual(read.get_tags(), [("CB", CB)])

    def test_auxiliary_only_and_type_checks(self):
        read = pysam.AlignedSegment()
        read.query_name = "r9"
        read.set_tag("UR", UR)
        read.set_tag("CB", CB)
        read.set_tag("DB", "sample_cell2")
        self.assertEqual(read_tags(read), (CB, UR, "sample_cell2"))
        read.set_tag("DB", 2)
        with self.assertRaisesRegex(ValueError, "DB"):
            read_tags(read)

    def test_missing_malformed_or_conflicting(self):
        read = pysam.AlignedSegment()
        for name in ("r9", QNAME[:-1], QNAME + "|||DB:Z:", QNAME + "|||UR:Z:" + UR,
                     QNAME.replace("CB:Z:", "CB:i:"), QNAME.replace(CB, "T" * 19),
                     QNAME.replace(UR, "N" * 10)):
            with self.subTest(name=name), self.assertRaises(ValueError):
                read.query_name = name
                read_tags(read)
        read.query_name = QNAME
        read.set_tag("UR", "T" * 10)
        with self.assertRaisesRegex(ValueError, "UR"):
            read_tags(read)
        read.set_tags([("CB", CB), ("CB", CB)])
        with self.assertRaisesRegex(ValueError, "CB"):
            read_tags(read)


class RunnerTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.data = Path(tmp.name)
        self.root = self.data / "out folder"
        self.fq = self.data / "input;with spaces.fastq.gz"
        self.fq.write_bytes(b"reads")
        self.ref = self.data / "ref.fa"
        self.ref.write_bytes(b"reference")
        self.whitelist = self.data / "whitelist.txt"
        self.whitelist.write_text(CB[:10])

    def run_sample(self, sample="test"):
        return run_isoprep([self.fq], sample, self.ref, self.whitelist, None, self.root, 2,
                           resolve_supported_ties=True, strict_umi=True, fulllength="all")

    def fake_run(self, cmd, *, cwd, stdout, stderr, qc_sample="test", index=True):
        self.assertEqual(cmd[0], "isoprep")
        self.assertIn("--strict-umi", cmd)
        self.assertIn("--resolve-supported-ties", cmd)
        self.assertEqual(cmd[cmd.index("--fulllength") + 1], "all")
        fastq = Path(cmd[cmd.index("--fastqs") + 1])
        self.assertEqual(fastq.read_bytes(), b"reads")
        self.assertRegex(str(fastq.resolve()), r"^[/A-Za-z0-9_.+-]+$")
        work = Path(cmd[cmd.index("--workdir") + 1])
        self.assertRegex(str(work.resolve()), r"^[/A-Za-z0-9_.+-]+$")
        folder = work / "test" / "01.data"
        folder.mkdir(parents=True)
        bam = folder / "test.bam"
        header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 800}]}
        with pysam.AlignmentFile(bam, "wb", header=header):
            pass
        if index:
            pysam.index(str(bam))
        (folder / "test.qc.tsv").write_text(
            "sample\traw_fastq_reads\tmodel_reads\tbarcode_corrected_reads\tvalid_reads\t"
            "aligned_mapped_reads\tcb_assigned_reads\tcdna_emitted_reads\n"
            f"{qc_sample}\t2\t2\t0\t0\t0\t0\t0\n"
        )
        stdout.write(b"from IsoPrep")
        return subprocess.CompletedProcess(cmd, returncode=0)

    def test_staging_and_no_overwrite(self):
        with patch("isoflora.inputs.subprocess.run", self.fake_run):
            bam = self.run_sample()
            self.assertEqual(bam, self.root / "isoprep/test/01.data/test.bam")
            with self.assertRaises(FileExistsError):
                self.run_sample()
        self.assertTrue(bam.exists())
        self.assertEqual(self.fq.read_bytes(), b"reads")
        self.assertEqual((self.root / "isoprep/isoprep.log").read_text(), "from IsoPrep")

    def test_invalid_output_is_not_published(self):
        for option in ({"qc_sample": "other"}, {"index": False}):
            self.root = self.data / next(iter(option))
            with self.subTest(option=option), patch(
                "isoflora.inputs.subprocess.run",
                lambda *args, **kwargs: self.fake_run(*args, **kwargs, **option),
            ):
                with self.assertRaises((ValueError, OSError)):
                    self.run_sample()
                self.assertFalse((self.root / "isoprep/test").exists())
                self.assertTrue((self.root / "isoprep/isoprep.log").is_file())

    def test_sample_and_failed_process(self):
        for sample in ("", ".", "..", "x/y", "a;b", "--option", "a b"):
            with self.subTest(sample=sample), self.assertRaises(ValueError):
                self.run_sample(sample)
        self.assertFalse(self.root.exists())
        with patch("isoflora.inputs.subprocess.run", return_value=subprocess.CompletedProcess([], 2)):
            with self.assertRaisesRegex(RuntimeError, "isoprep.log"):
                self.run_sample()
        self.assertFalse((self.root / "isoprep/test").exists())
