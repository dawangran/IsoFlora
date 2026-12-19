"""Cached reference data must never change query order, decisions or the UMI key."""
from contextlib import redirect_stdout, redirect_stderr
import gzip
import io
import json
import os
from pathlib import Path
import random
import shutil
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import pysam

import test_recall
from isoflora.cli import main
from isoflora.features import Annotation
from isoflora.index_cache import IndexCache
from isoflora.realign import _mapping


class CacheTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.gtf = self.root / "test.gtf"
        self.gtf.write_text(
            'c\t.\texon\t81\t120\t.\t+\t.\tgene_id "a"; transcript_id "u";\n'
            'd\t.\texon\t1\t60\t.\t-\t.\tgene_id b; transcript_id z; gene_name "B";\n'
            'c\t.\texon\t1\t60\t.\t+\t.\tgene_id "a";transcript_id "t"; gene_name "A; one";\n'
            'c\t.\texon\t81\t120\t.\t+\t.\tgene_id a; transcript_id t; gene_name "other";\n'
            'c\t.\texon\t1\t60\t.\t+\t.\tgene_id a; transcript_id t;\n'
            'c\t.\texon\t181\t220\t.\t+\t.\tgene_id a; transcript_id u;\n')
        self.contigs = {"d": 80, "c": 300}
        self.dir = self.root / "reference cache"

    def test_roundtrip_retains_dict_and_junction_order(self):
        original = Annotation(self.gtf, self.contigs)
        self.assertEqual(original.gene_names["a"], "A; one")
        for hit in (False, True):
            cache = IndexCache(self.dir)
            restored = Annotation(self.gtf, self.contigs, cache=cache)
            self.assertEqual(cache.events[0]["hit"], hit)
            for attr in vars(original):
                self.assertEqual(list(getattr(original, attr).items()), list(getattr(restored, attr).items()))

    def test_content_and_contig_identity_not_filename_or_mtime(self):
        def read(gtf, contigs, hit):
            cache = IndexCache(self.dir)
            ann = Annotation(gtf, contigs, cache=cache)
            self.assertEqual(cache.events[0]["hit"], hit)
            return ann
        read(self.gtf, self.contigs, False)
        other = self.root / "moved.gtf"
        shutil.copyfile(self.gtf, other)
        read(other, self.contigs, True)
        stat = other.stat()
        other.write_text(other.read_text().replace("181", "182"))
        os.utime(other, ns=(stat.st_atime_ns,stat.st_mtime_ns))
        self.assertEqual(read(other,self.contigs,False).transcript_exons["u"][-1], (181,220))
        self.assertNotIn("z",read(other,{"c":300},False).transcript_genes)
        with self.assertRaisesRegex(ValueError,"outside reference"):
            Annotation(other,{"c":200},cache=IndexCache(self.dir))

    def test_failed_parser_never_publishes(self):
        self.gtf.write_text("bad annotation\n")
        with self.assertRaises(ValueError):
            Annotation(self.gtf,self.contigs,cache=IndexCache(self.dir))
        self.assertEqual(list(self.dir.iterdir()), [])

    def test_corruption_rejected_even_if_length_unchanged(self):
        Annotation(self.gtf,self.contigs,cache=IndexCache(self.dir))
        payload, = self.dir.glob("*/models.jsonl")
        data = payload.read_bytes()
        payload.write_bytes(b"X"+data[1:])
        with self.assertRaisesRegex(ValueError,"Invalid index cache"):
            Annotation(self.gtf,self.contigs,cache=IndexCache(self.dir))

    def test_concurrent_publication_and_failure(self):
        first, second = IndexCache(self.dir), IndexCache(self.dir)
        with first.annotation(self.gtf,self.contigs) as (one,hit):
            self.assertFalse(hit)
            one.write_text("one")
            with second.annotation(self.gtf,self.contigs) as (two,hit):
                self.assertFalse(hit)
                two.write_text("two")
        saved, = self.dir.iterdir()
        self.assertEqual((saved/"models.jsonl").read_text(), "two")
        with self.assertRaisesRegex(RuntimeError, "interrupted"):
            with second.mapping(self.gtf,self.gtf,"splice",1000,True) as args:
                Path(args[1]).write_bytes(b"unfinished")
                raise RuntimeError("interrupted")
        self.assertEqual(list(self.dir.iterdir()),[saved])

    def test_changed_source_during_build_aborts(self):
        with self.assertRaisesRegex(ValueError, "changed during"):
            with IndexCache(self.dir).annotation(self.gtf, self.contigs) as (path, _):
                path.write_text("partial")
                self.gtf.write_text("changed")
        self.assertEqual(list(self.dir.iterdir()), [])

    def test_binary_reference_and_mapping_preset_separate_entries(self):
        exe = self.root / "mapper"
        exe.write_text("v1")
        def check(preset="map-ont", size=100, genomic=True, hit=False):
            cache = IndexCache(self.dir)
            with cache.mapping(exe,self.gtf,preset,size,genomic) as args:
                if not hit:
                    self.assertEqual(args[0],"-d")
                    Path(args[1]).write_bytes(b"index")
                else:
                    self.assertEqual(len(args),1)
            self.assertEqual(cache.events[0]["hit"],hit)
        check()
        check(hit=True)
        check(preset="splice")
        check(genomic=False)
        check(size=101)
        exe.write_text("v2")
        check()
        self.gtf.write_text("another ordered reference")
        check()

    def test_no_query_no_index(self):
        cache = IndexCache(self.dir)
        with _mapping("missing", self.root, self.root/"q", 0, 2, 10, cache=cache) as groups:
            self.assertEqual(list(groups),[])
        self.assertEqual(cache.events,[])
        self.assertEqual(list(self.dir.iterdir()),[])

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_identical_paf_with_two_presets_and_different_hit_limits(self):
        seq = "".join(random.Random(42).choices("ACGT", k=3500))
        ref = self.root/"models.fa"
        ref.write_text(f">t0\n{seq}\n>t1\n{seq}\n")
        query = self.root/"queries.fa"
        query.write_text(f">q1\n{seq[200:1500]}\n>q2\n{seq[300:1420]}\n")
        cache = IndexCache(self.dir)
        def paf(preset,limit,store):
            with _mapping(shutil.which("minimap2"), self.root, query, 2, 2, 7000,
                          competitive=True,preset=preset,reference=ref,
                          limit=limit,cache=store) as groups:
                return [(name,list(records)) for name,records in groups]
        for preset in ("map-ont","splice"):
            for limit in (20,100):
                expected = paf(preset,limit,None)
                self.assertEqual([r[0] for r in expected],["q1","q2"])
                self.assertEqual(paf(preset,limit,cache),expected)
        self.assertEqual([e["hit"] for e in cache.events],[False,True,False,True])


@unittest.skipUnless(shutil.which("minimap2"),"minimap2 required")
class CachedAnalysis(unittest.TestCase):
    setUp = test_recall.RecallTests.setUp
    read = test_recall.RecallTests.read
    exon = test_recall.RecallTests.exon

    def test_competition_and_directional_umi_do_not_change(self):
        bam = self.root/"a.bam"
        with pysam.AlignmentFile(bam, "wb", header=self.header) as f:
            for i,read in enumerate([self.read(delta=2),self.read(),self.read(),self.read()]):
                read.query_name = str(i)
                if i==3:
                    read.set_tag("UR","AAAAAAAAC"+ "A")
                f.write(read)
        cache = self.root/"cache"
        def run(label):
            out = self.root/label
            args = ["run","--bam",str(bam),"--sample","test","--ref",str(self.fasta),
                    "--gtf",str(self.gtf),"--out-dir",str(out),"--isoform-mode","balanced",
                    "--cell-calling","off","--umi-method","directional","--discover",
                    "--threads", "1" if label == "base" else "2"]
            if label!="base":
                args.extend(["--index-cache",str(cache)])
            with redirect_stdout(io.StringIO()),redirect_stderr(io.StringIO()) as err:
                self.assertEqual(main(args),0,err.getvalue())
            return out
        original = run("base")
        for label in ("build","reuse"):
            run_dir = run(label)
            m = json.loads((run_dir/"manifest.json").read_text())
            events = m["index_cache"]
            self.assertTrue(any("genome-map-ont" in e["kind"] for e in events))
            self.assertTrue(any("transcripts-map-ont" in e["kind"] for e in events))
            if label=="reuse":
                self.assertTrue(all(e["hit"] for e in events))
            for file in original.rglob("*.gz"):
                self.assertEqual(gzip.decompress(file.read_bytes()),
                                 gzip.decompress((run_dir/file.relative_to(original)).read_bytes()))
            for name in ("tagged.bam","qc/summary.json","discovery/candidates.gtf"):
                self.assertEqual((run_dir/name).read_bytes(),(original/name).read_bytes())
