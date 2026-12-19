"""Multi-gene disambiguation without forcing a unique isoform."""
from contextlib import redirect_stderr, redirect_stdout
import csv
import gzip
import io
import json
from pathlib import Path
import tempfile
import unittest

import pysam
from isoflora.cli import main
from isoflora.consensus import ReferencePaths, decide
from isoflora.features import Annotation

A = [(100,200),(300,400),(500,600)]
B = [(100,200),(300,400),(700,800)]
FULL = "100M100N100M100N100M"
HEADER = pysam.AlignmentHeader.from_references(["chr1"], [1500])


def read(cigar=FULL, start=100, mq=60, split=False):
    r = pysam.AlignedSegment(HEADER)
    r.reference_id = 0
    r.reference_start = start
    r.mapping_quality = mq
    r.cigarstring = cigar
    r.query_name = "rd"
    r.set_tag("CB", "A"*20)
    r.set_tag("UR", "G"*10)
    if split:
        r.set_tag("SA", "chr1,1050,+,180M,60,0;")
    return r


def table(root, name):
    with gzip.open(root / (name + ".tsv.gz"), "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class GeneOverlapTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.gtf = self.root / "annotation.gtf"
        self.ref([("g","A",A), ("h","B",B)])

    def ref(self, models):
        self.gtf.write_text("".join(
            f'chr1\ttest\texon\t{x+1}\t{y}\t.\t{strand}\t.\tgene_id "{g}"; transcript_id "{tx}";\n'
            for g, tx, exons in models for strand in ["-" if g=="h" else "+"] for x,y in exons))
        self.ann = Annotation(self.gtf, {"chr1":1500})
        self.paths = ReferencePaths(self.ann)

    def inspect(self, r):
        self.assertEqual(self.ann.assign(r, min_mapq=0).gene_status, "multi_gene")
        return self.paths.resolve_overlap(r)

    def test_unique_full_and_partial_on_either_strand(self):
        for r, g in [(read(),"g"), (read("100M100N100M300N100M"),"h"),
                     (read("100M100N100M",300),"g")]:
            for rev in (True, False):
                r.is_reverse = rev
                eligible, genes, reason, e = self.inspect(r)
                self.assertEqual((eligible, genes, reason), (["g","h"],[g],"resolved"))
                self.assertEqual(decide([e])[1], "A" if g=="g" else "B")

    def test_chain_must_discriminate_before_ends_or_strand(self):
        for r, reason in [(read("100M100N100M"),"shared_chain"),
                          (read("100M100N100M101N99M"),"no_chain"),
                          (read("100M100N100M100N101M"),"outside_exons")]:
            self.assertEqual(self.inspect(r)[2:], (reason, None))
        self.ref([("g","A",A), ("h","B",B), ("k","C",[(195,200),(300,400),(500,505)])])
        self.assertEqual(self.inspect(read())[:3], (["g","h"],["g","k"],"shared_chain"))

    def test_unspliced_cannot_resolve(self):
        self.ref([("g","A",[(100,350)]), ("h","B",[(100,450)])])
        self.assertEqual(self.inspect(read("200M"))[2:], ("unspliced", None))

    def test_quality_filters(self):
        for r in (read(mq=19), read(mq=255), read(split=True), read("1H"+FULL),
                  read(FULL+"130S"), read("100M100N100M100N7M"), read("65M100N100M100N100M",135,0)):
            self.assertIsNone(self.inspect(r)[3])

    def test_unique_gene_multiple_transcripts(self):
        self.ref([("g","A",A), ("g","A2",[(95,200),*A[1:]]), ("h","B",B)])
        _, genes, why, e = self.inspect(read())
        self.assertEqual((genes,why), (["g"],"resolved"))
        self.assertEqual(decide([e]), ("ambiguous",None,["A","A2"]))

    def invoke(self, reads, name, *args, mode="consensus"):
        bam = self.root / (name+".bam")
        with pysam.AlignmentFile(bam,"wb",header=HEADER) as f:
            for i, r in enumerate(reads):
                r.query_name = "read"+str(i)
                f.write(r)
        root = self.root/name
        with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
            result = main(["run","--sample","demo","--bam",str(bam),"--gtf",str(self.gtf),
                           "--out-dir",str(root),"--min-genes","1","--isoform-mode",mode,*args])
        return result, root

    def test_cli_opt_in_and_original_multi_gene_provenance(self):
        self.assertNotEqual(self.invoke([read()], "strict","--resolve-overlapping-genes", mode="strict")[0],0)
        self.ref([("g","A",A), ("h","B",B), ("s","S",[(1000,1200)])])
        entries = [read(),read("100M100N100M"),read("200M",1000)]
        code, old = self.invoke(entries, "original")
        self.assertEqual(code, 0)
        self.assertFalse((old/"gene_overlaps.tsv.gz").exists())
        self.assertEqual([r["gene_id"] for r in table(old,"assignments")], ["","","s"])
        code, new = self.invoke(entries, "new","--resolve-overlapping-genes")
        self.assertEqual(code, 0)
        self.assertEqual([r["gene_id"] for r in table(new,"assignments")], ["g","","s"])
        self.assertEqual([r["reason"] for r in table(new,"gene_overlaps")],["resolved","shared_chain"])
        self.assertEqual(json.loads((new/"qc/summary.json").read_text())["overlap_resolution"],
                         {"resolved":1, "shared_chain":1})
        self.assertIn("gene_overlaps.tsv.gz", (new/"report.html").read_text())
        with pysam.AlignmentFile(new/"tagged.bam") as f:
            one, two, _ = f
            self.assertEqual((one.get_tag("GX"),one.get_tag("UB"),one.get_tag("TX")), ("g","G"*10,"A"))
            self.assertFalse(two.has_tag("GX") or two.has_tag("TX"))

    def test_repeated_evidence_deduplicates_and_conflicting_copy_vetoes(self):
        self.ref([("g","A",A), ("g","B",B), ("h","whole",[(100,800)])])
        code, root = self.invoke([read(),read(),read("100M100N100M300N100M")],
                                 "conflict","--resolve-overlapping-genes")
        self.assertEqual(code, 0)
        m, = table(root,"molecules")
        self.assertEqual((m["status"],m["transcript_id"]), ("conflict",""))
        self.assertTrue(all(a["tx_conflict"]=="1" for a in table(root,"assignments")))

    def test_directional_correction_uses_resolved_gene(self):
        x = read()
        x.set_tag("UR", "G"*9+"A")
        code, root = self.invoke([read(),read(),x],"dedup","--resolve-overlapping-genes",
                                 "--umi-method","directional")
        self.assertEqual(code, 0)
        m, = table(root,"molecules")
        self.assertEqual((m["UB"],m["reads"],m["transcript_id"]), ("G"*10,"3","A"))
        self.assertEqual(table(root,"gene_overlaps")[-1]["UR"], "G"*9+"A")
