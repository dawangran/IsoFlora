"""Known genomic paths, molecule collisions, conservative ends and per-model support."""
from contextlib import redirect_stdout, redirect_stderr
import csv
import gzip
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import pysam

from isoflora.cli import main


# T shares its left junction with L and its right junction with R.
GTF = {"T": [100, 300, 500], "L": [100, 300, 700], "R": [0, 300, 500]}
LEFT = (100, "100M100N100M")
RIGHT = (300, "100M100N100M")
FULL = (100, "100M100N100M100N100M")
OTHER = (300, "100M300N100M")
A, B = "A"*20, "C"*20
U, V = "T"*10, "G"*10


def rows(root, name="molecules.tsv.gz"):
    with gzip.open(root/name, "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class ConsensusTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.gtf = self.base / "genes.gtf"
        self.gtf.write_text("".join(self.exon("g", tx, i, i + 100) for tx, starts in GTF.items()
                                     for i in starts))

    def exon(self, gene, tx, start, end):
        return (f'chr1\ttest\texon\t{start+1}\t{end}\t.\t-\t.\t'
                f'gene_id "{gene}"; transcript_id "{tx}";\n')

    def invoke(self, records, *args):
        bam = self.base / "sample.bam"
        header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 3000}]}
        with pysam.AlignmentFile(bam, "wb", header=header) as f:
            for i, (path, config) in enumerate(sorted(records, key=lambda p:p[0][0])):
                read = pysam.AlignedSegment(f.header)
                read.query_name = f"read{i}"
                read.reference_id = 0
                read.reference_start, read.cigarstring = path
                read.mapping_quality = config.get("mapq", 60)
                read.is_reverse = bool(i % 2)
                read.set_tag("CB", config.get("cell", A))
                read.set_tag("UR", config.get("umi", U))
                read.set_tag("DB", "c1")
                if config.get("split"):
                    read.set_tag("SA", "chr1,2,+,190M,60,0;")
                f.write(read)
        root = self.base / "result"
        err = io.StringIO()
        with redirect_stdout(io.StringIO()), redirect_stderr(err):
            code = main(["run", "--sample", "demo", "--bam", str(bam), "--gtf", str(self.gtf),
                         "--isoform-mode", "consensus", "--min-genes", "1", "--out-dir", str(root),
                         *args])
        self.assertEqual(code, 0, err.getvalue())
        self.root = root
        self.stats = json.loads((root / "qc/summary.json").read_text())
        return rows(root)

    def test_complementary_reads_are_not_a_complete_observed_chain(self):
        m, = self.invoke([(LEFT, {}), (LEFT, {}), (RIGHT, {})])
        self.assertEqual((m["status"], m["transcript_id"], m["evidence_reads"]), ("joint", "T", "3"))
        self.assertEqual(json.loads(m["junction_runs"]), [[0, 1], [1, 2]])
        p = rows(self.root, "paths.tsv.gz")
        self.assertEqual([json.loads(r["candidates"]) for r in p], [["L","T"],["L","T"],["R","T"]])
        s, = rows(self.root, "qc/path_support.tsv.gz")
        self.assertEqual([s[k] for k in ("raw_umis", "raw_full_chain_umis", "raw_partial_only_umis",
                                        "raw_min_junction_umis", "raw_min_adjacent_pair_umis",
                                        "raw_specific_junction_umis")], ["1","0","1","1","0","0"])
        self.assertEqual(self.stats["consensus"]["filtered"]["joint"], 1)

    def test_ambiguous_replicates_do_not_become_unique(self):
        m, = self.invoke([(LEFT, {})]*5)
        self.assertEqual(m["status"], "ambiguous")
        self.assertEqual(json.loads(m["candidates"]), ["L", "T"])
        self.assertEqual(self.stats["transcript_umis"], 0)
        self.assertFalse(any(r["transcript_id"] for r in rows(self.root, "assignments.tsv.gz")))

    def test_conflict_clears_tx_even_with_majority_and_low_quality_copy(self):
        m, = self.invoke([(FULL, {})]*4 + [(OTHER, {}), (LEFT, {"split":True})])
        self.assertEqual((m["status"], m["evidence_reads"]), ("conflict","5"))
        self.assertEqual(self.stats["conflicting_molecules"], 1)
        self.assertTrue(all(r["tx_conflict"] == "1" for r in rows(self.root, "assignments.tsv.gz")))
        with pysam.AlignmentFile(self.root / "tagged.bam") as bam:
            self.assertTrue(all(r.has_tag("GX") and not r.has_tag("TX") for r in bam))

    def test_unannotated_splice_copy_blocks_call(self):
        m, = self.invoke([(FULL, {}), ((100, "100M101N99M"), {})])
        self.assertEqual(m["status"], "conflict")

    def test_unspliced_fragment_can_veto_but_cannot_choose(self):
        self.gtf.write_text("".join(self.exon("g", tx, a, a+200)
                                    for tx, starts in (("A",[100,400,700]), ("B",[100,400,1000]))
                                    for a in starts))
        mols = self.invoke([((400, "200M100N200M"),{}), ((1000, "190M"),{}),
                            ((100, "200M100N200M"),{"umi":V}), ((1000, "190M"),{"umi":V})])
        self.assertEqual({m["UB"]:m["status"] for m in mols}, {U:"conflict", V:"ambiguous"})
        self.assertEqual(self.stats["transcript_umis"], 0)

    def test_junction_anchor_tolerates_small_indels_but_limits_total_gap(self):
        mols = self.invoke([((300,"80M20D300N100M"),{}), ((300,"100M300N3M4I4M4D89M"),{}),
                            ((300,"93M7=300N4=4X92M"),{"umi":V}),
                            ((300,"100M300N7M1I93M"),{"umi":V})])
        self.assertEqual({m["UB"]:m["status"] for m in mols}, {U:"unsupported", V:"unique"})
        self.assertEqual(self.stats["transcript_status"]["short_exon_anchor"], 2)
        self.assertEqual(self.stats["transcript_status"]["consensus_unique"], 2)

    def test_molecule_scope_and_filtered_support(self):
        mols = self.invoke([(LEFT, {}), (RIGHT, {"cell":B}), (FULL, {"umi":V}), (FULL, {"umi":V})],
                           "--min-umis", "2")
        self.assertEqual(sorted(m["status"] for m in mols), ["ambiguous","ambiguous","unique"])
        self.assertEqual(self.stats["consensus"]["filtered"]["ambiguous"], 1)
        s, = rows(self.root, "qc/path_support.tsv.gz")
        self.assertEqual(s["filtered_full_chain_umis"], "1")
        self.assertEqual(s["filtered_min_adjacent_pair_umis"], "1")

    def test_db_and_directional_apply_before_intersection(self):
        m, = self.invoke([(LEFT, {})]*2 + [(RIGHT, {"cell":B, "umi":U[:-1]+"A"})],
                         "--cell-key", "DB", "--umi-method", "directional")
        self.assertEqual((m["cell"], m["UB"], m["status"]), ("c1",U,"joint"))
        self.assertEqual(self.stats["corrected_reads"], 1)

    def test_guard_overhang_cannot_win_or_be_ignored(self):
        # A second model starts 10 bp later. Its terminal overhang can block T.
        with self.gtf.open("a") as f:
            for pos in (100, 300, 500):
                f.write(self.exon("g", "near", pos + (10 if pos == 100 else 0), pos+100))
        m, = self.invoke([(FULL, {})])
        self.assertEqual(m["status"], "ambiguous")
        p, = rows(self.root, "paths.tsv.gz")
        self.assertEqual(json.loads(p["exact_candidates"]), ["T"])
        self.assertEqual(json.loads(p["candidates"]), ["T", "near"])

    def test_single_exon_competes_with_containing_exon(self):
        self.gtf.write_text(self.exon("g","mono",100,300) + self.exon("g","multi",90,310)
                            + self.exon("g","multi",400,600))
        m, = self.invoke([((100, "200M"), {})])
        self.assertEqual(m["status"], "ambiguous")
        self.assertEqual(json.loads(m["candidates"]), ["mono", "multi"])

    def test_single_exon_boundary_and_gene_isolation(self):
        self.gtf.write_text(self.exon("g","mono",100,300) + self.exon("h","other",700,900))
        mols = self.invoke([((100, "180M"),{}), ((700,"179M"),{})])
        self.assertEqual({m["gene_id"]:m["status"] for m in mols}, {"g":"unique","h":"unsupported"})
        s, = rows(self.root, "qc/path_support.tsv.gz")
        self.assertEqual(s["raw_full_chain_umis"], "")
        self.assertEqual(self.stats["gene_umis"], 2)

    def test_no_gene_no_consensus_even_with_unique_splice_chain(self):
        with self.gtf.open("a") as f:
            f.write(self.exon("overlap", "z", 50, 650))
        self.assertEqual(self.invoke([(FULL, {})]), [])
        self.assertEqual(self.stats["gene_umis"], 0)
        self.assertEqual(self.stats["transcript_umis"], 0)

    def test_exclusions_and_informative_reads_only(self):
        m, = self.invoke([(FULL, {}), (FULL, {"split":True}), (FULL, {"mapq":0}),
                           (FULL, {"mapq":255}), ((100,"7H100M100N100M"),{}),
                           ((100,"100M100N100M200S"),{}), ((100,"100M100N7M100N100M"),{}),
                           ((100,"50M100I"),{})], "--min-mapq", "0")
        self.assertEqual(m["status"], "unique")
        self.assertEqual(m["evidence_reads"], "1")
        self.assertEqual(sum(bool(r["transcript_id"]) for r in rows(self.root, "assignments.tsv.gz")), 1)
        reasons = [r["reason"] for r in rows(self.root, "paths.tsv.gz")]
        self.assertEqual(reasons.count("uncertain_mapq"), 2)
        self.assertTrue({"split_genomic", "hard_clipped", "short_exon_anchor",
                         "low_query_coverage", "short_alignment"} <= set(reasons))

    def test_partial_unique_junction_on_reverse_strand(self):
        m, = self.invoke([(OTHER, {})])
        self.assertEqual((m["status"], m["transcript_id"]), ("unique", "L"))
        s, = rows(self.root, "qc/path_support.tsv.gz")
        self.assertEqual(s["raw_specific_junction_umis"], "1")
        self.assertEqual(s["raw_min_junction_umis"], "0")
        self.assertEqual(s["raw_partial_only_umis"], "1")


if __name__ == "__main__":
    unittest.main()
