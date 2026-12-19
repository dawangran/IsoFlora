"""Synthetic primary alignments for strand, molecule and cross-group checks."""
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
from isoflora.consensus import Evidence, ReferencePaths, decide
from isoflora.ends import observe_end
from isoflora.features import Annotation


FULL = "100M100N100M100N250M"
SHIFT = "95M5I105N100M100N250M"
OVER = "100M100N100M100N275M"
EXONS = [(100,200), (300,400), (500,750)]


def ledger(root, name="end_evidence"):
    with gzip.open(root/(name+".tsv.gz"), "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class EndTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.header = pysam.AlignmentHeader.from_dict(
            {"HD":{"SO":"coordinate"}, "SQ":[{"SN":"chr1", "LN":1200}]})
        self.gtf = self.root/"genes.gtf"
        self.gtf.write_text(self.exons("g","t",EXONS))
        self.ref = self.root/"ref.fa"
        s = list("CGAT"*300)
        for p, motif in ((200,"GT"),(298,"AG"),(400,"GT"),(498,"AG")):
            s[p:p+2] = motif
        self.seq = "".join(s)
        self.query = "".join(self.seq[a:b] for a,b in EXONS)
        self.ref.write_text(">chr1\n"+self.seq+"\n")
        pysam.faidx(str(self.ref))
        self.genome = pysam.FastaFile(str(self.ref))
        self.addCleanup(self.genome.close)

    def exons(self, gene, tx, spans, strand="+"):
        return "".join(f'chr1\ttest\texon\t{a+1}\t{b}\t.\t{strand}\t.\tgene_id "{gene}"; transcript_id "{tx}";\n'
                       for a,b in spans)

    def read(self, cb="A", cigar=FULL, seq=None, *, umi="C", start=100):
        r = pysam.AlignedSegment(self.header)
        r.reference_id, r.reference_start, r.mapping_quality = 0,start,60
        r.query_name = "test"
        r.cigarstring = cigar
        r.query_sequence = seq if seq is not None else self.query
        self.assertEqual(r.infer_query_length(), r.query_length)
        r.set_tag("CB", cb*20)
        r.set_tag("UR", umi*10)
        return r

    def tail(self, cb, pos, umi="C"):
        return self.read(cb, f"100M100N100M100N{pos-500}M16S",
                         self.query[:pos-300]+"A"*16, umi=umi)

    def run_case(self, reads, *flags, name="out", success=True, mode="consensus"):
        bam = self.root/(name+".bam")
        root = self.root/name
        with pysam.AlignmentFile(bam,"wb",header=self.header) as f:
            for i, r in enumerate(sorted(reads, key=lambda r:r.reference_start)):
                r.query_name = str(i)
                f.write(r)
        with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()) as err:
            rc = main(["run", "--isoform-mode", mode, "--sample", "test", "--min-genes", "1",
                       "--gtf", str(self.gtf), "--bam", str(bam), "--out-dir", str(root), *flags])
        self.assertEqual(rc, 0 if success else 1, err.getvalue())
        return root

    def supported(self, reads, name="out"):
        return self.run_case(reads, "--consensus-rescue", "--ref", str(self.ref),
                             "--supported-rescue", name=name)

    def paths(self):
        return ReferencePaths(Annotation(self.gtf,{"chr1":1200}), self.genome, supported_rescue="all")

    def test_cross_group_terminal_requires_explicit_all(self):
        records = [self.read("A",OVER,self.query+self.seq[750:775]),self.read("C"),self.read("T")]
        for name, extra, expected in (("default",[],2),("junction",["junction"],2),("all",["all"],3)):
            root = self.run_case(records,"--consensus-rescue","--ref",str(self.ref),
                                 "--supported-rescue",*extra,name=name)
            self.assertEqual(len(ledger(root)),expected)
            self.assertEqual(len(ledger(root,"rescues")),expected-2)

    def test_orientation_and_clip_window(self):
        for minus in (True, False):
            r = self.read(cigar="20S"+FULL+"20S", seq="T"*16+"GGGG"+self.query+"CCCC"+"A"*16)
            r.is_reverse = minus
            for strand, pos in (("-",101),("+",750)):
                e = observe_end(r, strand, self.genome)
                self.assertEqual((e.position,e.offset,e.matches,e.context), (pos,4,16,"clear"))
            self.assertIsNone(observe_end(r,"."))
        for tail, expected in (("A"*12+"C"*4,True), ("A"*11+"C"*5,False),
                               ("A"*15,False), ("C"*10+"A"*16,False), ("N"+"A"*15,False)):
            r = self.read(cigar=FULL+str(len(tail))+"S", seq=self.query+tail)
            self.assertEqual(observe_end(r,"+").signal,expected)
        r.query_sequence = None
        self.assertFalse(observe_end(r,"+").signal)

    def test_end_audit_is_nonmutating_and_counts_once(self):
        reads = [self.read(),self.tail("A",650),self.tail("A",650),self.tail("C",655),
                 self.tail("G",725),self.tail("T",700),self.read("A",umi="T")]
        before = self.run_case(reads, name="before")
        after = self.run_case(reads, "--end-audit")
        for name in ("assignments","molecules","paths","rescues"):
            self.assertEqual(ledger(before,name),ledger(after,name))
        self.assertFalse((before/"end_evidence.tsv.gz").exists())
        stats = json.loads((after/"qc/summary.json").read_text())["end_audit"]["filtered"]
        self.assertEqual([stats[k] for k in ("total","distant","near","intermediate","no_signal")],
                         [5,2,1,1,1])
        self.assertEqual(len(ledger(after)),5)
        self.assertEqual(len(ledger(after,"qc/end_clusters")),2)
        self.assertEqual(ledger(after,"qc/end_clusters")[0]["groups"],"2")
        self.assertIn("end_evidence.tsv.gz",(after/"report.html").read_text())

    def test_rich_downstream_and_discordant_reads(self):
        seq = self.seq[:650]+"A"*20+self.seq[670:]
        self.ref.write_text(">chr1\n"+seq+"\n")
        root = self.supported([self.tail("A",650),self.tail("C",605),self.tail("C",745)])
        self.assertEqual({r["status"] for r in ledger(root)},{"priming_risk","discordant"})
        self.assertFalse(ledger(root,"qc/end_clusters"))

    def test_unknown_gene_strand(self):
        self.gtf.write_text(self.exons("g","t",EXONS,"."))
        root = self.run_case([self.tail("A",650)],"--end-audit")
        row, = ledger(root)
        self.assertEqual((row["status"],row["observed_3p"]),("unknown_strand",""))

    def test_minus_strand_one_based_and_filtered_clustering(self):
        self.gtf.write_text(self.exons("g","t",EXONS,"-"))
        reads = [self.read(c, "16S40M100N100M100N250M", "T"*16+self.query[60:],
                           start=160,umi=u) for c,u in [("A","T"),("C","T"),("A","C")]]
        root = self.run_case(reads,"--end-audit","--min-umis","2")
        for row in ledger(root):
            self.assertEqual((row["annotated_3p"],row["observed_3p"],row["distance_bp"]),
                             ("101","161","60"))
        cluster, = ledger(root,"qc/end_clusters")
        self.assertEqual((cluster["layer"],cluster["groups"],cluster["umis"]),("raw","2","3"))

    def test_group_support_requires_independent_cells_and_direct_calls(self):
        reads = [self.read("A",SHIFT), self.read("A",umi="G"),
                 self.read("C"),self.read("C",umi="T"),self.read("G",SHIFT)]
        root = self.supported(reads)
        calls = {r["cell"][0]:r for r in ledger(root,"rescues")}
        self.assertEqual((calls["A"]["accepted"],calls["A"]["other_groups"]),("0","1"))
        self.assertEqual((calls["G"]["accepted"],calls["G"]["other_groups"]),("1","2"))
        self.assertEqual(calls["G"]["kind"],"supported_junction")
        m, = [r for r in ledger(root,"molecules") if r["cell"].startswith("G")]
        self.assertEqual(m["junction_runs"],"[[1,2]]")
        rec, = [r for r in ledger(root) if r["cell"].startswith("G")]
        self.assertEqual(rec["full_exact_chain"],"0")

    def test_order_independent_no_chaining_or_conflict_override(self):
        shifted = self.read("A",SHIFT)
        root = self.supported([shifted, self.read("C"),self.read("T")])
        self.assertEqual(ledger(root,"rescues")[0]["accepted"],"1")
        for name, extra in [("one",[self.read("T",SHIFT)]),
                            ("conflict",[self.read("T"),self.read("A")]),
                            ("tail",[self.tail("T",630)]),
                            ("partial",[self.read("T","100M100N100M",self.query[:200])])]:
            root = self.supported([shifted,self.read("C"),*extra], name)
            self.assertFalse(any(r["accepted"]=="1" for r in ledger(root,"rescues")))

    def test_overhang_and_guarded_shift(self):
        p = self.paths()
        for extra,kind in ((10,"terminal"),(11,"supported_terminal"),(25,"supported_terminal"),(26,None)):
            obs = p.observe(self.read(cigar=f"100M100N100M100N{250+extra}M",
                                      seq=self.query+"A"*extra),"g")
            self.assertEqual(obs.rescue and obs.rescue.kind,kind)
        both = self.read(cigar="111M100N100M100N251M",start=89,seq="G"*11+self.query+"A")
        self.assertIsNone(p.observe(both,"g").rescue)
        r = self.read(cigar=SHIFT)
        e = p.observe(r,"g")
        self.assertEqual(e,Evidence.decode(e.encode()))
        self.assertEqual(decide([e])[0],"unsupported")
        self.assertEqual((e.rescue.observed_edits,e.rescue.model_edits),(5,0))
        r.set_tag("SA","chr1,2,+,190M,60,0;")
        self.assertIsNone(p.observe(r,"g").rescue)
        raw = self.read(cigar="95M105N100M100N250M",seq=self.query[:95]+self.query[100:])
        self.assertIsNone(p.observe(raw,"g").rescue)
        distant = self.read(cigar="95M5I105N100M100N150M16S",seq=self.query[:350]+"A"*16)
        self.assertIsNone(p.observe(distant,"g").rescue)

    def test_competing_models_and_previously_annotated_site(self):
        for spans in ([(100,201),*EXONS[1:]], [(10,70),(100,198),*EXONS[1:]],
                      [(100,195),(300,350)]):
            self.gtf.write_text(self.exons("g","t",EXONS)+self.exons("other","b",spans,"-"))
            self.assertIsNone(self.paths().observe(self.read(cigar=SHIFT),"g").rescue)

    def test_cli_rejects_incompatible_modes(self):
        self.run_case([], "--end-audit", mode="strict",success=False)
        self.run_case([], "--supported-rescue",success=False)
