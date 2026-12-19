"""Full-path estimates retain competing models, query boundaries and the original matrix."""
import io
from contextlib import redirect_stderr, redirect_stdout
import shutil
import unittest

import pysam

import test_projection
import test_splice
from isoflora import sensitivity, splice, recall
from isoflora.cli import main
from isoflora.consensus import ReferencePaths


class AlignmentReview(unittest.TestCase):
    setUp = test_projection.ProjectionTests.setUp
    setup_ref = test_splice.LocalSequenceTests.setup_ref
    read = test_splice.LocalSequenceTests.read
    shifted = test_projection.ProjectionTests.shifted
    outer = test_projection.ProjectionTests.outer
    annotation = test_projection.ProjectionTests.annotation

    def clipped(self):
        return self.read("200M300N200M800N200M300N200M400S", self.x + [(3000, 3400)], 0)

    def option(self, read, reason="low_query_coverage", status="quality"):
        with pysam.FastaFile(str(self.fa)) as genome:
            return sensitivity.extend(read, "g", reason, ReferencePaths(self.annotation(), genome), status)

    def test_full_chain_and_other_cells(self):
        for minus in (False, True):
            self.setup_ref(minus=minus, micro=False)
            p = self.option(self.clipped())
            self.assertEqual((p.kind, p.clean, p.start, p.stop), ("clipped", 3, 0, 800))
            self.assertEqual(sensitivity.select([(p, 20)], 1), "insufficient_groups")
            self.assertEqual(sensitivity.select([(p, 20)], 2), "sensitive")
            self.assertEqual(sensitivity.select([(p, 9), (None, None)], 5), "missing_copy")
            self.assertEqual(sensitivity.select([(p, 9), (p._replace(tx="alt"), 9)], 5), "copy_conflict")

    def test_rival_models_and_partial_placements(self):
        model = self.gtf.read_text()
        alt = model.replace('"tx"', '"alt"')
        for rival in (alt, alt.replace('"g"', '"other"').replace('\t+\t','\t-\t'),
                      alt + alt.splitlines(True)[0].replace('\t101\t300\t', '\t2801\t3000\t')):
            self.gtf.write_text(model + rival)
            self.assertIsNone(self.option(self.clipped()))
        self.gtf.write_text(rival)
        self.assertIsNone(self.option(self.clipped()))

    def test_clipping_veto(self):
        for key, val in [('SA','chr,30,+,10M,60,0;'),('NM',81),('NM',None)]:
            r = self.clipped()
            r.set_tag(key, val)
            self.assertIsNone(self.option(r))
        for field, val in [('mapping_quality',29),('is_qcfail',True),('is_supplementary',True),
                           ('cigarstring','400S200M300N200M800N200M300N200M5H'),
                           ('cigarstring','200S200M300N200M800N200M300N200M200S')]:
            r = self.clipped()
            setattr(r, field, val)
            self.assertIsNone(self.option(r))

    def test_remap_checks_both_query_ends_and_all_hits(self):
        good = "v1 1200 0 800 + t0 800 0 800 795 800 60 AS:i:1560 tp:A:P".split()
        shifted = "v1 1200 26 826 + t0 800 0 800 795 800 60 AS:i:1560 tp:A:P".split()
        split = "v1 1200 800 1200 + t1 800 0 400 390 400 60 AS:i:730 tp:A:P".split()
        targets = {"t0":("tx",800), "t1":("other",800)}
        def evaluate(items):
            hits, size = splice._remap(iter(items), targets, 1200, (0,800))
            return sensitivity.rank(self.option(self.clipped()), hits, size, {"tx":"g", "other":"h"}, True)
        self.assertEqual(evaluate([good]), "passed")
        self.assertEqual(evaluate([shifted]), "query_interval")
        self.assertEqual(evaluate([good,split]), "split")
        self.assertEqual(evaluate([good,good[:-2]+["AS:i:1553","tp:A:S"]]), "close_rival")
        self.assertEqual(splice._remap(iter([good]), targets, 1200, None)[1],1200)

    def test_single_weak_anchor_and_outer_edge(self):
        r = self.read("200M300N200M14I800N200M300N200M", self.spans, 14)
        p = self.option(r,"short_exon_anchor")
        self.assertEqual((p.kind,p.clean),("intact",2))
        self.assertIsNone(self.option(self.outer(51),"incompatible_path"))
        self.assertEqual(self.option(self.outer(25),"incompatible_path").kind,"outer")
        self.assertIsNone(self.option(self.outer(25),"low_query_coverage"))

    def test_context_requires_an_isolated_known_site_and_unique_path(self):
        data = self.gtf.read_text()
        r = self.shifted(d=3)
        def test():
            return self.option(r,"incompatible_path","no_unique_path")
        self.assertIsNone(test())
        middle = ''.join(data.splitlines(True)[1:3]).replace('"tx"','"other"')
        middle = middle.replace('\t800\t','\t803\t').replace('\t1601\t','\t1604\t')
        self.gtf.write_text(data + middle)
        p = test()
        self.assertEqual((p.kind,p.junction,p.clean),("context",1,2))
        self.assertEqual(sensitivity.select([(p,20)],2),"sensitive")
        self.gtf.write_text(data + middle + data.replace('"tx"','"rival"'))
        self.assertIsNone(test())

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_full_query_validation_and_competing_tail(self):
        # Pure sequencing noise can be unaligned. A real off-locus tail must veto.
        import random
        for competitor in (False, True):
            bam = self.root/"a.bam"
            with pysam.AlignmentFile(bam,"wb",header=self.header) as f:
                for cell in "ACT":
                    r = self.clipped() if cell=="A" else self.shifted(d=0)
                    if cell=="A" and not competitor:
                        r.query_sequence = r.query_sequence[:800]+''.join(random.Random(213).choices('ACGT',k=400))
                    r.query_name = cell
                    r.set_tag('CB',cell*20)
                    f.write(r)
            out = self.root/str(competitor)
            args = ["run","--sample","A","--bam",str(bam),"--gtf",str(self.gtf),"--ref",str(self.fa),
                    "--min-genes","1","--isoform-mode","sensitive","--out-dir",str(out)]
            with redirect_stderr(io.StringIO()) as err, redirect_stdout(io.StringIO()):
                self.assertEqual(main(args),0,err.getvalue())
            self.assertEqual([v['transcript_id'] for v in test_splice.records(out,"molecules") if v['cell']=='A'*20],[''])
            added = test_splice.records(out,"sensitivity_additions")
            self.assertEqual([(x['kind'],x['tier']) for x in added], [] if competitor else [('clipped','sensitive')])
