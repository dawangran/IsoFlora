"""Equivalence tests for exon bins, edit distance and sparse exports."""
from collections import defaultdict
import gzip
from pathlib import Path
import random
from tempfile import TemporaryDirectory
import unittest
import numpy as np
from scipy.sparse import csr_matrix

from isoflora.features import Annotation, _BIN
from isoflora.matrix import _mex, _filtered_mex
from isoflora.mex import read_mex
from isoflora.rescue import _distance


class FastPaths(unittest.TestCase):
    def test_revisited_and_cross_bin_exons(self):
        rng = random.Random(479)
        ann = Annotation.__new__(Annotation)
        ann._bins = defaultdict(list)
        for i in range(6):
            for gene in "cab":
                lo = rng.randrange(_BIN)
                hi = rng.randrange(lo+1, _BIN+1)
                ann._bins["chr", i].append((i*_BIN+lo,i*_BIN+hi,gene))
        for _ in range(250):
            blocks = [(0, _BIN), (_BIN, _BIN+2), (4*_BIN-5, 5*_BIN+81)]
            for _ in range(20):
                a = rng.randrange(8*_BIN)
                blocks.append((a, a+rng.randrange(2*_BIN)))
            expected = defaultdict(int)
            for start, end in blocks:
                for i in range(start//_BIN, (end-1)//_BIN+1):
                    for lo, hi, gene in ann._bins.get(("chr", i), ()):
                        if hi > start and lo < end:
                            expected[gene] += min(hi,end)-max(lo,start)
            got, span = ann.gene_overlaps("chr", blocks)
            self.assertEqual(list(got.items()),list(expected.items()))
            self.assertEqual(span, sum(b-a for a,b in blocks))

    def test_edit_distance_shared_ends(self):
        rng = random.Random(317)
        for _ in range(140):
            pre, x, y, post = ("".join(rng.choices("ACGTN",k=rng.randrange(20))) for _ in range(4))
            a, b = pre+x+post, pre+y+post
            row = list(range(len(b)+1))
            for i, base in enumerate(a,1):
                new = [i]
                for j, target in enumerate(b,1):
                    new.append(min(row[j]+1, new[-1]+1, row[j-1]+(base!=target)))
                row = new
            self.assertEqual(_distance(a,b),row[-1])

    def test_mex_reorder_subset_and_byte_copy(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        labels = [("t","g|t")]
        cells = ["A","B","C"]
        data = csr_matrix([[2,0,7]])
        for i, take in enumerate(([0,1,2], [2,0,1], [1,2], [])):
            base = Path(tmp.name)/str(i)
            raw, filtered = (base/layer/"tx" for layer in ("raw","filtered"))
            _mex(raw, data, labels, cells, "Transcript")
            keep = [cells[k] for k in take]
            got = _filtered_mex(base, "tx", data, labels, cells, keep, take)
            self.assertEqual(got.toarray().tolist(),data[:,take].toarray().tolist())
            reread, names, barcodes = read_mex(filtered, "Transcript")
            self.assertEqual((names,barcodes), (labels,keep))
            self.assertEqual(reread.toarray().tolist(),got.toarray().tolist())
            if i == 0:
                for p in raw.iterdir():
                    self.assertFalse(p.samefile(filtered/p.name))
                    self.assertEqual(p.read_bytes(),(filtered/p.name).read_bytes())

    def test_mex_preserves_sparse_order_and_numeric_text_across_chunks(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        for dtype in (np.int64,np.float32,np.float64):
            n = 9000
            data = csr_matrix(np.array([np.arange(1,n+1)/3], dtype=dtype))
            root = Path(tmp.name)/dtype.__name__
            _mex(root,data,[("t","g|t")],[str(i) for i in range(n)],"Transcript")
            with gzip.open(root/"matrix.mtx.gz","rt") as f:
                expected = [f"1 {j+1} {v}\n" for j,v in zip(data.indices.tolist(),data.data)]
                self.assertEqual(list(f)[2:],expected)
