"""Check optimized kernels against the original exhaustive definitions."""
from itertools import product
import os
from pathlib import Path
import random
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from isoflora import index_cache
from isoflora.features import Annotation
from isoflora.index_cache import IndexCache
from isoflora.rescue import _distance


def distance(a, b):
    previous = list(range(len(b) + 1))
    for i, base in enumerate(a, 1):
        row = [i]
        for j, ref in enumerate(b, 1):
            row.append(min(row[-1]+1, previous[j]+1, previous[j-1]+(base != ref)))
        previous = row
    return previous[-1]


class DistanceTests(unittest.TestCase):
    def test_all_short_strings(self):
        words = ["".join(x) for n in range(6) for x in product("AC", repeat=n)]
        for a, b in product(words, repeat=2):
            self.assertEqual(_distance(a, b), distance(a, b), (a, b))

    def test_windows_and_word_boundaries(self):
        rng = random.Random(1907)
        for n in [1, 32, 40, 48, 63, 64, 65, 100, 128, 129, 213]:
            for _ in range(8):
                a = "".join(rng.choices("ACGTN", k=n))
                b = "".join(rng.choices("ACGTN", k=rng.randrange(n+20)))
                self.assertEqual(_distance(a, b), distance(a, b))
                self.assertEqual(_distance(b, a), distance(a, b))


class SearchTests(unittest.TestCase):
    def test_order_boundaries_and_both_strands(self):
        with TemporaryDirectory() as tmp:
            gtf = Path(tmp)/"pairs.gtf"
            with gtf.open("w") as out:
                for i, (x, y) in enumerate([(100, 300), (102, 298), (91, 309), (100, 300),
                                             (111, 300), (100, 289), (110, 310), (90, 290)]):
                    for lo, hi in [(51, x), (y+1, 400), (601+i, 900)]:
                        strand = "+-"[i % 2]
                        out.write(f'c\t.\texon\t{lo}\t{hi}\t.\t{strand}\t.\tgene_id g{i}; transcript_id t{i};\n')
            ann = Annotation(gtf, {"c": 1000})
        for chrom in ["c", "missing"]:
            for chain in [[(100, 300)], [(100, 300), (400, 600)],
                          [(100, 300), (400, 601)], [(400, 604)], [(400, 602), (980, 999)]]:
                for radius in [0, 2, 6, 10, 12]:
                    expected = []
                    for (name, a, b), placements in sorted(ann._junctions.items()):
                        if name != chrom:
                            continue
                        for tx, offset in placements:
                            xs = ann.transcript_exons[tx]
                            if offset + len(chain) < len(xs) and all(
                                    abs(left-xs[j][1]) <= radius and abs(right-xs[j+1][0]) <= radius
                                    for j, (left, right) in enumerate(chain, offset)):
                                expected.append((tx, offset))
                    self.assertEqual(list(ann.near_chain_matches(chrom, chain, radius)), expected)
                    if not radius:
                        self.assertEqual(list(ann.chain_matches(chrom, chain)), expected)


class PrecheckTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        self.exe, self.ref = root/"mapper", root/"genome"
        self.exe.write_bytes(b"binary")
        self.ref.write_bytes(b"reference")
        self.folder = root/"indexes"
        builder = IndexCache(self.folder)
        with builder.mapping(self.exe, self.ref, "splice", 1000000, True) as args:
            Path(args[1]).write_bytes(b"payload")
        self.data, = self.folder.glob("*/reference.mmi")
        self.cache = IndexCache(self.folder)

    def check(self):
        with self.cache.precheck_genome(self.exe, self.ref, 100) as request:
            request("splice")
            request("splice")

    def use(self):
        with self.cache.mapping(self.exe, self.ref, "splice", 1000000, True) as args:
            self.assertEqual(args, [str(self.data.resolve())])

    def test_one_digest_per_file(self):
        with patch.object(index_cache, "_digest", wraps=index_cache._digest) as digest:
            self.check()
            self.use()
            self.assertEqual(digest.call_count, 3)
        self.assertEqual(len(self.cache.events), 1)
        self.assertTrue(self.cache.events[0]["hit"])

    def test_invalid_before_precheck(self):
        self.data.write_bytes(b"damaged")
        with self.assertRaisesRegex(ValueError, "Invalid index"):
            self.check()

    def test_replacement_after_precheck(self):
        self.check()
        replacement = self.data.with_suffix(".new")
        replacement.write_bytes(b"damaged")
        os.replace(replacement, self.data)
        with self.assertRaisesRegex(ValueError, "Invalid index"):
            self.use()

    def test_no_query_or_miss_does_not_build(self):
        with patch.object(index_cache, "_digest", wraps=index_cache._digest) as digest:
            with self.cache.precheck_genome(self.exe, self.ref, 100):
                pass
            self.assertFalse(digest.called)
        with self.cache.precheck_genome(self.exe, self.ref, 100) as request:
            request("map-ont")
        self.assertEqual(len(list(self.folder.iterdir())), 1)
        self.assertFalse(self.cache.events)
