"""Attach reference transcript IDs using evidence from sample-model alignments."""
from collections import Counter
from contextlib import contextmanager, nullcontext
import csv
from dataclasses import dataclass
import gzip
from itertools import groupby
from pathlib import Path
import shlex
import shutil
import subprocess
import time

import pysam

from .features import Assignment, _alignment
from .models import Model, link_models


_LIMIT = 20


@dataclass(frozen=True, slots=True)
class Hit:
    model: Model
    score: int
    qspan: int
    qlen: int
    tspan: int
    strand: str
    mapq: int
    primary: bool

    @property
    def rank(self):
        return self.score, self.qspan

    @property
    def query_coverage(self):
        return self.qspan / self.qlen

    @property
    def model_coverage(self):
        return self.tspan / self.model.length


def _parse(rows, models, length):
    """Validate a complete PAF group, including the explicit no-hit record."""
    hits = []
    missed = False
    for r in rows:
        if len(r) < 12 or int(r[1]) != length:
            raise ValueError("Unexpected query length or truncated minimap2 PAF")
        if r[5] == "*":
            if missed or hits:
                raise ValueError("Inconsistent unmapped PAF records")
            missed = True
            continue
        if missed or r[5] not in models:
            raise ValueError(f"Unexpected minimap2 target: {r[5]}")
        model = models[r[5]]
        tags = {s[:4]: s[5:] for s in r[12:] if len(s) > 5 and s[4] == ":"}
        if (int(r[6]) != model.length or r[4] not in ("+", "-")
                or not 0 <= int(r[2]) < int(r[3]) <= length
                or not 0 <= int(r[7]) < int(r[8]) <= model.length
                or "AS:i" not in tags or tags.get("tp:A") not in ("P", "S", "I", "i")):
            raise ValueError("Invalid model length, coordinates or tags in minimap2 PAF")
        hits.append(Hit(model, int(tags["AS:i"]), int(r[3])-int(r[2]), length,
                        int(r[8])-int(r[7]), r[4], int(r[11]), tags["tp:A"] == "P"))
    # An exact alignment tie stays a tie even if one transcript is shorter.
    hits.sort(key=lambda h: (-h.score, -h.qspan, -h.model_coverage, h.model.model_id))
    return hits


def decide(read, original, hits, min_query, min_model):
    """Never promote a runner-up when the strongest alignment is unusable."""
    if not hits:
        return None, "no_model_hit"
    if not original.gene:
        return None, "no_genome_gene"
    if sum(h.primary for h in hits) != 1:
        return None, "split_alignment"
    if len(hits) > _LIMIT:
        return None, "candidate_limit"
    top = hits[0]
    tied = [h for h in hits if h.rank == top.rank]
    tx = top.model.transcript
    if len(tied) > 1 and (tx is None or any(h.model.transcript != tx for h in tied)):
        return None, "ambiguous_model"
    if not tx:
        return None, "unlinked_model"
    if top.model.gene != original.gene:
        return None, "discordant_gene"
    if original.transcript and original.transcript != tx:
        return None, "discordant_strict_transcript"
    if (top.model.chrom != read.reference_name or read.reference_end <= top.model.start
            or read.reference_start >= top.model.end):
        return None, "discordant_locus"
    # Query sequences were restored to their original orientation before mapping.
    if any((h.strand == "-") != (read.is_reverse ^ (h.model.strand == "-")) for h in tied):
        return None, "discordant_orientation"
    if len(hits) == 1 and top.mapq == 0:
        return None, "zero_model_mapq"
    if top.query_coverage < min_query:
        return None, "low_query_coverage"
    if top.model_coverage < min_model:
        return None, "low_model_coverage"
    return tx, "assembled_isoform"


def check_chain(read, exons):
    """Require genomic support for an ordered contiguous part of the model."""
    aln = _alignment(read)
    if len(exons) == 1:
        return "discordant_splice_chain" if aln.introns else None
    if not aln.introns:
        return "missing_splice_support"
    if aln.min_anchor < 8:
        return "short_exon_anchor"
    # Model linkage already required exact introns relative to the reference.
    # Matching a subset is allowed, but skipping a junction inside it is not.
    chain = [(a[1], b[0]) for a, b in zip(exons, exons[1:])]
    try:
        index = chain.index(aln.introns[0])
    except ValueError:
        return "discordant_splice_chain"
    if chain[index:index + len(aln.introns)] != aln.introns:
        return "discordant_splice_chain"
    return None


def _skip(read, min_mapq, models):
    if read.is_unmapped:
        return "unmapped"
    if read.mapping_quality < min_mapq:
        return "low_mapq"
    if not models:
        return "no_models"
    if not read.query_length:
        return "missing_sequence"
    if any(op == pysam.CHARD_CLIP for op, n in read.cigartuples or ()):
        return "hard_clipped"
    return None


def _queries(bam, path, min_mapq, models):
    """Spool once on the output volume. Ordinals are independent of QNAME syntax."""
    if not models:
        return 0
    n = missing = 0
    with pysam.AlignmentFile(bam, "rb") as source, gzip.open(path, "wt", compresslevel=1, encoding="ascii") as f:
        for read in source:
            if read.is_secondary or read.is_supplementary:
                continue
            skip = _skip(read, min_mapq, models)
            if skip:
                missing += skip == "missing_sequence"
                continue
            n += 1
            f.write(f">q{n}\n{read.get_forward_sequence()}\n")
    if missing and not n:
        raise ValueError("Assembled quantification requires genomic BAM records with query sequences")
    return n


@contextmanager
def _mapping(executable, folder, query, n, threads, bases, *, competitive=False, log=None, reference=None, limit=_LIMIT,
             preset="map-ont", cache=None):
    log = log or folder / "minimap2.log"
    if not n:
        log.write_text("No models or no eligible query reads.\n", encoding="utf-8")
        yield iter(())
        return
    # Keep the full model set in one index. Split indexes can reorder PAF groups.
    bonus = [] if competitive else ["--end-bonus", "10"]
    batch = max(1000000, bases + 1)
    source = reference or folder / "models.fa"
    index = (cache.mapping(executable, source, preset, batch, reference is not None)
             if cache else nullcontext([str(source)]))
    options = [executable, "-x", preset, "-c", *bonus, "--secondary=yes",
           "-p", "0.8" if competitive else "0.9", "-N", str(limit), "--paf-no-hit", "-I", str(batch),
               "-K", "16M" if competitive and preset == "splice" else "50M", "-t", str(threads)]
    if competitive:
        # Avoid the diagnostic scan of every minimizer bucket in a large index.
        # Keep minimap2 warnings, error handling and the full invocation.
        options.extend(["-v", "2"])
    with index as arguments, log.open("w", encoding="utf-8") as stderr:
        cmd = [*options, *arguments, str(query)]
        print(shlex.join(cmd), file=stderr, flush=True)
        begin = time.monotonic()
        with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=stderr, text=True,
                              encoding="utf-8") as proc:
            try:
                rows = (line.rstrip("\n").split("\t") for line in proc.stdout)
                yield groupby(rows, lambda row: row[0])
            except BaseException:
                if proc.poll() is None:
                    proc.kill()
                raise
            if proc.wait():
                raise RuntimeError(f"minimap2 failed. See {log}")
        if competitive:
            print(f"Elapsed {time.monotonic()-begin:.3f} s, {n} queries", file=stderr)


class Realigner:
    """Synchronize the ordered model hits to the genomic primary records."""

    def __init__(self, root: Path, annotation, args):
        self.folder = root / "transcriptome"
        self.models = link_models(self.folder / "models.gtf", annotation, self.folder / "model_links.tsv")
        self.model_status = dict(Counter(m.status for m in self.models.values()))
        self.executable = shutil.which("minimap2")
        if not self.executable:
            raise RuntimeError("Assembled quantification requires minimap2 on PATH")
        version = subprocess.run([self.executable, "--version"], capture_output=True, text=True)
        if version.returncode or not version.stdout.strip():
            raise RuntimeError("Cannot determine minimap2 version")
        linked = [m for m in self.models.values() if m.transcript]
        self.exons = {m.transcript: annotation.transcript_exons[m.transcript] for m in linked}
        self.threads = args.threads
        self.stats = dict(minimap2_version=version.stdout.strip(), models=len(self.models),
                          linked_models=len(linked), linked_genes=len({m.gene for m in linked}),
                          linked_transcripts=len({m.transcript for m in linked}),
                          min_genome_mapq=args.min_mapq, min_query_coverage=args.min_query_coverage,
                          min_model_coverage=args.min_model_coverage,
                          queries=0, mapped_queries=0, assigned_reads=0)

    @contextmanager
    def stream(self, bam, tmp):
        stats = self.stats
        query = tmp / "queries.fa.gz"
        n = _queries(bam, query, stats["min_genome_mapq"], self.models)
        stats["queries"] = n
        bases = sum(m.length for m in self.models.values())
        with (_mapping(self.executable, self.folder, query, n, self.threads, bases) as groups,
              gzip.open(self.folder / "realignments.tsv.gz", "wt", encoding="utf-8", newline="") as out):
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            writer.writerow(("read_id genome_mapq gene_id strict_transcript_id strict_status "
                             "query_index hits best_model best_ref score query_coverage model_coverage "
                             "model_mapq second_score tied_models transcript_id status").split())
            seen = 0

            def resolve(read, original):
                nonlocal seen
                status = _skip(read, stats["min_genome_mapq"], self.models)
                hits, tx, idx = [], None, None
                if status is None:
                    seen += 1
                    idx = seen
                    name, rows = next(groups, (None, None))
                    if name != f"q{seen}":
                        raise ValueError(f"Missing or out-of-order result for q{seen}. See transcriptome/minimap2.log")
                    hits = _parse(rows, self.models, read.query_length)
                    stats["mapped_queries"] += bool(hits)
                    tx, status = decide(read, original, hits, stats["min_query_coverage"],
                                        stats["min_model_coverage"])
                    if tx:
                        problem = check_chain(read, self.exons[tx])
                        if problem:
                            tx, status = None, problem
                    stats["assigned_reads"] += tx is not None
                best = hits[0] if hits else None
                detail = (best.model.model_id, best.model.transcript, best.score, best.query_coverage,
                          best.model_coverage, best.mapq) if best else (None,) * 6
                ties = ",".join(h.model.model_id for h in hits if h.rank == best.rank)
                writer.writerow([read.query_name.split("|||", 1)[0], read.mapping_quality, original.gene,
                                 original.transcript, original.transcript_status, idx, len(hits), *detail,
                                 hits[1].score if len(hits)>1 else None, ties, tx, status])
                return Assignment(original.gene, tx, original.gene_status, status)

            yield resolve
            if seen != n or next(groups, None) is not None:
                raise ValueError("minimap2 output does not match genomic BAM queries")
