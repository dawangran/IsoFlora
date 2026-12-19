"""Make a disk-backed assignment ledger and count molecules, one gene/cell at a time."""
from collections import Counter, defaultdict
from contextlib import closing, nullcontext
import csv
from dataclasses import dataclass, field
import gzip
import json
from itertools import groupby
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory

import pysam

from .features import Annotation, Assignment
from .inputs import read_tags
from .consensus import CrossGroupSupport, ReferencePaths, assign_molecule, ledgers, overlap_ledger
from .ends import end_ledger
from .resolution import end_resolution
from . import chains, projection, recall


@dataclass
class Counts:
    genes: Counter = field(default_factory=Counter)
    transcripts: Counter = field(default_factory=Counter)
    depths: Counter = field(default_factory=Counter)
    primary: Counter = field(default_factory=Counter)
    mapped: Counter = field(default_factory=Counter)
    assigned: Counter = field(default_factory=Counter)
    gene_status: Counter = field(default_factory=Counter)
    transcript_status: Counter = field(default_factory=Counter)
    overlap_resolution: Counter = field(default_factory=Counter)
    excluded: int = 0
    corrected: int = 0
    conflicts: int = 0


def directional(frequencies):
    """Deterministic directional clustering for fixed-length UMIs at Hamming radius 1."""
    if len(frequencies) <= 1:
        return {u: u for u in frequencies}
    mapping = {}
    for root in sorted(frequencies, key=lambda u: (-frequencies[u], u)):
        if root in mapping:
            continue
        mapping[root] = root
        todo = [root]
        while todo:
            parent = todo.pop()
            for i, current in enumerate(parent):
                for base in "ACGT":
                    if current == base:
                        continue
                    child = parent[:i] + base + parent[i + 1:]
                    if child not in frequencies or child in mapping:
                        continue
                    if frequencies[parent] >= 2 * frequencies[child] - 1:
                        mapping[child] = root
                        todo.append(child)
    return mapping


def _assign(bam, annotation, db, counts, key, min_mapq, resolve=None, paths=None, overlap=None, queue=None, review=None):
    db.execute("""CREATE TABLE reads (
        id INTEGER PRIMARY KEY, name TEXT UNIQUE NOT NULL, cell TEXT NOT NULL,
        ur TEXT NOT NULL, context TEXT, gene TEXT, tx TEXT, gs TEXT, ts TEXT,
        path TEXT, ub TEXT, conflict INTEGER DEFAULT 0)""")
    previous = (-1, -1)
    labels = {}
    with pysam.AlignmentFile(bam, "rb") as stream:
        for read in stream:
            if read.is_secondary or read.is_supplementary:
                if review and read.is_supplementary and not read.is_secondary:
                    review.add(read)
                counts.excluded += 1
                continue
            name = read.query_name
            cb, ur, label = read_tags(read)
            if labels.setdefault(cb, label) != label:
                raise ValueError(f"{name}: inconsistent DB labels for CB {cb}")
            cell = cb if key == "CB" else label
            if not cell:
                raise ValueError(f"{name}: --cell-key DB requires a DB tag on every primary read")
            if read.is_duplicate or any(read.has_tag(t) for t in ("UB", "GX", "GN", "TX")):
                raise ValueError(f"{name}: expected IsoPrep BAM before feature assignment and UMI deduplication")
            pos = (read.reference_id if read.reference_id >= 0 else stream.nreferences,
                   read.reference_start)
            if pos < previous:
                raise ValueError(f"{name}: BAM must be coordinate sorted")
            previous = pos
            counts.primary[cell] += 1
            aln = None
            hit = Assignment(None, None, "unmapped", "unmapped")
            if not read.is_unmapped:
                counts.mapped[cell] += 1
                if paths is None:
                    hit = annotation.assign(read, min_mapq=min_mapq)
                else:
                    hit, aln = annotation._assign(read, min_mapq, consensus=True)
            evidence = None
            if overlap is not None and hit.gene_status == "multi_gene":
                genes, chain_genes, reason, evidence = paths.resolve_overlap(read, aln)
                chosen = chain_genes[0] if evidence is not None else None
                if chosen:
                    hit = Assignment(chosen, None, "assigned", "pending")
                counts.overlap_resolution[reason] += 1
                overlap.writerow((name.partition("|||")[0], cell, ur, json.dumps(genes),
                                  json.dumps(chain_genes), reason, chosen))
            # Use the same genomic correction context even if remapping rejects the TX.
            context = hit.gene or annotation.transcript_genes.get(hit.transcript)
            if resolve is not None:
                hit = resolve(read, hit)
            gene, tx = hit.gene, hit.transcript
            gs, ts = hit.gene_status, hit.transcript_status
            path = None
            if paths is not None:
                tx = None
                if gene:
                    evidence = evidence if evidence is not None else paths.observe(read, gene, aln)
                    path = evidence.encode()
                    ts = "pending"
                else:
                    ts = gs
            if gene and tx and annotation.transcript_genes[tx] != gene:
                tx, ts = None, "discordant_gene"
            if gene:
                counts.assigned[cell] += 1
            counts.gene_status[gs] += 1
            try:
                cursor = db.execute("INSERT INTO reads(name,cell,ur,context,gene,tx,gs,ts,path) VALUES(?,?,?,?,?,?,?,?,?)",
                           (name.split("|||", 1)[0], cell, ur, context, gene, tx, gs, ts, path))
                if review and gene and evidence.reason in chains.REASONS:
                    review.add(read, cursor.lastrowid)
                if queue is not None and gene:
                    queue(read, gene, evidence, cursor.lastrowid, aln=aln)
            except sqlite3.IntegrityError as exc:
                raise ValueError(f"Duplicate primary read ID: {name}") from exc
    db.execute("CREATE INDEX grouped ON reads(context,cell) WHERE context IS NOT NULL")


def _collapse(db, counts, method, writers=None, audit=None, support=None):
    extra = "name,path" if writers else "NULL,NULL"
    cursor = db.execute(f"""SELECT context,cell,id,ur,gene,tx,{extra} FROM reads
                            WHERE context IS NOT NULL ORDER BY context,cell""")
    update = "UPDATE reads SET ub=?,conflict=?,tx=?,ts=? WHERE id=?"
    previous = None
    for (gene, cell), group in groupby(cursor, lambda row: row[:2]):
        if support is not None and gene != previous:
            db.executemany(update, support.finish(writers, counts, audit))
        previous = gene
        rows = list(group)
        mapping = directional(Counter(row[3] for row in rows)) if method == "directional" else {}
        depths = Counter()
        transcripts = defaultdict(set)
        molecules = defaultdict(list)
        updates = []
        for _, _, rid, ur, g, tx, name, path in rows:
            ub = mapping.get(ur, ur)
            counts.corrected += ub != ur
            if g:
                depths[ub] += 1
                if writers:
                    molecules[ub].append((rid, name, path))
                    continue
            if tx:
                transcripts[ub].add(tx)
            updates.append((ub, rid))
        if depths:
            counts.genes[gene, cell] = len(depths)
            counts.depths.update(depths.values())
        if writers:
            # Records without a gene may have a strict correction context.
            # Preserve their corrected UB but never give them a consensus TX.
            db.executemany("UPDATE reads SET ub=? WHERE id=?", updates)
            decisions = (row for ub, members in molecules.items()
                         for row in assign_molecule(writers, counts, cell, gene, ub, members, audit, support))
            db.executemany(update, decisions)
            continue
        conflicts = set()
        for ub, candidates in transcripts.items():
            if len(candidates) == 1:
                counts.transcripts[next(iter(candidates)), cell] += 1
            else:
                conflicts.add(ub)
        counts.conflicts += len(conflicts)
        db.executemany("UPDATE reads SET ub=?,conflict=? WHERE id=?",
                       ((ub, ub in conflicts, rid) for ub, rid in updates))
    if support is not None:
        db.executemany(update, support.finish(writers, counts, audit))


def _write(bam, out, db, annotation, threads, counts):
    path = out / "tagged.bam"
    rows = db.execute("SELECT name,cell,gene,tx,gs,ts,ub,conflict FROM reads ORDER BY id")
    with (pysam.AlignmentFile(bam, "rb") as stream,
          pysam.AlignmentFile(path, "wb", template=stream, threads=threads) as dest,
          gzip.open(out / "assignments.tsv.gz", "wt", encoding="utf-8", compresslevel=3) as table):
        writer = csv.writer(table, delimiter="\t", lineterminator="\n")
        writer.writerow("read_id cell CB DB UR UB gene_id transcript_id gene_status transcript_status tx_conflict".split())
        primary = (r for r in stream if not r.is_secondary and not r.is_supplementary)
        for read, row in zip(primary, rows, strict=True):
            name, cell, gene, tx, gs, ts, ub, conflict = row
            counts.transcript_status[ts] += 1
            if read.query_name.split("|||", 1)[0] != name:
                raise ValueError("BAM changed during processing")
            cb, ur, label = read_tags(read)
            for tag, value in (("CB", cb), ("UR", ur), ("DB", label), ("UB", ub),
                               ("GX", gene), ("GN", annotation.gene_names.get(gene)), ("TX", tx)):
                if value is not None:
                    read.set_tag(tag, value, value_type="Z")
            dest.write(read)
            writer.writerow((name, cell, cb, label, ur, ub, gene, tx, gs, ts, conflict))
    # All writer workers have closed before parallel BGZF decoding starts.
    if threads > 1:
        pysam.index("-@", str(threads - 1), str(path))
    else:
        pysam.index(str(path))


def quantify(bam: Path, annotation: Annotation, out: Path, *, key="CB", min_mapq=20,
             method="exact", threads=1, realigner=None, consensus=False, rescue_reference=None, sensitive=False,
             comprehensive=False, balanced=False, cache=None, scratch_dir=None,
             resolve_overlapping_genes=False, end_audit=False, supported_rescue=None,
             fragment_rescue=False, recall_rescue=False, recall_genome_check=False,
             splice_rescue=False, chain_rescue=False, path_rescue=False, resolve_ends=False, infer_nested=False, infer_peaks=False) -> Counts:
    if key not in ("CB", "DB") or method not in ("directional", "exact"):
        raise ValueError("Unknown grouping key or UMI method")
    if consensus and realigner is not None:
        raise ValueError("Consensus uses genomic annotation, not sample remapping")
    counts = Counts()
    if infer_peaks and not resolve_ends:
        raise ValueError("Peak inference requires end resolution")
    if infer_nested and not resolve_ends:
        raise ValueError("Nested inference requires end resolution")
    if balanced and not comprehensive:
        raise ValueError("Balanced review requires comprehensive C4 evidence")
    if comprehensive and not sensitive:
        raise ValueError("Comprehensive review requires sensitivity estimates")
    if sensitive and not (path_rescue and chain_rescue):
        raise ValueError("Sensitivity estimates require path and chain rescue")
    if path_rescue and not splice_rescue:
        raise ValueError("Path rescue requires splice rescue")
    if chain_rescue and rescue_reference is None:
        raise ValueError("Chain rescue requires an indexed rescue reference")
    if resolve_ends and rescue_reference is None:
        raise ValueError("End resolution requires an indexed rescue reference")
    if splice_rescue and not recall_rescue:
        raise ValueError("Splice rescue requires recall rescue")
    if recall_genome_check and not recall_rescue:
        raise ValueError("Genome checking requires recall rescue")
    if rescue_reference is not None and not consensus:
        raise ValueError("Rescue requires consensus mode")
    if resolve_overlapping_genes and not consensus:
        raise ValueError("Resolving overlapping genes requires consensus mode")
    if (supported_rescue or fragment_rescue or recall_rescue) and rescue_reference is None:
        raise ValueError("Supported rescue requires an indexed rescue reference")
    end_audit = end_audit or bool(supported_rescue) or fragment_rescue or recall_rescue or resolve_ends or chain_rescue
    if end_audit and not consensus:
        raise ValueError("End audit requires consensus mode")
    with TemporaryDirectory(dir=scratch_dir or out) as tmp, closing(sqlite3.connect(Path(tmp) / "reads.db")) as db:
        # This database is disposable. The input BAM is always read-only.
        db.execute("PRAGMA journal_mode=OFF")
        db.execute("PRAGMA synchronous=OFF")
        db.execute("PRAGMA cache_size=-65536")
        context = realigner.stream(bam, Path(tmp)) if realigner is not None else nullcontext()
        ref = pysam.FastaFile(str(rescue_reference)) if rescue_reference is not None else nullcontext()
        overlaps = overlap_ledger(out) if resolve_overlapping_genes else nullcontext()
        with ref as genome, context as resolve, overlaps as writer:
            if genome is not None:
                lengths = dict(zip(genome.references, genome.lengths))
                with pysam.AlignmentFile(bam, "rb") as source:
                    if any(lengths.get(chrom) != size for chrom, size in zip(source.references, source.lengths)):
                        raise ValueError("Reference FASTA contigs or lengths disagree with the BAM")
            paths = ReferencePaths(annotation, genome=genome, end_audit=end_audit,
                                   supported_rescue=supported_rescue,
                                   fragment_rescue=fragment_rescue, resolve_ends=resolve_ends) if consensus else None
            projector = projection.Review(db, annotation) if path_rescue else None
            if sensitive:
                from .sensitivity import Review
                paths.sensitivity = Review(db, annotation, comprehensive, infer_nested)
            mapping = (recall.stage(Path(tmp), out, paths, db, threads,
                                    check_genome=recall_genome_check, splice_rescue=splice_rescue,
                                    projector=projector, cache=cache)
                       if recall_rescue else nullcontext())
            review = chains.Review(db, annotation) if chain_rescue else None
            with mapping as queue:
                _assign(bam, annotation, db, counts, key, min_mapq, resolve, paths, writer, queue, review)
            if review:
                review.evaluate(out, genome, paths.sensitivity)
        use_groups = supported_rescue or fragment_rescue or recall_rescue or resolve_ends or chain_rescue
        with (ledgers(out, bool(use_groups)) if consensus else nullcontext()) as writers, \
             (end_ledger(out, annotation) if end_audit else nullcontext()) as audit, \
             (end_resolution(out, annotation, infer_nested, infer_peaks) if resolve_ends else nullcontext()) as resolver:
            support = CrossGroupSupport(annotation, resolver, review, projector) if use_groups else None
            _collapse(db, counts, method, writers, audit, support)
        if projector:
            projector.export(out)
        if sensitive:
            paths.sensitivity.export(out)
        if balanced:
            from .balance import review as review_paths
            review_paths(out, db, bam, annotation, paths.by_gene, rescue_reference)
        _write(bam, out, db, annotation, threads, counts)
    return counts
