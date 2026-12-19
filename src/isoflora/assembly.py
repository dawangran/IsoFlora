"""Optional sample transcript assembly, independent of annotation-based counts."""

import gzip
import json
from pathlib import Path
import re
import shlex
import shutil
import subprocess
from tempfile import TemporaryDirectory

import pysam


_TX = re.compile(r'(?:^|;)\s*transcript_id\s+"([^"\s]+)"')
_COMPLEMENT = str.maketrans("ACGTRYMKBDHVSWN", "TGCAYRKMVHDBSWN")


def _local(source: Path, target: Path) -> Path:
    """Place input aliases and all generated indexes in private scratch space."""
    if source.suffix == ".gz":
        with gzip.open(source, "rb") as src, target.open("wb") as dest:
            shutil.copyfileobj(src, dest)
    else:
        target.symlink_to(source.resolve(strict=True))
    return target


def _export(models: Path, fasta: Path, genome: pysam.FastaFile) -> dict:
    lengths = dict(zip(genome.references, genome.lengths))
    records = {}
    with models.open(encoding="utf-8") as stream:
        for line_no, line in enumerate(stream, 1):
            if line.startswith("#") or not line.strip():
                continue
            row = line.rstrip("\n").split("\t")
            if len(row) != 9:
                raise ValueError(f"Invalid StringTie GTF on line {line_no}")
            chrom, _, kind, begin, end, _, strand, _, attrs = row
            if kind not in ("transcript", "exon"):
                continue
            match = _TX.search(attrs)
            if not match or strand not in ("+", "-", "."):
                raise ValueError(f"Invalid transcript ID or strand on GTF line {line_no}")
            tx = match[1]
            lo, hi = int(begin) - 1, int(end)
            if not 0 <= lo < hi <= lengths.get(chrom, 0):
                raise ValueError(f"Model {tx} outside reference: {chrom}:{begin}-{end}")
            seqid, direction, exons = records.setdefault(tx, (chrom, strand, []))
            if chrom != seqid or strand != direction:
                raise ValueError(f"Inconsistent contig or strand for {tx}")
            if kind == "exon":
                exons.append((lo, hi))

    stats = dict(models=len(records), multi_exon=0, minus_strand=0, unstranded=0, bases=0)
    with fasta.open("w", encoding="utf-8") as out:
        for tx, (chrom, strand, exons) in records.items():
            exons.sort()
            if not exons or any(a[1] > b[0] for a, b in zip(exons, exons[1:])):
                raise ValueError(f"Missing or overlapping exons for {tx}")
            seq = "".join(genome.fetch(chrom, lo, hi) for lo, hi in exons).upper()
            if strand == "-":
                seq = seq.translate(_COMPLEMENT)[::-1]
            # StringTie can emit unstranded single-exon models in genomic orientation.
            out.write(f">{tx} strand={strand}\n")
            for i in range(0, len(seq), 80):
                out.write(seq[i:i + 80] + "\n")
            stats["multi_exon"] += len(exons) > 1
            stats["minus_strand"] += strand == "-"
            stats["unstranded"] += strand == "."
            stats["bases"] += len(seq)
    return stats


def assemble(bam: Path, gtf: Path, reference: Path, root: Path, threads: int) -> dict:
    """Create reference-guided StringTie models and their spliced FASTA."""
    if threads < 1:
        raise ValueError("Expected positive assembly thread count")
    executable = shutil.which("stringtie")
    if not executable:
        raise RuntimeError("--assemble requires stringtie on PATH")
    version = subprocess.run([executable, "--version"], capture_output=True, text=True)
    if version.returncode or not version.stdout.strip():
        raise RuntimeError(f"Cannot determine StringTie version: {version.stderr.strip()}")

    out = root.resolve() / "transcriptome"
    out.mkdir(parents=True, exist_ok=False)
    log = out / "stringtie.log"
    with TemporaryDirectory(dir=out) as tmp:
        work = Path(tmp)
        ref = _local(reference, work / "genome.fa")
        guide = _local(gtf, work / "guide.gtf")
        models, fasta = work / "models.gtf", work / "models.fa"
        pysam.faidx(str(ref))
        with pysam.FastaFile(str(ref)) as genome:
            lengths = dict(zip(genome.references, genome.lengths))
            with pysam.AlignmentFile(bam, "rb") as source:
                for chrom, length in zip(source.references, source.lengths):
                    if lengths.get(chrom) != length:
                        raise ValueError(f"BAM and reference disagree for contig {chrom}")

            cmd = [str(Path(executable).resolve()), str(bam.resolve()), "-L", "-G", str(guide),
                   "-c", "2", "-p", str(threads), "-o", str(models)]
            with log.open("w", encoding="utf-8") as stream:
                print(shlex.join(cmd), file=stream, flush=True)
                run = subprocess.run(cmd, cwd=work, stdout=stream, stderr=subprocess.STDOUT)
            if run.returncode or not models.is_file():
                raise RuntimeError(f"StringTie failed to produce models (exit {run.returncode}). See {log}")
            stats = _export(models, fasta, genome)
        models.rename(out / models.name)
        fasta.rename(out / fasta.name)
    stats["stringtie_version"] = version.stdout.strip()
    (out / "summary.json").write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")
    return stats
