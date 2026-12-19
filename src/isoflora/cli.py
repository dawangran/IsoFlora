"""IsoFlora command line."""
import argparse
import csv
from importlib import metadata
import json
from pathlib import Path
import platform
import shutil
import sqlite3
import sys
import time

import numpy
import pysam
import scipy

from . import __version__
from .count import quantify
from .features import Annotation
from .inputs import run_isoprep
from .matrix import export, from_mex
from .report import report


def parser():
    p = argparse.ArgumentParser(description="IsoPrep C4 long-read gene and transcript quantification")
    p.add_argument("--version", action="version", version=f"IsoFlora {__version__}")
    cmd = p.add_subparsers(dest="command", required=True)
    run = cmd.add_parser("run", help="Process a single sample from FASTQs or one IsoPrep BAM")
    source = run.add_mutually_exclusive_group(required=True)
    source.add_argument("--bam", type=Path, help="Sorted IsoPrep BAM with CB/UR in QNAME or tags")
    source.add_argument("--fastqs", type=Path, nargs="+", help="Raw FASTQ shards from the same library")
    run.add_argument("--gtf", required=True, type=Path, help="Annotation GTF, optionally gzip-compressed")
    run.add_argument("--ref", type=Path, help="Genome FASTA for FASTQ input, assembly or consensus rescue")
    run.add_argument("--sample", required=True)
    run.add_argument("--out-dir", type=Path, required=True, help="New directory for this run")
    run.add_argument("--threads", type=int, default=4, help="IsoPrep, BAM compression and assembly threads")
    run.add_argument("--scratch-dir", type=Path,
                     help="Existing local directory for temporary counting files (default: output directory)")
    run.add_argument("--index-cache", type=Path,
                     help="Trusted directory for reusable annotation and rescue indexes (can require many GB)")
    prep = run.add_argument_group("IsoPrep perf.4 (FASTQ only)")
    prep.add_argument("--whitelist", type=Path, help="Allowed 10 bp barcode segments")
    prep.add_argument("--valid-list", type=Path, help="20 bp CB to cell label table")
    prep.add_argument("--resolve-supported-ties", action="store_true")
    prep.add_argument("--strict-umi", action="store_true")
    prep.add_argument("--fulllength", choices=("only", "all"))
    quant = run.add_argument_group("Counting and QC")
    quant.add_argument("--cell-key", choices=("CB", "DB"), default="CB",
                       help="Group by barcode (CB) or supplied cell label (DB)")
    quant.add_argument("--umi-method", choices=("exact", "directional"), default="exact")
    quant.add_argument("--min-mapq", type=int, default=20)
    quant.add_argument("--assemble", action="store_true", help="Also assemble sample models with StringTie")
    quant.add_argument("--isoform-mode", choices=("strict", "assembled", "consensus", "sensitive", "comprehensive", "balanced"), default="strict",
                       help="Strict annotated chains (default), sample remapping (assembled), "
                            "reference path intersection (consensus), consensus with two sensitivity matrices (sensitive), "
                            "C4 evidence (comprehensive), or additional C4 path and fractional estimates (balanced)")
    quant.add_argument("--resolve-overlapping-genes", action="store_true",
                       help="Resolve multi-gene overlaps by a unique exact splice chain (consensus only)")
    quant.add_argument("--consensus-rescue", action="store_true",
                       help="Use weaker evidence only for unsupported consensus molecules (requires indexed --ref)")
    quant.add_argument("--end-audit", action="store_true",
                       help="Report residual 3' tails and end conflicts per counted consensus molecule")
    quant.add_argument("--resolve-ends", action="store_true",
                       help="Resolve ambiguous spliced paths using distinct annotated 3' ends and tail "
                            "evidence. Requires --consensus-rescue and enables --end-audit")
    quant.add_argument("--infer-peaks", action="store_true",
                       help="Exploratory use of recurring 3' ends supported by tails in other groups "
                            "when a full-chain copy lacks a tail. Requires --resolve-ends")
    quant.add_argument("--infer-nested", action="store_true",
                       help="Exploratory inference for shared 3' ends and nested 5' paths. "
                            "Requires --resolve-ends. Recurrent truncation can mimic short models")
    quant.add_argument("--supported-rescue", nargs="?", const="junction", choices=("junction", "all"),
                       help="Require two other groups for additional junction corrections (junction) "
                            "or also permit outer extensions (all). Requires --consensus-rescue, enables --end-audit")
    quant.add_argument("--fragment-rescue", action="store_true",
                       help="Check unique 3' exon fragments and weak splice anchors. "
                            "Requires --consensus-rescue, enables --end-audit")
    quant.add_argument("--recall-rescue", action="store_true",
                       help="Check unresolved molecules against every annotated transcript "
                            "with minimap2. Requires --consensus-rescue, enables --end-audit")
    quant.add_argument("--path-rescue", action="store_true",
                       help="Review one splice or end discrepancy using both splice remaps. "
                            "Requires --splice-rescue")
    quant.add_argument("--chain-rescue", action="store_true",
                       help="Recheck full unique chains with one weak site or concordant opposite "
                            "segments. Requires --consensus-rescue and enables --end-audit")
    quant.add_argument("--splice-rescue", action="store_true",
                       help="Recheck unresolved spliced paths using local sequence, intact junctions "
                            "and transcriptome plus genome competition. Requires --recall-rescue")
    quant.add_argument("--recall-genome-check", action="store_true",
                       help="Also check unspliced recall candidates against the full genome "
                            "for unannotated competitors. Requires --recall-rescue")
    quant.add_argument("--min-query-coverage", type=float,
                       help="Minimum fraction of a query aligned to a sample model (assembled only, default 0.4)")
    quant.add_argument("--min-model-coverage", type=float,
                       help="Minimum fraction of the model spanned (assembled only, default 0.4)")

    quant.add_argument("--discover", action="store_true",
                       help="Export provisional structures with recurrent paired ends (balanced only)")
    discover = cmd.add_parser("discover", help="Review unassigned chains from a complete balanced run")
    discover.add_argument("--run-dir", type=Path, required=True, help="Existing balanced run (a22 or later)")
    discover.add_argument("--out-dir", type=Path, required=True, help="New directory for the candidate catalogue")
    discover.add_argument("--ref", type=Path, help="Original indexed genome FASTA if moved")

    mex = cmd.add_parser("call-cells", help="Call cells from unfiltered gene UMI counts without re-alignment")
    mex.add_argument("--matrix", type=Path, required=True, help="Raw gene-count MEX folder")
    mex.add_argument("--transcript-matrix", type=Path, help="Optional raw transcript MEX with the same column IDs")
    mex.add_argument("--mito-genes", type=Path, help="One mitochondrial gene ID per line, overrides name matching")
    mex.add_argument("--out-dir", type=Path, required=True, help="New directory for this run")
    mex.add_argument("--sample", required=True)
    for sub in (run, mex):
        _cell_options(sub)
    return p


def _cell_options(sub):
    quant = sub.add_argument_group("Cell candidates and expression QC")
    quant.add_argument("--cell-calling", choices=("auto", "fixed", "list", "off"),
                       help="Default: off for run, auto for call-cells. Explicit thresholds or lists select their method.")
    quant.add_argument("--ambient-check", choices=("off", "audit", "require"), default="off",
                       help="In auto mode, report or require a gene enriched relative to low-count barcodes")
    choose = quant.add_mutually_exclusive_group()
    choose.add_argument("--min-umis", type=int, help="Fixed minimum gene UMI count for a candidate")
    choose.add_argument("--cell-list", type=Path, help="One candidate column ID per line, without a header")
    quant.add_argument("--min-genes", type=int, default=200, help="Minimum detected genes per barcode")
    quant.add_argument("--max-mito", type=float, default=0.20, help="Maximum mitochondrial UMI fraction")
    quant.add_argument("--min-cells", type=int, default=3, help="Feature support for normalized MEX only")
    quant.add_argument("--cluster", action="store_true", help="Run Scanpy on filtered gene counts")
    quant.add_argument("--xlsx", action="store_true", help="Export an Excel summary under qc/")
    quant.add_argument("--mixed", action="store_true", help="Add human/mouse QC based on hs_/mm_ gene IDs")
    quant.add_argument("--singlet-threshold", type=float, default=0.9)
    quant.add_argument("--ambient-umis", type=int, default=1000)


def _validate(args):
    if not args.sample.strip() or not args.sample.isprintable():
        raise ValueError("Provide a non-empty printable sample ID")
    if args.out_dir.exists():
        raise ValueError(f"Use a new output directory to avoid mixing runs: {args.out_dir}")
    chosen = "list" if args.cell_list else "fixed" if args.min_umis is not None else None
    args.cell_calling = args.cell_calling or chosen or ("auto" if args.command == "call-cells" else "off")
    if args.ambient_check != "off" and args.cell_calling != "auto":
        raise ValueError("--ambient-check requires --cell-calling auto")
    if (chosen and args.cell_calling != chosen) or (not chosen and args.cell_calling in ("fixed", "list")):
        raise ValueError("Use --min-umis for fixed and --cell-list for list, neither for auto or off")
    if args.min_umis is not None and args.min_umis < 1:
        raise ValueError("--min-umis must be positive")
    if args.cell_list and not args.cell_list.is_file():
        raise ValueError(f"Missing cell list: {args.cell_list}")
    if args.command == "run" and (args.threads < 1 or not 0 <= args.min_mapq <= 255):
        raise ValueError("Expected positive threads and MAPQ in [0,255]")
    if args.min_genes < 0 or args.min_cells < 1 or not 0 <= args.max_mito <= 1:
        raise ValueError("Expected min-genes >= 0, min-cells >= 1 and max-mito in [0,1]")
    if not 0.5 < args.singlet_threshold <= 1 or args.ambient_umis < 0:
        raise ValueError("Expected singlet-threshold in (0.5,1] and ambient-umis >= 0")
    if args.command == "call-cells":
        for folder in (args.matrix, args.transcript_matrix):
            if folder and not folder.is_dir():
                raise ValueError(f"Missing MEX directory: {folder}")
        if args.mito_genes and not args.mito_genes.is_file():
            raise ValueError(f"Missing mitochondrial gene IDs: {args.mito_genes}")
        return
    if args.scratch_dir is not None and not args.scratch_dir.is_dir():
        raise ValueError("--scratch-dir must be an existing directory")
    if args.index_cache and args.index_cache.exists() and not args.index_cache.is_dir():
        raise ValueError("--index-cache must name a directory")
    if args.discover and args.isoform_mode != "balanced":
        raise ValueError("--discover requires --isoform-mode balanced")
    if args.isoform_mode == "balanced":
        args.balanced = True
        args.isoform_mode = "comprehensive"
    if args.isoform_mode == "comprehensive":
        args.comprehensive = True
        args.isoform_mode = "sensitive"
    if args.isoform_mode == "sensitive":
        args.sensitive = True
        args.isoform_mode = "consensus"
        args.supported_rescue = args.supported_rescue or "junction"
        args.resolve_overlapping_genes = args.consensus_rescue = args.fragment_rescue = True
        args.recall_rescue = args.recall_genome_check = args.splice_rescue = True
        args.resolve_ends = args.chain_rescue = args.path_rescue = True
    if args.fastqs:
        if not args.ref or not args.whitelist:
            raise ValueError("--fastqs requires --ref and --whitelist")
        if args.cell_key == "DB" and not args.valid_list:
            raise ValueError("FASTQ input with --cell-key DB requires --valid-list")
        args.fulllength = args.fulllength or "only"
    elif any((args.whitelist, args.valid_list, args.resolve_supported_ties, args.strict_umi, args.fulllength)):
        raise ValueError("IsoPrep options apply only to --fastqs")
    if args.resolve_overlapping_genes and args.isoform_mode != "consensus":
        raise ValueError("--resolve-overlapping-genes requires --isoform-mode consensus")
    if args.supported_rescue:
        if not args.consensus_rescue:
            raise ValueError("--supported-rescue requires --consensus-rescue")
        args.end_audit = True
    if args.fragment_rescue:
        if not args.consensus_rescue:
            raise ValueError("--fragment-rescue requires --consensus-rescue")
        args.end_audit = True
    if args.path_rescue and not args.splice_rescue:
        raise ValueError("--path-rescue requires --splice-rescue")
    if args.chain_rescue:
        if not args.consensus_rescue:
            raise ValueError("--chain-rescue requires --consensus-rescue")
        args.end_audit = True
    if args.splice_rescue and not args.recall_rescue:
        raise ValueError("--splice-rescue requires --recall-rescue")
    if args.infer_peaks and not args.resolve_ends:
        raise ValueError("--infer-peaks requires --resolve-ends")
    if args.infer_nested and not args.resolve_ends:
        raise ValueError("--infer-nested requires --resolve-ends")
    if args.resolve_ends:
        if not args.consensus_rescue:
            raise ValueError("--resolve-ends requires --consensus-rescue")
        args.end_audit = True
    if args.recall_genome_check and not args.recall_rescue:
        raise ValueError("--recall-genome-check requires --recall-rescue")
    if args.recall_rescue:
        if not args.consensus_rescue:
            raise ValueError("--recall-rescue requires --consensus-rescue")
        if not shutil.which("minimap2"):
            raise ValueError("--recall-rescue requires minimap2 on PATH")
        args.end_audit = True
    if args.end_audit and args.isoform_mode != "consensus":
        raise ValueError("--end-audit requires --isoform-mode consensus")
    if args.consensus_rescue:
        if args.isoform_mode != "consensus":
            raise ValueError("--consensus-rescue requires --isoform-mode consensus")
        if not args.ref or not Path(str(args.ref) + ".fai").is_file():
            raise ValueError("--consensus-rescue requires --ref with a matching .fai index")
    if args.isoform_mode == "assembled":
        args.assemble = True
        if not args.ref:
            raise ValueError("--isoform-mode assembled requires --ref")
        if not shutil.which("minimap2"):
            raise ValueError("--isoform-mode assembled requires minimap2 on PATH")
        for option in ("min_query_coverage", "min_model_coverage"):
            value = getattr(args, option)
            if value is None:
                setattr(args, option, 0.4)
            elif not 0 < value <= 1:
                raise ValueError("Assembled coverage fractions must be in (0, 1]")
    elif args.min_query_coverage is not None or args.min_model_coverage is not None:
        raise ValueError("Coverage settings require --isoform-mode assembled")
    if args.assemble and not args.ref:
        raise ValueError("--assemble requires --ref")
    if args.assemble and not shutil.which("stringtie"):
        raise ValueError("--assemble requires stringtie on PATH")
    if args.fastqs:
        missing = [name for name in ("isoprep", "python", "cutadapt", "tsoclip", "minimap2", "samtools")
                   if not shutil.which(name)]
        if missing:
            raise ValueError("Missing IsoPrep tools on PATH: " + ", ".join(missing))
    for path in (args.gtf, args.ref, args.whitelist, args.valid_list, args.bam, *(args.fastqs or [])):
        if path and not path.is_file():
            raise ValueError(f"Missing input: {path}")


def _isoprep_qc(bam):
    sidecar = bam.with_suffix(".qc.tsv")
    if not sidecar.is_file():
        return {}
    with sidecar.open(encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = reader.fieldnames or []
        rows = list(reader)
    required = {"sample", "raw_fastq_reads", "model_reads", "barcode_corrected_reads",
                "valid_reads", "aligned_mapped_reads"}
    if (len(rows) != 1 or len(set(fields)) != len(fields) or not required.issubset(fields)
            or rows[0]["sample"] != bam.stem or None in rows[0]
            or any(not (v or "").isdecimal() for k, v in rows[0].items() if k != "sample")):
        raise ValueError(f"Expected a matching one-sample IsoPrep QC table: {sidecar}")
    return {k: int(v) for k, v in rows[0].items() if k != "sample"}


def _from_reads(root, args, manifest):
    bam = args.bam
    if args.fastqs:
        print("Running IsoPrep", file=sys.stderr, flush=True)
        manifest["isoprep_executable"] = shutil.which("isoprep")
        bam = run_isoprep(args.fastqs, args.sample, args.ref, args.whitelist, args.valid_list,
                          root, args.threads, resolve_supported_ties=args.resolve_supported_ties,
                          strict_umi=args.strict_umi, fulllength=args.fulllength)
    upstream = _isoprep_qc(bam)
    assembly = realigner = None
    if args.assemble:
        from .assembly import assemble
        print("Assembling sample transcript models", file=sys.stderr, flush=True)
        assembly = assemble(bam, args.gtf, args.ref, root, args.threads)
    from .index_cache import IndexCache
    cache = IndexCache(args.index_cache) if args.index_cache else None
    if cache:
        manifest["index_cache"] = cache.events
    print("Indexing annotation", file=sys.stderr, flush=True)
    started = time.monotonic()
    stages = manifest["stage_seconds"] = {}
    with pysam.AlignmentFile(bam, "rb") as source:
        ann = Annotation(args.gtf, dict(zip(source.references, source.lengths)), cache=cache)
    stages["annotation"] = round(time.monotonic()-started, 3)
    if args.mixed and not all(any(g.startswith(p) for g in ann.gene_names) for p in ("hs_", "mm_")):
        raise ValueError("--mixed requires hs_ and mm_ gene IDs in the joint GTF")
    if args.isoform_mode == "assembled":
        from .realign import Realigner
        print("Linking sample models and realigning reads", file=sys.stderr, flush=True)
        realigner = Realigner(root, ann, args)
        if len(realigner.models) != assembly["models"]:
            raise ValueError("Assembly and model link counts differ")
    print("Assigning reads and counting molecules", file=sys.stderr, flush=True)
    started = time.monotonic()
    counts = quantify(bam, ann, root, key=args.cell_key, cache=cache, min_mapq=args.min_mapq,
                      scratch_dir=args.scratch_dir,
                      method=args.umi_method, threads=args.threads, realigner=realigner,
                      consensus=args.isoform_mode == "consensus", sensitive=getattr(args, "sensitive", False),
                      comprehensive=getattr(args, "comprehensive", False),
                      balanced=getattr(args, "balanced", False),
                      resolve_overlapping_genes=args.resolve_overlapping_genes,
                      end_audit=args.end_audit, supported_rescue=args.supported_rescue,
                      fragment_rescue=args.fragment_rescue,
                      recall_rescue=args.recall_rescue,
                      splice_rescue=args.splice_rescue, chain_rescue=args.chain_rescue, path_rescue=args.path_rescue,
                      resolve_ends=args.resolve_ends, infer_nested=args.infer_nested, infer_peaks=args.infer_peaks,
                      recall_genome_check=args.recall_genome_check,
                      rescue_reference=args.ref if args.consensus_rescue else None)
    stages["quantification"] = round(time.monotonic()-started, 3)
    if "cdna_emitted_reads" in upstream and upstream["cdna_emitted_reads"] != counts.primary.total():
        raise ValueError("Primary read count disagrees with IsoPrep cdna_emitted_reads")
    if "aligned_mapped_reads" in upstream and upstream["aligned_mapped_reads"] != counts.mapped.total():
        raise ValueError("Mapped primary count disagrees with IsoPrep aligned_mapped_reads")
    print("Writing matrices and QC", file=sys.stderr, flush=True)
    started = time.monotonic()
    stats = export(root, counts, ann, args)
    stages["export"] = round(time.monotonic()-started, 3)
    stats["isoprep"] = upstream
    if assembly is not None:
        stats["assembly"] = assembly
    if realigner is not None:
        stats["model_status"] = realigner.model_status
        stats["realignment"] = dict(realigner.stats, conflicts=counts.conflicts,
                                    transcript_umis=stats["transcript_umis"])
    return stats


def run(args):
    if args.command == "discover":
        from .discovery import discover
        discover(args.run_dir, args.out_dir, args.ref)
        print(args.out_dir.resolve() / "summary.json")
        return
    _validate(args)
    start = time.monotonic()
    root = args.out_dir.resolve()
    root.mkdir(parents=True)
    manifest = {
        "parameters": vars(args),
        "versions": {"isoflora": __version__, "python": platform.python_version(),
                     "pysam": pysam.__version__, "numpy": numpy.__version__, "scipy": scipy.__version__},
        "cwd": Path.cwd(), "status": "running",
    }
    for name in ("openpyxl", "scanpy", "igraph", "isoprep"):
        try:
            manifest["versions"][name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            pass

    def save():
        manifest["elapsed_seconds"] = round(time.monotonic() - start, 3)
        tmp = root / ".manifest.tmp"
        tmp.write_text(json.dumps(manifest, indent=2, default=str, ensure_ascii=False) + "\n", encoding="utf-8")
        tmp.replace(root / "manifest.json")

    save()
    try:
        if args.command == "call-cells":
            stats = from_mex(root, args)
        else:
            stats = _from_reads(root, args, manifest)
            if args.discover:
                from .discovery import catalogue
                started = time.monotonic()
                stats["discovery"] = catalogue(root, root / "discovery", args.ref, args.cell_key)
                manifest["stage_seconds"]["discovery"] = round(time.monotonic()-started, 3)
        (root / "qc" / "summary.json").write_text(
            json.dumps(stats, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
        if args.xlsx:
            from .workbook import workbook
            workbook(root, stats, args)
        report(root, stats, args)
        manifest["status"] = "complete"
        save()
    except BaseException as exc:
        manifest.update(status="failed", error=str(exc))
        save()
        raise
    print(root / "report.html")


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        run(args)
    except (OSError, ValueError, RuntimeError, sqlite3.Error, pysam.SamtoolsError) as exc:
        print(f"isoflora: {exc}", file=sys.stderr)
        return 1
    return 0
