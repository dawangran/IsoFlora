version 1.0

# One C4 library per workflow. Supply BamFile OR FastqFile, never both.
workflow IsoFloraAnalysis {
  input {
    String SampleID
    Array[File] BamFile = []
    Array[File] FastqFile = []
    File Ref
    File? RefFai
    File Gtf
    File? IsoPrepQC

    # FASTQ only. ValidList is a TSV. WhiteFile + ValidFile are IsoPrep CSVs.
    File? IsoPrepWheel
    File? MapIndex
    File? MapManifest
    Boolean StreamOrientation = true
    File? Whitelist
    File? ValidList
    File? WhiteFile
    File? ValidFile
    String Fulllength = "all"
    Boolean ResolveSupportedTies = true
    Boolean StrictUmi = false

    String IsoformMode = "balanced"
    Boolean InferPeaks = true
    Boolean InferNested = true
    Boolean Discover = true
    String UmiMethod = "exact"
    String CellKey = "CB"
    String CellCalling = "auto"
    Int MinMapq = 20
    Int MinGenes = 200
    Int MinCells = 3
    Float MaxMito = 0.20

    Int Cpu = 8
    Int Mem = 64
    Int DiskGB = 200
    String DockerImage = "dawang02/isoflora:0.1.2"
  }

  call quantify {
    input:
      sample = SampleID, bams = BamFile, fastqs = FastqFile,
      ref = Ref, fai = RefFai, gtf = Gtf, prep_qc = IsoPrepQC,
      prep_wheel = IsoPrepWheel, whitelist = Whitelist, valid_list = ValidList,
      map_index = MapIndex, map_manifest = MapManifest, stream = StreamOrientation,
      white_csv = WhiteFile, valid_csv = ValidFile,
      fulllength = Fulllength, resolve_ties = ResolveSupportedTies, strict_umi = StrictUmi,
      mode = IsoformMode, peaks = InferPeaks, nested = InferNested, discover = Discover,
      umi_method = UmiMethod, cell_key = CellKey, calling = CellCalling,
      min_mapq = MinMapq, min_genes = MinGenes, min_cells = MinCells, max_mito = MaxMito,
      cpu = Cpu, mem = Mem, disk_gb = DiskGB, image = DockerImage
  }

  output {
    File resultFile = quantify.archive
    File report = quantify.html
    File summary = quantify.summary
    File workbook = quantify.xlsx
    File manifest = quantify.manifest
    File taggedBam = quantify.tagged
    File taggedBai = quantify.tagged_index
    File? candidateGtf = quantify.candidates
    File? isoPrepBam = quantify.prepared
    File? isoPrepBai = quantify.prepared_index
  }
}

task quantify {
  input {
    String sample
    Array[File] bams
    Array[File] fastqs
    File ref
    File? fai
    File gtf
    File? prep_qc
    File? prep_wheel
    File? map_index
    File? map_manifest
    Boolean stream
    File? whitelist
    File? valid_list
    File? white_csv
    File? valid_csv
    String fulllength
    Boolean resolve_ties
    Boolean strict_umi
    String mode
    Boolean peaks
    Boolean nested
    Boolean discover
    String umi_method
    String cell_key
    String calling
    Int min_mapq
    Int min_genes
    Int min_cells
    Float max_mito
    Int cpu
    Int mem
    Int disk_gb
    String image
  }

  command <<<
    set -eu
    export NUMBA_NUM_THREADS=~{cpu}
    python - "~{write_json(bams)}" "~{write_json(fastqs)}" \
      "~{write_json([ref, gtf])}" \
      "~{write_json([fai, prep_qc, whitelist, valid_list, white_csv, valid_csv, prep_wheel, map_index, map_manifest])}" \
      "~{write_json([sample, fulllength, mode, umi_method, cell_key, calling])}" <<'PY'
    import csv
    import hashlib
    import json
    import os
    import re
    import subprocess
    import sys
    import tarfile
    from importlib.metadata import version
    from pathlib import Path

    import pysam

    bams, fastqs, (ref, gtf), options, settings = [
        json.loads(Path(p).read_text()) for p in sys.argv[1:]
    ]
    sample, full, mode, umi, key, calling = settings
    fai, qc, whitelist, valid, white_csv, valid_csv, wheel, mmi, metadata = options
    cpu = ~{cpu}
    if version("isoflora") != "0.1.2":
        raise SystemExit("Use an IsoFlora 0.1.2 image")
    if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", sample) or sample == "isoprep.log":
        raise SystemExit("Invalid SampleID. Use letters, numbers, underscores, dots and dashes")
    if min(cpu, ~{mem}, ~{disk_gb}) < 1:
        raise SystemExit("Cpu, Mem and DiskGB must be positive")
    if bool(bams) == bool(fastqs):
        raise SystemExit("Set exactly one nonempty array, BamFile or FastqFile")
    if len({Path(p).resolve(strict=True) for p in bams + fastqs}) != len(bams + fastqs):
        raise SystemExit("Repeated input shard")
    if qc and len(bams) != 1:
        raise SystemExit("IsoPrepQC requires a single BAM and matching SampleID")
    if bams and any((whitelist, valid, white_csv, valid_csv)):
        raise SystemExit("Barcode tables apply only to FastqFile")
    if bool(mmi) != bool(metadata) or (mmi and not (fastqs and wheel)):
        raise SystemExit("MapIndex and MapManifest require each other, FastqFile and IsoPrepWheel perf.6")
    if bool(white_csv) != bool(valid_csv) or (valid and white_csv):
        raise SystemExit("Use either ValidList or both WhiteFile and ValidFile")
    if fastqs and key == "DB" and not (valid or white_csv):
        raise SystemExit("FASTQ with CellKey DB requires a barcode-to-cell mapping")
    if calling not in ("auto", "off"):
        raise SystemExit("CellCalling must be auto or off")

    # Keep the FASTA and its index adjacent even when localized to different mounts.
    stage = Path("staged")
    stage.mkdir()
    genome = stage / "genome.fa"
    genome.symlink_to(Path(ref).resolve(strict=True))
    if fai:
        (stage / "genome.fa.fai").symlink_to(Path(fai).resolve(strict=True))
    else:
        pysam.faidx(str(genome))

    args = ["isoflora", "run", "--sample", sample, "--out-dir", "results",
            "--gtf", gtf, "--ref", str(genome), "--threads", str(cpu), "--xlsx",
            "--isoform-mode", mode, "--umi-method", umi, "--cell-key", key,
            "--cell-calling", calling, "--min-mapq", "~{min_mapq}",
            "--min-genes", "~{min_genes}", "--min-cells", "~{min_cells}",
            "--max-mito", "~{max_mito}"]
    if mode in ("sensitive", "comprehensive", "balanced"):
        if ~{true="True" false="False" peaks}:
            args.append("--infer-peaks")
        if ~{true="True" false="False" nested}:
            args.append("--infer-nested")
    if mode == "balanced" and ~{true="True" false="False" discover}:
        args.append("--discover")

    if bams:
        bam = stage / (sample + ".bam")
        if len(bams) == 1:
            bam.symlink_to(Path(bams[0]).resolve(strict=True))
            if qc:
                bam.with_suffix(".qc.tsv").symlink_to(Path(qc).resolve(strict=True))
        else:
            # Merge alignments before molecule counting so UMIs crossing shards count once.
            dictionary = None
            for path in bams:
                with pysam.AlignmentFile(path, "rb") as src:
                    if src.header.get("HD", {}).get("SO") != "coordinate":
                        raise SystemExit(f"Missing SO:coordinate in BAM header for {path}")
                    current = (src.references, src.lengths)
                    if dictionary is not None and current != dictionary:
                        raise SystemExit(f"Incompatible BAM contig names, order or lengths in {path}")
                    dictionary = current
            subprocess.run(["samtools", "merge", "-@", str(cpu - 1), "-l", "1",
                            "-o", str(bam), *bams], check=True)
        args.extend(["--bam", str(bam)])
    else:
        # The published 0.1.2 image contains perf.4. Load the pinned upgrade
        # only inside this FASTQ task, without touching the base environment.
        for option in ("INDEX_CACHE", "MAP_INDEX", "MAP_MANIFEST", "STREAM_ORIENTATION"):
            os.environ.pop("ISOPREP_" + option, None)
        if wheel:
            releases = {
                "ae5cdc3ba033f7019554af8cef970fe0dcda8afabc79945132338fa3f7d119aa": "0.2.0rc3+perf.5",
                "720f793c5966077ff08e121b77a4045cc7b3ae751eda307550558cb3e7724405": "0.2.0rc3+perf.6",
            }
            release = releases.get(hashlib.sha256(Path(wheel).read_bytes()).hexdigest())
            if not release:
                raise SystemExit("IsoPrepWheel must match the distributed perf.5 or perf.6 wheel")
            if mmi and release != "0.2.0rc3+perf.6":
                raise SystemExit("MapIndex requires IsoPrep perf.6")
            package = stage / f"isoprep-{release}-py3-none-any.whl"
            package.symlink_to(Path(wheel).resolve(strict=True))
            target = (stage / "python").absolute()
            subprocess.run([sys.executable, "-m", "pip", "install", "--no-index", "--no-deps",
                            "--no-cache-dir", "--no-compile", "--target", str(target), str(package)],
                           check=True)
            os.environ["PYTHONPATH"] = str(target)
            os.environ["PATH"] = str(target / "bin") + os.pathsep + os.environ["PATH"]
            if release == "0.2.0rc3+perf.6" and ~{true="True" false="False" stream}:
                os.environ["ISOPREP_STREAM_ORIENTATION"] = "1"
            # IsoFlora changes cwd before invoking IsoPrep. Keep its --ref as FASTA.
            if mmi:
                os.environ["ISOPREP_MAP_INDEX"] = str(Path(mmi).resolve(strict=True))
                os.environ["ISOPREP_MAP_MANIFEST"] = str(Path(metadata).resolve(strict=True))
        whitelist = whitelist or "/opt/isoprep/data/barcode10bp.txt"
        if white_csv:
            # IsoPrepAnalysis CSV format. Column 1 holds the cell ID in both files.
            words = set(Path(whitelist).read_text().upper().split())
            with open(valid_csv, newline="", encoding="utf-8-sig") as f:
                keep = {row[0].strip() for row in csv.reader(f) if row and row[0].strip()}
            pairs = {}
            with open(white_csv, newline="", encoding="utf-8-sig") as f:
                rows = csv.reader(f)
                next(rows, None)
                for row in rows:
                    if not row or row[0].strip() not in keep:
                        continue
                    cell = row[0].strip()
                    if any(c.isspace() for c in cell):
                        raise SystemExit(f"Whitespace in cell ID at WhiteFile line {rows.line_num}")
                    for item in row[-1].split(";"):
                        cb = item.strip().upper()
                        if not cb:
                            continue
                        if len(cb) != 20 or cb[:10] not in words or cb[10:] not in words:
                            raise SystemExit(f"Invalid barcode at WhiteFile line {rows.line_num}")
                        if pairs.setdefault(cb, cell) != cell:
                            raise SystemExit(f"Conflicting cell IDs for barcode {cb}")
            if not pairs:
                raise SystemExit("No matching barcodes in WhiteFile and ValidFile")
            valid = str(stage / "valid.cell.tsv")
            with open(valid, "w") as out:
                for cb, cell in pairs.items():
                    print(cb, cell, sep="\t", file=out)
        args.extend(["--fastqs", *fastqs, "--whitelist", whitelist, "--fulllength", full])
        if valid:
            args.extend(["--valid-list", valid])
        if ~{true="True" false="False" resolve_ties}:
            args.append("--resolve-supported-ties")
        if ~{true="True" false="False" strict_umi}:
            args.append("--strict-umi")

    subprocess.run(args, check=True)
    if fastqs and wheel:
        manifest_path = Path("results/manifest.json")
        provenance = json.loads(manifest_path.read_text())
        if provenance["versions"].get("isoprep") != release:
            raise SystemExit(f"IsoPrep {release} was not activated")
        if mmi:
            provenance["isoprep_map_index"] = json.loads(Path(metadata).read_text())
            manifest_path.write_text(json.dumps(provenance, indent=2, ensure_ascii=False) + "\n")
    if len(bams) > 1:
        bam.unlink()  # Only the temporary merge created by this task.
    # The BAMs have separate File outputs. Avoid duplicating them in the archive.
    prep = f"results/isoprep/{sample}/01.data/{sample}.bam"
    skip = {"results/tagged.bam", "results/tagged.bam.bai", prep, prep + ".bai"}
    with tarfile.open(sample + ".isoflora.tar", "w") as out:
        out.add("results", filter=lambda item: None if item.name in skip else item)
    PY
  >>>

  runtime {
    docker: image
    cpu: cpu
    memory: "~{mem} GiB"
    disks: "local-disk ~{disk_gb} SSD"
    # StereoNote runtime attributes, matching IsoPrepAnalysis.
    docker_url: image       # !UnknownRuntimeKey
    req_cpu: cpu            # !UnknownRuntimeKey
    req_memory: "~{mem}Gi"  # !UnknownRuntimeKey
  }

  output {
    File archive = sample + ".isoflora.tar"
    File html = "results/report.html"
    File summary = "results/qc/summary.json"
    File xlsx = "results/qc/metrics_summary.xlsx"
    File manifest = "results/manifest.json"
    File tagged = "results/tagged.bam"
    File tagged_index = "results/tagged.bam.bai"
    File? candidates = "results/discovery/candidates.gtf"
    File? prepared = "results/isoprep/" + sample + "/01.data/" + sample + ".bam"
    File? prepared_index = "results/isoprep/" + sample + "/01.data/" + sample + ".bam.bai"
  }
}
