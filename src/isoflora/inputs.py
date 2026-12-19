"""Read C4 tags and run the installed IsoPrep CLI in a fresh workspace."""

import csv
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

import pysam


_PATTERNS = {
    "CB": re.compile("[ACGT]{20}"),
    "UR": re.compile("[ACGT]{10}"),
    "DB": re.compile("[!-~]+"),
}
_SAFE_PATH = re.compile(r"[/A-Za-z0-9_.+-]+")


def read_tags(read: pysam.AlignedSegment) -> tuple[str, str, str | None]:
    """Accept equal QNAME and auxiliary tags, preserving the original read."""
    name = read.query_name or ""
    fields = name.split("|||")
    if not fields[0] or fields[0] == "*":
        raise ValueError("Missing read ID in IsoPrep BAM")
    tags = {}
    for field in fields[1:]:
        key, _, value = field.partition(":")
        if key not in _PATTERNS or key in tags or not value.startswith("Z:"):
            raise ValueError(f"Unknown, duplicate or malformed field in QNAME {name!r}")
        tags[key] = value[2:]
    # Skip decoding potentially long cs/MD values on the normal QNAME-only path.
    if any(read.has_tag(key) for key in _PATTERNS):
        seen = set()
        for key, value, kind in read.get_tags(with_value_type=True):
            if key in _PATTERNS:
                if kind != "Z" or key in seen or tags.get(key, value) != value:
                    raise ValueError(f"Invalid or conflicting {key} on read {name!r}")
                seen.add(key)
                tags[key] = value
    for key, pattern in _PATTERNS.items():
        if key == "DB" and key not in tags:
            continue
        if not pattern.fullmatch(tags.get(key, "")):
            raise ValueError(f"Missing or invalid C4 {key} on read {name!r}")
    return tags["CB"], tags["UR"], tags.get("DB")


def _input(path: Path, alias: Path, *, force_alias: bool = False) -> str:
    path = path.resolve(strict=True)
    if not path.is_file():
        raise ValueError(f"Expected an input file: {path}")
    if not force_alias and _SAFE_PATH.fullmatch(str(path)):
        return str(path)
    # IsoPrep resolves symlinks before interpolating filenames into shell commands.
    try:
        alias.hardlink_to(path)
    except OSError:
        shutil.copyfile(path, alias)
    return str(alias)


def _check_output(folder: Path, sample: str) -> Path:
    bam = folder / f"{sample}.bam"
    with pysam.AlignmentFile(bam, "rb", index_filename=str(bam) + ".bai", require_index=True) as fh:
        fh.check_index()
        if fh.header.get("HD", {}).get("SO") != "coordinate":
            raise ValueError(f"IsoPrep BAM is not coordinate sorted: {bam}")
    qc = folder / f"{sample}.qc.tsv"
    with qc.open(encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    metrics = ("raw_fastq_reads", "model_reads", "barcode_corrected_reads", "valid_reads",
               "aligned_mapped_reads", "cb_assigned_reads", "cdna_emitted_reads")
    if (len(rows) != 1 or rows[0].get("sample") != sample
            or any(not (rows[0].get(key) or "").isdecimal() for key in metrics)):
        raise ValueError(f"Invalid IsoPrep layout QC for {sample}: {qc}")
    return bam


def run_isoprep(
    fastqs: list[Path], sample: str, reference: Path, whitelist: Path, valid_list: Path | None,
    root: Path, threads: int, *, resolve_supported_ties: bool, strict_umi: bool, fulllength: str,
) -> Path:
    """Run IsoPrep layout mode, publishing the sample only after validation."""
    if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", sample) or sample == "isoprep.log":
        raise ValueError(f"Unsafe sample name: {sample!r}")
    if threads < 1 or fulllength not in {"only", "all"}:
        raise ValueError("Expected positive threads and fulllength 'only' or 'all'")
    sources = [p.resolve(strict=True) for p in fastqs]
    if not sources or len(set(sources)) != len(sources):
        raise ValueError("At least one FASTQ is required and inputs must be distinct")

    dest = root / "isoprep"
    dest.mkdir(parents=True, exist_ok=False)
    base = dest.resolve()
    # Use the closest safe ancestor on the output volume, even for a path with spaces.
    device = base.stat().st_dev
    while not _SAFE_PATH.fullmatch(str(base)):
        base = base.parent
    if base.stat().st_dev != device:
        raise ValueError(f"Choose an output path without special characters: {dest}")

    log = dest / "isoprep.log"
    with TemporaryDirectory(prefix="isoflora-", dir=base) as tmp:
        scratch = Path(tmp)
        work = scratch / "work"
        names = [re.sub(r"\.(fastq|fq)(\.gz)?$", "", p.name) for p in sources]
        rename = len(set(names)) != len(names) or any(
            not _SAFE_PATH.fullmatch(str(p)) or not re.match(r"[A-Za-z0-9_]", p.name)
            for p in sources
        )
        reads = [_input(p, scratch / f"reads{i}.fastq{'.gz' if p.suffix == '.gz' else ''}",
                        force_alias=rename) for i, p in enumerate(sources)]
        cmd = [
            "isoprep", "--fastqs", *reads, "--sample", sample, "--workdir", str(work),
            "--ref", _input(reference, scratch / "reference.fa"),
            "--whitelist", _input(whitelist, scratch / "whitelist.txt"),
            "--threads", str(threads), "--barcode-mode", "layout", "--fulllength", fulllength,
        ]
        if valid_list is not None:
            cmd.extend(["--valid-list", _input(valid_list, scratch / "valid.tsv")])
        if resolve_supported_ties:
            cmd.append("--resolve-supported-ties")
        if strict_umi:
            cmd.append("--strict-umi")
        with log.open("xb") as stream:
            result = subprocess.run(cmd, cwd=scratch, stdout=stream, stderr=subprocess.STDOUT)
        if result.returncode:
            raise RuntimeError(f"IsoPrep exited with status {result.returncode}. See {log}")
        bam = _check_output(work / sample / "01.data", sample)
        (work / sample).rename(dest / sample)
        return dest / sample / "01.data" / bam.name
