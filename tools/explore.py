"""Generate a standalone isoform viewer for matched strict, assembled and consensus runs."""
import argparse
from collections import defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re

MODES = ("strict", "assembled", "consensus")
LAYERS = ("raw", "filtered")
SUPPORT = ("full_chain", "partial_only", "specific_junction", "min_junction", "min_adjacent_pair")


def records(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def gene_signature(root):
    """Fail early when counts or the ordering of genes and barcodes differ."""
    checks = []
    for layer in LAYERS:
        for name in ("features.tsv.gz", "barcodes.tsv.gz", "matrix.mtx.gz"):
            digest = hashlib.sha256()
            with gzip.open(root / "matrix" / layer / "gene" / name) as f:
                for chunk in iter(lambda: f.read(1024 * 1024), b""):
                    digest.update(chunk)
            checks.append(digest.digest())
    return checks


def path_support(root, labels, counts):
    evidence = {}
    for row in records(root / "qc/path_support.tsv.gz"):
        tx = row["transcript_id"]
        if tx in evidence or tx not in labels or labels[tx][0] != row["gene_id"]:
            raise ValueError(f"Unexpected path support for {tx}")
        junctions, specific = int(row["junctions"]), int(row["specific_junctions"])
        if junctions != int(labels[tx][-1]) - 1 or not 0 <= specific <= junctions:
            raise ValueError(f"Junction counts disagree for {tx}")
        evidence[tx] = [specific]
        for i, layer in enumerate(LAYERS):
            n = int(row[layer + "_umis"])
            values = [row[f"{layer}_{k}_umis"] for k in SUPPORT]
            numbers = [int(x) if x else None for x in values]
            if (n != counts[tx][3 * i + 2] or
                    any(x is not None and not 0 <= x <= n for x in numbers) or
                    any((x is None) != (junctions < threshold)
                        for x, threshold in zip(numbers, (1, 1, 1, 1, 2))) or
                    (junctions and sum(numbers[:2]) != n)):
                raise ValueError(f"Incompatible {layer} support for {tx}")
            evidence[tx].append(numbers)
    if set(evidence) != {tx for tx, values in counts.items() if values[2]}:
        raise ValueError("Consensus path support and transcript table contain different transcripts")
    return evidence


def compare(strict, assembled, consensus, gtf):
    labels, counts = {}, {}
    signature = None
    runs = (strict, assembled, consensus)
    for i, (mode, root) in enumerate(zip(MODES, runs)):
        manifest = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
        args = manifest["parameters"]
        if manifest["status"] != "complete" or args["isoform_mode"] != mode:
            raise ValueError(f"Expected a successful {mode} run in {root}")
        current = (args["sample"], args["cell_key"], args["umi_method"], args["min_mapq"], gene_signature(root))
        if signature is not None and current != signature:
            raise ValueError("Use matched runs with identical gene matrices and grouping parameters")
        signature = current
        for row in records(root / "qc/transcript_counts.tsv.gz"):
            tx = row["transcript_id"]
            info = tuple(row[k] for k in ("gene_id", "gene_name", "chrom", "strand", "reference_length", "exons"))
            if labels.setdefault(tx, info) != info:
                raise ValueError(f"Incompatible annotations for {tx}")
            values = counts.setdefault(tx, [0] * 6)
            raw, filtered = int(row["raw_umis"]), int(row["filtered_umis"])
            if values[i] or not 0 <= filtered <= raw or not raw:
                raise ValueError(f"Invalid or duplicate counts for {tx}")
            values[i], values[i + 3] = raw, filtered

    evidence = path_support(consensus, labels, counts)
    qc = json.loads((consensus / "qc/summary.json").read_text(encoding="utf-8"))["consensus"]
    for i, layer in enumerate(LAYERS):
        if sum(v[3 * i + 2] for v in counts.values()) != qc[layer]["unique"] + qc[layer]["joint"]:
            raise ValueError(f"Consensus counts disagree with {layer} summary")

    exons = defaultdict(set)
    pattern = re.compile(rb'(?:^|;)\s*transcript_id\s+"?([^\s";]+)')
    gene_pattern = re.compile(rb'(?:^|;)\s*gene_id\s+"?([^\s";]+)')
    opener = gzip.open if gtf.suffix == ".gz" else open
    with opener(gtf, "rb") as f:
        for line in f:
            if b"\texon\t" not in line or line.startswith(b"#"):
                continue
            fields = line.split(b"\t", 8)
            match = pattern.search(fields[8])
            if not match:
                continue
            tx = match.group(1).decode()
            if tx in labels:
                g = gene_pattern.search(fields[8])
                if (not g or g.group(1).decode() != labels[tx][0] or
                        (fields[0].decode(), fields[6].decode()) != labels[tx][2:4]):
                    raise ValueError(f"Incompatible GTF for {tx}")
                exons[tx].add((int(fields[3]), int(fields[4])))
    genes = {}
    for tx, (gene, name, chrom, strand, length, count) in sorted(labels.items()):
        spans = sorted(exons[tx])
        if len(spans) != int(count) or sum(b - a + 1 for a, b in spans) != int(length):
            raise ValueError(f"Reference exon mismatch for {tx}")
        item = genes.setdefault(gene, dict(id=gene, name=name, chrom=chrom, strand=strand, tx=[]))
        item["tx"].append(dict(id=tx, counts=counts[tx], ex=spans, support=evidence.get(tx)))
    return dict(sample=signature[0], genes=list(genes.values()), qc=qc)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in (*MODES, "gtf", "output"):
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    data = compare(args.strict, args.assembled, args.consensus, args.gtf)
    payload = json.dumps(data, ensure_ascii=True, separators=(",", ":")).replace("<", "\\u003c")
    template = Path(__file__).with_name("explore.template.html").read_text(encoding="utf-8")
    with args.output.open("x", encoding="utf-8") as f:
        f.write(template.replace("__ISOF_DATA__", payload))
