"""Aligned gene and transcript MEX matrices, barcode QC and rarefaction."""
import csv
import gzip
import math
import shutil
from collections import Counter

import numpy as np
from scipy.sparse import csr_matrix

from .cells import call_cells, identifiers
from .extras import barnyard, cluster
from .mex import read_mex


def _sparse(counts, features, columns):
    rows = {name: i for i, name in enumerate(features)}
    r = np.fromiter((rows[f] for f, _ in counts), dtype=np.int64, count=len(counts))
    c = np.fromiter((columns[k] for _, k in counts), dtype=np.int64, count=len(counts))
    values = np.fromiter(counts.values(), dtype=np.int64, count=len(counts))
    return csr_matrix((values, (r, c)), shape=(len(features), len(columns)))


def _mex(folder, matrix, features, cells, kind):
    folder.mkdir(parents=True)
    with gzip.open(folder / "features.tsv.gz", "wt", encoding="utf-8", compresslevel=3) as f:
        f.writelines(f"{key}\t{name}\t{kind} Expression\n" for key, name in features)
    with gzip.open(folder / "barcodes.tsv.gz", "wt", encoding="utf-8", compresslevel=3) as f:
        f.writelines(cell + "\n" for cell in cells)
    with gzip.open(folder / "matrix.mtx.gz", "wt", encoding="ascii", compresslevel=3) as f:
        field = "integer" if matrix.dtype.kind in "iu" else "real"
        f.write(f"%%MatrixMarket matrix coordinate {field} general\n")
        f.write(f"{matrix.shape[0]} {matrix.shape[1]} {matrix.nnz}\n")
        for i, (lo, hi) in enumerate(zip(matrix.indptr, matrix.indptr[1:]), 1):
            # Convert in bounded chunks, preserving CSR order and float64 repr.
            for start in range(lo, hi, 8192):
                stop = min(start + 8192, hi)
                cols = matrix.indices[start:stop].tolist()
                values = matrix.data[start:stop]
                if field == "integer" or values.dtype == np.float64:
                    values = values.tolist()
                f.writelines(f"{i} {col+1} {v}\n" for col, v in zip(cols, values, strict=True))


def _filtered_mex(out, key, data, names, cells, selected, take, kind="Transcript", *, raw=True):
    """Reuse identical compressed bytes only for an unchanged barcode axis."""
    target = out / "filtered" / key
    if raw and cells == selected:
        shutil.copytree(out / "raw" / key, target, copy_function=shutil.copyfile)
        return data
    filtered = data[:, take]
    _mex(target, filtered, names, selected, kind)
    return filtered


def _transcript_layers(out, key, mat, names, cells, selected, take):
    _mex(out / "raw" / key, mat, names, cells, "Transcript")
    yield "raw", mat
    yield "filtered", _filtered_mex(out, key, mat, names, cells, selected, take)


def _normalize(matrix):
    totals = np.asarray(matrix.sum(axis=0)).ravel()
    result = matrix.astype(float)
    # No stored entries in zero-count columns.
    result.data = np.log10(1 + 10000 * result.data / totals[result.indices])
    return result


def _expected(depths, n, take):
    """Expected observed molecules in a sample of 'take' reads without replacement."""
    if not take:
        return 0.0
    total = 0.0
    for copies, molecules in depths.items():
        if copies > n - take:
            hit = 1.0
        elif copies <= 128:
            hit = -math.expm1(sum(math.log1p(-take / (n - i)) for i in range(copies)))
        else:
            log_miss = (math.lgamma(n - take + 1) - math.lgamma(n - take - copies + 1)
                        + math.lgamma(n - copies + 1) - math.lgamma(n + 1))
            hit = -math.expm1(min(log_miss, 0))
        total += hit * molecules
    return total


def _saturation(path, depths):
    n = sum(k * v for k, v in depths.items())
    with path.open("w", encoding="utf-8") as f:
        f.write("fraction\tgene_reads\texpected_molecules\texpected_saturation\n")
        for pct in (1, 2, 5, 10, *range(20, 101, 10)):
            take = n * pct // 100
            expected = _expected(depths, n, take)
            saturation = 1 - expected / take if take else None
            f.write(f"{pct / 100}\t{take}\t{expected:.6f}\t{'' if saturation is None else saturation}\n")
    return saturation


def _mitochondrial(contig):
    return contig.removeprefix("hs_").removeprefix("mm_").lower() in {"mt", "chrm", "chrmt", "m"}


def export(root, counts, ann, args):
    cells = sorted(counts.primary)
    columns = {c: j for j, c in enumerate(cells)}
    genes = sorted(ann.gene_names)
    txs = sorted({tx for tx, _ in counts.transcripts})
    gene = _sparse(counts.genes, genes, columns)
    tx = _sparse(counts.transcripts, txs, columns)
    mito = np.array([_mitochondrial(ann.gene_contigs[g]) for g in genes], dtype=bool)
    labels = [(g, ann.gene_names[g]) for g in genes]
    tx_labels = [(t, f"{ann.gene_names[ann.transcript_genes[t]]}|{t}") for t in txs]
    return _process(root, args, cells, gene, labels, mito, tx, tx_labels, counts, ann)


def _isoform_counts(path, ann, labels, matrix, filtered):
    """Within-gene denominators contain only molecules assigned to a transcript."""
    ids = [key for key, _ in labels]
    genes = [ann.transcript_genes[tx] for tx in ids]
    sums = [np.asarray(x.sum(axis=1)).ravel() for x in (matrix, filtered)]
    support = [x.getnnz(axis=1) for x in (matrix, filtered)]
    totals = [Counter(), Counter()]
    for i, gene in enumerate(genes):
        for layer in range(2):
            totals[layer][gene] += int(sums[layer][i])
    with gzip.open(path, "wt", encoding="utf-8", newline="", compresslevel=3) as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("transcript_id gene_id gene_name chrom strand exons reference_length "
                         "raw_umis raw_barcodes raw_isoform_fraction "
                         "filtered_umis filtered_barcodes filtered_isoform_fraction").split())
        for i, (tx, gene) in enumerate(zip(ids, genes)):
            exons = ann.transcript_exons[tx]
            row = [tx, gene, ann.gene_names[gene], ann.gene_contigs[gene], ann.gene_strands[gene],
                   len(exons), sum(end - start for start, end in exons)]
            for layer in range(2):
                n, total = sums[layer][i], totals[layer][gene]
                row.extend((n, support[layer][i], n / total if total else None))
            writer.writerow(row)


def from_mex(root, args):
    """Apply the same decisions to existing counts, aligning both assays by column ID."""
    gene, labels, cells = read_mex(args.matrix)
    if args.mito_genes:
        requested = identifiers(args.mito_genes)
        mito = np.array([g in requested for g, _ in labels], dtype=bool)
        if mito.sum() != len(requested):
            raise ValueError("Unknown gene IDs in --mito-genes")
    else:
        mito = np.array([name.lower().removeprefix("hs_").removeprefix("mm_").startswith("mt-")
                         for _, name in labels], dtype=bool)
    tx = tx_labels = None
    if args.transcript_matrix:
        tx, tx_labels, tx_cells = read_mex(args.transcript_matrix, "Transcript")
        if tx_cells != cells:
            if set(tx_cells) != set(cells):
                raise ValueError("Gene and transcript barcode sets differ")
            order = {cb: i for i, cb in enumerate(tx_cells)}
            tx = tx[:, [order[cb] for cb in cells]]
    return _process(root, args, cells, gene, labels, mito, tx, tx_labels)


def _process(root, args, cells, gene, labels, mito, tx, tx_labels, counts=None, ann=None):
    out, qc = root / "matrix", root / "qc"
    qc.mkdir()
    genes = [key for key, _ in labels]
    if args.mixed and not all(any(g.startswith(p) for g in genes) for p in ("hs_", "mm_")):
        raise ValueError("--mixed requires hs_ and mm_ gene IDs")
    totals = np.asarray(gene.sum(axis=0)).ravel()
    tx_totals = np.asarray(tx.sum(axis=0)).ravel() if tx is not None else None
    mt = np.asarray(gene[mito].sum(axis=0)).ravel()
    detected = gene.getnnz(axis=0)
    fractions = np.divide(mt, totals, out=np.zeros(len(cells)), where=totals > 0)
    calls = call_cells(totals, cells, method=args.cell_calling, min_umis=args.min_umis,
                       cell_list=args.cell_list)
    calls.summary["ambient_check"] = args.ambient_check
    qc_pass = (totals > 0) & (detected >= args.min_genes) & (fractions <= args.max_mito)
    if args.ambient_check != "off":
        from .ambient import check_profiles
        check_profiles(qc, gene, labels, cells, totals, calls, args.ambient_check, qc_pass)
    keep = qc_pass if calls.called is None else qc_pass & calls.called
    selected = [c for c, passed in zip(cells, keep) if passed]
    calls.summary.update(qc_pass_barcodes=int(qc_pass.sum()), selected_barcodes=len(selected))
    qc_reason = np.where(detected < args.min_genes, "low_genes", "pass")
    qc_reason = np.where(fractions > args.max_mito,
                         np.where(detected < args.min_genes, "low_genes,high_mito", "high_mito"), qc_reason)
    qc_reason = np.where(totals > 0, qc_reason, "zero_umis")
    with (qc / "mitochondrial_genes.txt").open("w", encoding="utf-8") as f:
        f.writelines(g + "\n" for g, flag in zip(genes, mito) if flag)
    if calls.called is not None:
        candidates = [c for c, flag in zip(cells, calls.called) if flag]
        for name, ids in (("called", candidates), ("selected", selected)):
            with (qc / f"{name}_barcodes.txt").open("w", encoding="utf-8") as f:
                f.writelines(c + "\n" for c in ids)
        with (qc / "cell_calls.tsv").open("w", encoding="utf-8", newline="") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow("barcode rank gene_umis called call_reason qc_pass passed qc_reason".split())
            for i, c in enumerate(cells):
                writer.writerow([c, calls.rank[i] or "", totals[i], int(calls.called[i]),
                                 calls.reason[i], int(qc_pass[i]), int(keep[i]), qc_reason[i]])
    with (qc / "per_barcode.tsv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(("barcode primary_reads mapped_reads gene_reads gene_umis genes mito_umis "
                         "mito_fraction transcript_umis passed called qc_pass call_reason rank qc_reason").split())
        for i, cell in enumerate(cells):
            reads = (counts.primary[cell], counts.mapped[cell], counts.assigned[cell]) if counts else ("", "", "")
            writer.writerow([cell, *reads, totals[i], detected[i], mt[i], fractions[i] if totals[i] else "",
                             tx_totals[i] if tx is not None else "", int(keep[i]),
                             int(calls.called[i]) if calls.called is not None else "",
                             int(qc_pass[i]), calls.reason[i], calls.rank[i] or "", qc_reason[i]])

    stats = {
        "observed_barcodes": len(cells), "passing_barcodes": len(selected),
        "gene_umis": int(totals.sum()), "transcript_umis": int(tx_totals.sum()) if tx is not None else None,
        "mitochondrial_genes": int(mito.sum()), "cell_calling": calls.summary,
    }
    if counts is not None:
        if args.isoform_mode == "consensus":
            from .consensus import summarize
            if getattr(args, "sensitive", False):
                from .sensitivity import matrices
                stats["sensitivity"] = matrices(root, ann, counts, cells, selected)
            if getattr(args, "balanced", False):
                from .balance import matrices as balanced_matrices
                stats["balance"] = balanced_matrices(root, ann, counts, cells, selected)
                for layer in ("raw", "filtered"):
                    b = stats["balance"][layer]
                    if b["balanced"] != stats["sensitivity"][layer]["sensitive"] + b["added"]:
                        raise ValueError("Balanced additions disagree with the transcript matrix")
            stats["consensus"] = summarize(root, ann, selected)
            if getattr(args, "resolve_overlapping_genes", False):
                stats["overlap_resolution"] = dict(counts.overlap_resolution)
            if getattr(args, "consensus_rescue", False):
                from .consensus import rescue_summary
                stats["rescues"] = rescue_summary(root, selected, getattr(args, "supported_rescue", False),
                                                  getattr(args, "fragment_rescue", False),
                                                  getattr(args, "recall_rescue", False),
                                                  getattr(args, "splice_rescue", False),
                                                  getattr(args, "chain_rescue", False),
                                                  getattr(args, "path_rescue", False))
            if getattr(args, "end_audit", False):
                from .ends import summarize_ends
                stats["end_audit"] = summarize_ends(root, ann, selected)
            if getattr(args, "resolve_ends", False):
                from .resolution import summarize_resolution
                stats["end_resolution"] = summarize_resolution(root, selected, args.infer_nested, args.infer_peaks)
            for layer, mask in (("raw", slice(None)), ("filtered", keep)):
                states = stats["consensus"][layer]
                if "end_resolution" in stats:
                    info = stats["end_resolution"][layer]
                    if info["examined"] != states["ambiguous"] + info["total"]:
                        raise ValueError(f"Inconsistent end resolution totals in {layer}")
                if "end_audit" in stats and stats["end_audit"][layer]["total"] != int(tx_totals[mask].sum()):
                    raise ValueError(f"Inconsistent end evidence totals in {layer}")
                if (sum(states.values()) != int(totals[mask].sum()) or
                        states["unique"] + states["joint"] != int(tx_totals[mask].sum())):
                    raise ValueError(f"Inconsistent consensus molecule totals in {layer}")
        stats.update({
            "primary_reads": counts.primary.total(), "excluded_nonprimary": counts.excluded,
            "mapped_reads": counts.mapped.total(), "gene_reads": counts.assigned.total(),
            "corrected_reads": counts.corrected, "conflicting_molecules": counts.conflicts,
            "gene_status": dict(counts.gene_status), "transcript_status": dict(counts.transcript_status),
            "gene_saturation": _saturation(qc / "saturation.tsv", counts.depths),
        })
    if args.mixed:
        stats["barnyard"] = barnyard(gene, genes, cells, qc, threshold=args.singlet_threshold,
                                     ambient=args.ambient_umis)
    for key, data, names in (("gene", gene, labels), ("transcript", tx, tx_labels)):
        if data is None:
            continue
        if counts is not None:
            _mex(out / "raw" / key, data, names, cells, key.title())
        if calls.called is not None:
            _mex(out / "called" / key, data[:, calls.called], names, candidates, key.title())
        filtered = _filtered_mex(out, key, data, names, cells, selected, keep, key.title(),
                                 raw=counts is not None)
        if key == "transcript" and ann is not None:
            _isoform_counts(qc / "transcript_counts.tsv.gz", ann, names, data, filtered)
        common = filtered.getnnz(axis=1) >= args.min_cells
        processed = _normalize(filtered[common])
        _mex(out / "normalized" / key, processed, [p for p, ok in zip(names, common) if ok],
             selected, key.title())
        stats[key + "_matrix"] = {
            "features": len(names), "detected": int(np.count_nonzero(data.getnnz(axis=1))),
            "filtered_umis": int(filtered.sum()), "normalized_features": int(common.sum()),
        }
        if key == "gene" and args.cluster:
            stats["clustering"] = cluster(filtered, genes, selected, qc)
    return stats
