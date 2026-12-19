"""Optional analyses of gene-by-barcode UMI counts."""

import csv
from collections import Counter
from inspect import signature
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix


def _totals(matrix, genes, cells):
    if matrix.shape != (len(genes), len(cells)):
        raise ValueError("Expected one matrix row per gene and column per barcode")
    if len(set(genes)) != len(genes) or len(set(cells)) != len(cells):
        raise ValueError("Gene IDs and barcodes must be unique")
    if (not np.isfinite(matrix.data).all() or (matrix.data < 0).any()
            or (matrix.dtype.kind == "f" and (matrix.data % 1).any())):
        raise ValueError("Expected nonnegative integer UMI counts")
    return np.asarray(matrix.sum(axis=0, dtype=np.int64)).ravel()


def barnyard(matrix, genes, cells, out: Path, *, threshold: float = 0.9,
             ambient: int = 1000) -> dict:
    """Classify every barcode. Use both species' counts to flag low signal."""
    if not 0.5 < threshold <= 1 or not isinstance(ambient, int) or ambient < 0:
        raise ValueError("Expected a singlet threshold in (0.5, 1] and integer ambient >= 0")
    total = _totals(matrix, genes, cells)

    def species(prefix):
        mask = np.fromiter((g.startswith(prefix) for g in genes), bool, len(genes))
        return np.asarray(matrix[mask].sum(axis=0, dtype=np.int64)).ravel()

    counts = Counter()
    dominant_umis = singlet_umis = 0
    with (out / "barnyard_per_cell.tsv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["barcode", "human", "mouse", "other", "human_fraction",
                         "mouse_fraction", "classification", "low_signal"])
        for cell, h, m, n in zip(cells, species("hs_"), species("mm_"), total):
            h, m, n = int(h), int(m), int(n)
            hf, mf = (h / n, m / n) if n else (None, None)
            label = "unclassified"
            if n and hf >= threshold:
                label = "human"
            elif n and mf >= threshold:
                label = "mouse"
            elif h and m:
                label = "mixed"
            low = max(h, m) < ambient
            writer.writerow([cell, h, m, n - h - m, hf, mf, label, int(low)])
            if not low:
                counts[label] += 1
                if label in {"human", "mouse"}:
                    dominant_umis += max(h, m)
                    singlet_umis += n
    classified = counts["human"] + counts["mouse"] + counts["mixed"]
    return {
        "barcodes": len(cells), "ambient_removed": len(cells) - counts.total(),
        "retained": counts.total(), "threshold": threshold, "ambient": ambient,
        **{k: counts[k] for k in ("human", "mouse", "mixed", "unclassified")},
        "mixed_rate": counts["mixed"] / classified if classified else None,
        "overall_purity": dominant_umis / singlet_umis if singlet_umis else None,
    }


def _embed(expression, genes, cells, out):
    try:
        import igraph  # noqa: F401 - check the optional Leiden backend before processing
        import scanpy as sc
        from anndata import AnnData
    except ImportError as exc:
        raise RuntimeError("Clustering requires pip install 'isoflora[cluster]'") from exc

    data = AnnData(expression.astype(np.float64))
    data.obs_names, data.var_names = cells, genes
    data.layers["counts"] = expression
    sc.pp.normalize_total(data)
    sc.pp.log1p(data)
    if data.n_vars > 2000:
        sc.pp.highly_variable_genes(data, flavor="seurat", n_top_genes=2000)
    else:
        data.var["highly_variable"] = True
    pcs = min(50, data.n_obs - 1, int(data.var.highly_variable.sum()) - 1)
    if pcs < 1:
        return "too_few_variable_genes", {}
    # Scanpy uses var['highly_variable'] by default for PCA.
    sc.pp.pca(data, n_comps=pcs, svd_solver="arpack", random_state=0)
    if "use" in signature(sc.pp.neighbors).parameters:
        from anndata.acc import A

        rep = {"use": A.obsm["X_pca"]}
    else:
        rep = {"use_rep": "X_pca"}
    sc.pp.neighbors(data, n_neighbors=min(15, data.n_obs - 1), random_state=0, **rep)
    if not data.obsp["connectivities"].nnz:
        return "no_neighbors", {}
    sc.tl.leiden(data, flavor="igraph", resolution=1.0, n_iterations=2,
                 directed=False, random_state=0)
    sc.tl.umap(data, random_state=0)
    xy = data.obsm["X_umap"]
    if xy.shape != (len(cells), 2) or not np.isfinite(xy).all():
        return "invalid_embedding", {}
    data.write_h5ad(out / "rna_cluster.h5ad")
    return "scanpy", {c: (str(k), x, y) for c, k, (x, y) in zip(cells, data.obs.leiden, xy)}


def _identical_profiles(x, totals):
    # Zero-count genes were removed, so equal profiles require every remaining
    # gene to be expressed in all cells. Keep sparse matrices sparse.
    if x.nnz != x.shape[0] * x.shape[1]:
        return False
    fractions = x.data.reshape(x.shape) / totals[:, None]
    return np.allclose(fractions, fractions[0], rtol=1e-12, atol=0)


def cluster(matrix, genes: list[str], cells: list[str], out: Path) -> dict:
    """Cluster positive-count cells only. Unassigned rows have no coordinates."""
    totals = _totals(matrix, genes, cells)
    used = np.asarray(matrix.sum(axis=1)).ravel() > 0
    active = np.asarray(cells)[totals > 0]
    points = {}
    if len(active) < 4:
        status = "too_few_cells"
    elif used.sum() < 2:
        status = "too_few_genes"
    else:
        x = csr_matrix(matrix[used, :][:, totals > 0].T)
        x.sum_duplicates()
        x.eliminate_zeros()
        if _identical_profiles(x, totals[totals > 0]):
            status = "identical_profiles"
        else:
            status, points = _embed(x, np.asarray(genes)[used], active, out)
    with (out / "rna_cluster.tsv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["barcode", "umis", "status", "cluster", "umap_1", "umap_2"])
        for cell, n in zip(cells, totals):
            writer.writerow([cell, n, status if n else "unassigned", *points.get(cell, ("", "", ""))])
    return {
        "status": status, "cells": len(cells), "nonzero_cells": len(active),
        "clustered_cells": len(points), "clusters": len({p[0] for p in points.values()}),
    }
