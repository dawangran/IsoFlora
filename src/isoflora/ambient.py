"""Optional evidence for a concentration of one gene relative to a low-count pool."""
import csv
from collections import Counter
from dataclasses import dataclass

import numpy as np
from scipy.stats import hypergeom


@dataclass
class Evidence:
    supported: np.ndarray
    best_gene: np.ndarray
    adjusted: np.ndarray
    background: np.ndarray
    summary: dict


def enrichment(matrix, totals, candidates):
    """One-sided Fisher tests. A candidate is never part of its own reference pool."""
    low = (totals >= 1) & (totals <= 5) & ~candidates
    background = np.asarray(matrix[:, low].sum(axis=1, dtype=np.int64)).ravel()
    pool = int(background.sum())
    n = int(candidates.sum())
    status = "ok"
    if not n:
        status = "no_candidates"
    elif pool < 1000 or low.sum() < 100:
        status = "insufficient_background"
    best = np.full(len(totals), -1, dtype=int)
    adjusted = np.ones(len(totals))
    if status == "ok":
        # Given the margins of the gene-vs-rest and barcode-vs-pool table,
        # all genes with positive combined totals belong in this family's size.
        union = int(np.count_nonzero(background)) + matrix[background == 0].getnnz(axis=0)
        filtered = matrix[:, candidates].tocoo()
        eligible = filtered.data >= 2
        gene = filtered.row[eligible]
        col = np.flatnonzero(candidates)[filtered.col[eligible]]
        x = filtered.data[eligible]
        # Singletons cannot support the call. Treat their p-values as 1
        # without reducing the correction factor. No dense gene x cell table.
        p = hypergeom.sf(x - 1, pool + totals[col], background[gene] + x, totals[col])
        if not np.isfinite(p).all():
            raise ValueError("Cannot compute finite ambient enrichment probabilities")
        # Select the strongest test per candidate. Resolve exact ties by row order.
        order = np.lexsort((gene, p, col))
        _, first = np.unique(col[order], return_index=True)
        hits = order[first]
        keep = col[hits]
        best[keep] = gene[hits]
        adjusted[keep] = np.minimum(1, p[hits] * union[keep] * n)
    supported = adjusted <= .05
    return Evidence(supported, best, adjusted, background, {
        "ambient_status": status, "abundance_candidates": n, "background_barcodes": int(low.sum()),
        "background_umis": pool, "enriched_barcodes": int(supported.sum()) if status == "ok" else None,
    })


def check_profiles(qc, matrix, labels, cells, totals, calls, mode, qc_pass):
    """Report evidence for all abundance candidates. Optionally require it for selection."""
    ev = enrichment(matrix, totals, calls.called)
    calls.summary.update(ev.summary)
    evaluated = ev.summary["ambient_status"] == "ok"
    top = Counter(ev.best_gene[ev.supported])
    calls.summary["enriched_qc_pass"] = int((qc_pass & ev.supported).sum()) if evaluated else None
    calls.summary["enriched_top_genes"] = ", ".join(
        f"{labels[g][1]} ({number})" for g, number in top.most_common(4)) or None
    with (qc / "ambient_evidence.tsv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow("barcode gene_umis top_gene_id top_gene_name top_gene_umis pool_gene_umis adjusted_p enriched qc_pass".split())
        cols = np.flatnonzero(calls.called)
        rows = ev.best_gene[cols]
        has_hit = rows >= 0
        values = np.zeros(len(cols), dtype=np.int64)
        if has_hit.any():
            values[has_hit] = np.asarray(matrix[rows[has_hit], cols[has_hit]]).ravel()
        for i, g, value in zip(cols, rows, values):
            top = (*labels[g], value, ev.background[g]) if g >= 0 else ("", "", "", "")
            writer.writerow([cells[i], totals[i], *top, ev.adjusted[i] if evaluated else "",
                             int(ev.supported[i]) if evaluated else "", int(qc_pass[i])])
    with (qc / "enriched_barcodes.txt").open("w", encoding="utf-8") as f:
        f.writelines(cells[i] + "\n" for i in np.flatnonzero(ev.supported))
    if mode == "require" and cols.size:
        rejected = "not_enriched" if evaluated else "insufficient_background"
        calls.reason = np.where(ev.supported, "enriched", np.where(calls.called, rejected, calls.reason))
        calls.called = ev.supported
        if not ev.supported.any():
            calls.summary["status"] = "no_enriched_candidates" if evaluated else "insufficient_background"
        calls.summary.update(called_barcodes=int(calls.called.sum()), called_umis=int(totals[calls.called].sum()))
