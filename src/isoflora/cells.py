"""Conservative cell candidates from unfiltered gene UMI totals."""
from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass
class Calls:
    rank: np.ndarray
    called: np.ndarray | None
    reason: np.ndarray
    summary: dict


def identifiers(path: Path) -> set[str]:
    """One ID per line. Do not strip sample prefixes or barcode suffixes."""
    ids = set()
    with path.open(encoding="utf-8") as f:
        for i, raw in enumerate(f, 1):
            key = raw.rstrip("\n\r")
            if not key:
                continue
            if key.strip() != key or "\t" in key or key in ids:
                raise ValueError(f"{path}:{i}: expected one unique ID per line, no header")
            ids.add(key)
    return ids


def _boundary(depth):
    """Return an observed cutoff or abstain. 'depth' is positive and descending."""
    n = len(depth)
    if not n:
        return None, "no_positive_counts", {}
    if n < 20:
        return None, "insufficient_barcodes", {}
    if depth[9] < 50:
        return None, "insufficient_depth", {}

    # Clean gaps: at least ten groups on both sides. Do not split tied depths.
    splits = np.flatnonzero(depth[:-1] > depth[1:]) + 1
    splits = splits[(splits >= 10) & (splits <= n - 10) & (depth[splits - 1] >= 10)]
    if splits.size:
        jump = depth[splits - 1] / depth[splits]
        best = jump.argmax()
        if jump[best] >= 3:
            r = int(splits[best])
            return int(depth[r-1]), "called", {
                "boundary": "gap", "transition_rank": r, "drop_fold": float(jump[best])
            }

    # Broader transitions: compare local log-log slopes to BOTH flanks.
    # Sample uniformly in log rank so the low-count tail cannot dominate.
    # The geometric means over +/- 5% of each rank suppress quantization noise.
    if n < 40:
        return None, "no_separation", {}
    ranks = np.unique(np.rint(np.geomspace(10, n / 4, 512)).astype(int))
    cumulative = np.r_[0.0, np.cumsum(np.log(depth))]

    def smooth(r):
        lo = np.maximum(0, np.ceil(r * .95).astype(int) - 1)
        hi = np.minimum(n, np.maximum(lo + 1, np.floor(r * 1.05).astype(int)))
        return (cumulative[hi] - cumulative[lo]) / (hi - lo)

    def decline(r):
        return smooth(r / 1.25) - smooth(r * 1.25)

    drop = decline(ranks)
    shoulder = np.maximum(decline(ranks / 3), decline(ranks * 3))
    upper = np.maximum(10, np.rint(ranks / 1.25).astype(int))
    ok = ((depth[upper-1] >= 10) & (drop >= np.log(2))
          & (drop - shoulder >= np.log(1.4)))
    if not ok.any():
        return None, "no_separation", {}
    best = np.where(ok, drop, -np.inf).argmax()
    return int(depth[upper[best] - 1]), "called", {
        "boundary": "rank_window", "transition_rank": int(ranks[best]),
        "drop_fold": float(np.exp(drop[best])), "flank_fold": float(np.exp(shoulder[best])),
    }


def call_cells(totals, cells, *, method="auto", min_umis=None, cell_list=None):
    """Infer candidates before gene/mitochondrial QC, in original column order."""
    values = np.asarray(totals)
    if values.shape == (0,):
        values = np.empty(0, dtype=np.int64)
    if (values.shape != (len(cells),) or values.dtype.kind not in "iu" or (values < 0).any()
            or len(set(cells)) != len(cells)):
        raise ValueError("Expected one nonnegative integer total per unique barcode")
    if (method == "list") != (cell_list is not None) or (method == "fixed") != (min_umis is not None):
        raise ValueError("Supply --cell-list only for list and --min-umis only for fixed")
    positive = values > 0
    depth = np.sort(values[positive])[::-1]
    rank = np.zeros(values.size, dtype=float)
    # In ascending order, equal values occupy positions [left, right).
    if depth.size:
        left = np.searchsorted(depth[::-1], values[positive])
        right = np.searchsorted(depth[::-1], values[positive], side="right")
        rank[positive] = depth.size - (left + right - 1) / 2
    threshold = None
    extra = {}
    if method == "off":
        status, called = "off", None
        reason = np.full(len(cells), "off")
    elif method == "list":
        supplied = identifiers(Path(cell_list))
        matched = np.array([c in supplied for c in cells], dtype=bool)
        if not matched.any():
            raise ValueError("No IDs in --cell-list match the matrix column IDs")
        called = positive & matched
        status = "called" if called.any() else "no_positive_matches"
        reason = np.where(matched, "listed", "not_listed")
        extra = {"listed_ids": len(supplied), "unobserved_ids": len(supplied) - int(matched.sum())}
    else:
        if method == "auto":
            threshold, status, extra = _boundary(depth)
        elif method == "fixed" and isinstance(min_umis, int) and min_umis > 0:
            threshold = min_umis
            status = "called" if np.any(values >= threshold) else "below_threshold"
        else:
            raise ValueError("Expected off, auto, list or fixed with a positive --min-umis")
        called = values >= threshold if threshold is not None else np.zeros(values.size, dtype=bool)
        reason = (np.where(called, "at_or_above_threshold", "below_threshold")
                  if threshold is not None else np.full(len(cells), status))
    if called is not None:
        reason = np.where(positive, reason, "zero_umis")
    return Calls(rank, called, reason, {
        "method": method, "status": status, "threshold_umis": threshold,
        "positive_barcodes": int(depth.size),
        "called_barcodes": int(called.sum()) if called is not None else None,
        "called_umis": int(values[called].sum()) if called is not None else None,
        **extra,
    })
