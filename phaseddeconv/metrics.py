"""
Exact, tie-safe evaluation metrics and multiple-testing calibration utilities.
Matches sklearn.metrics.roc_auc_score and average_precision_score under arbitrary ties.
"""

import numpy as np


def auroc_and_auprc(y_true, y_score):
    """
    Compute exact tie-collapsed AUROC, step-function AUPRC (average precision),
    and best F1 across all unique score thresholds.
    """
    y_true = np.asarray(y_true, dtype=np.int64)
    y_score = np.asarray(y_score, dtype=np.float64)
    n_pos = int(y_true.sum())
    n_neg = len(y_true) - n_pos
    if n_pos == 0 or n_neg == 0:
        return 0.0, 0.0, 0.0

    # Sort descending by score; collapse identical scores into single unique thresholds!
    order = np.argsort(-y_score, kind="mergesort")
    ys = y_true[order]
    sc = y_score[order]

    # Indices where score changes (last index of each tied block)
    distinct = np.where(np.diff(sc) != 0)[0]
    thr_idx = np.r_[distinct, len(sc) - 1]

    tps = np.cumsum(ys)[thr_idx].astype(np.float64)
    fps = (1 + thr_idx - tps).astype(np.float64)

    # Exact ROC trapezoid with origin (0, 0)
    tpr = np.r_[0.0, tps / n_pos]
    fpr = np.r_[0.0, fps / n_neg]
    auroc = float(np.sum((fpr[1:] - fpr[:-1]) * (tpr[1:] + tpr[:-1]) * 0.5))

    # Exact step-function Average Precision: sum_k (R_k - R_{k-1}) * P_k
    rec = np.r_[0.0, tps / n_pos]
    prec = tps / np.maximum(tps + fps, 1.0)
    auprc = float(np.sum((rec[1:] - rec[:-1]) * prec))

    # Best F1 across unique thresholds
    f1s = 2.0 * prec * rec[1:] / np.maximum(prec + rec[1:], 1e-12)
    best_f1 = float(np.max(f1s)) if len(f1s) > 0 else 0.0
    return auroc, auprc, best_f1


def bh_fdr(pvals):
    """Exact Benjamini-Hochberg adjusted q-values preserving input order."""
    p = np.asarray(pvals, dtype=np.float64)
    n = len(p)
    if n == 0:
        return np.array([], dtype=np.float64)
    order = np.argsort(p, kind="mergesort")
    ranked = p[order]
    q = ranked * n / np.arange(1, n + 1, dtype=np.float64)
    # Enforce monotonicity from right to left
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(n, dtype=np.float64)
    out[order] = q
    return out


def pearson_spearman_mae_bias(y_pred, y_true):
    """Return (pearson_r, spearman_rho, mae, bias) with bias = mean(pred - true)."""
    x = np.asarray(y_pred, dtype=np.float64)
    y = np.asarray(y_true, dtype=np.float64)
    if len(x) < 3:
        return 0.0, 0.0, 0.0, 0.0
    mae = float(np.mean(np.abs(x - y)))
    bias = float(np.mean(x - y))
    if np.std(x) < 1e-12 or np.std(y) < 1e-12:
        return 0.0, 0.0, mae, bias
    r = float(np.corrcoef(x, y)[0, 1])
    # Average-rank Spearman for tie accuracy
    rx = _avg_ranks(x)
    ry = _avg_ranks(y)
    rho = float(np.corrcoef(rx, ry)[0, 1])
    return r, rho, mae, bias


def _avg_ranks(arr):
    n = len(arr)
    order = np.argsort(arr, kind="mergesort")
    ranks = np.empty(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and arr[order[j + 1]] == arr[order[i]]:
            j += 1
        avg_r = 0.5 * (i + j) + 1.0
        ranks[order[i : j + 1]] = avg_r
        i = j + 1
    return ranks
