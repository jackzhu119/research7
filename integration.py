"""Paired finite-draw diagnostics. A block is one person, model and condition."""
import numpy as np
from scipy.stats import rankdata

def _auc(y, scores):
    """One AUROC for every column. Ties count one half."""
    r = rankdata(scores, method="average", axis=0)
    n = y.sum()
    return (r[y].sum(axis=0) - n * (n+1) / 2) / (n * (len(y)-n))

def block(label, intact, panel):
    """Input layout: physical trials by independent surrogate draws."""
    y = np.asarray(label)
    x, z = (np.asarray(v, dtype=np.float64) for v in (intact, panel))
    if (y.ndim != 1 or x.shape != y.shape or z.ndim != 2 or z.shape[0] != len(y)
            or not np.array_equal(np.unique(y), [0, 1]) or z.shape[1] < 2):
        raise ValueError("Both labels and at least two draws are required")
    if any(not np.isfinite(v).all() or v.min() < 0 or v.max() > 1 for v in (x, z)):
        raise ValueError("Expected finite probabilities")
    y = y.astype(bool)
    mu = z.mean(1)
    a, b = _auc(y, np.column_stack((x, mu)))
    draws = _auc(y, z)
    c = draws.mean()
    variance = z.var(axis=1, ddof=1).mean()
    b0 = np.mean((x-y)**2)
    bm = np.mean((mu-y)**2)
    br = np.mean((z-y[:, None])**2)
    return dict(intact=a, integrated=b, randomized=c, residual=a-b, order_effect=b-c,
                total=a-c, brier_intact=b0, brier_integrated=bm, brier_randomized=br,
                brier_draw_variance=variance, brier_limit_minus_intact=bm-variance/z.shape[1]-b0)

def diagnostics(y, x, z):
    if z.shape[1] != 32:
        raise ValueError("Expected four non-overlapping panels of eight draws")
    d = block(y, x, z)
    for j, panel in enumerate(np.split(z, 4, axis=1)):
        d[f"residual_panel{j+1}"] = block(y, x, panel)["residual"]
    for j, panel in enumerate(np.split(z, 2, axis=1)):
        d[f"residual_half{j+1}"] = block(y, x, panel)["residual"]
    return d
