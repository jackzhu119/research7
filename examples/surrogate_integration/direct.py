"""Independent check by pair counts and off-diagonal probability products."""
import numpy as np

def _wins(p, q):
    return ((p > q).sum() + 0.5*(p == q).sum()) / p.size

def direct(y, x, s):
    x = np.array(x, dtype=float)
    z = np.array(s, dtype=float)
    y = np.asarray(y, int)
    n, k = z.shape
    i, j = np.where((y[:,None] == 1) & (y[None,:] == 0))
    a = _wins(x[i], x[j])
    totals = z.sum(axis=1)
    b = _wins(totals[i], totals[j])
    c = _wins(z[i], z[j])
    zz = z - y[:,None]
    rr, tt = np.triu_indices(k, k=1)
    u = (zz[:,rr]*zz[:,tt]).mean()
    v = ((zz[:,rr]-zz[:,tt])**2).mean()/2
    orig = (x-y)@(x-y)/n
    return dict(intact=a, integrated=b, randomized=c, residual=a-b, order_effect=b-c,
                total=a-c, brier_intact=orig, brier_integrated=np.square(zz.sum(1)/k).mean(),
                brier_randomized=np.square(zz).mean(), brier_draw_variance=v,
                brier_limit_minus_intact=u-orig)

def verify(y, x, s):
    out = direct(y, x, s)
    for name, width in (("panel",8), ("half",16)):
        for j in range(32//width):
            out[f"residual_{name}{j+1}"] = direct(y,x,s[:,j*width:(j+1)*width])["residual"]
    return out
