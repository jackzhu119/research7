"""Exact bounds on unsigned pair-credit changes for matched score lists."""
from functools import lru_cache
from fractions import Fraction
from itertools import combinations, product
from math import comb

import numpy as np


def weights(a, b):
    """Rows are matched repeats, columns are matched items.

    H(x) is 1 for x>0, 0 for x<0 and 1/2 at zero. The edge ij stores
    twice the sum of absolute changes in H for that pair. Reversing
    orientation complements both credits, leaving the edge unchanged.
    """
    a, b = np.asarray(a), np.asarray(b)
    assert a.ndim == 2 and a.shape == b.shape and 0 < len(a) <= 1000
    assert np.isfinite(a).all() and np.isfinite(b).all()

    def compare(x):
        hi = (x[:, :, None] > x[:, None, :]).astype(np.int8)
        return hi - hi.transpose(0, 2, 1)

    return np.abs(compare(a) - compare(b)).sum(axis=0, dtype=np.int32)


@lru_cache(maxsize=16)
def _bits(m):
    x = np.arange(1 << m, dtype=np.int32)[:, None]
    out = (x >> np.arange(m, dtype=np.int32)) & 1
    out.setflags(write=False)
    return out


def extrema(k):
    """Return minimum and maximum cut weights and count, never splits.

    Write a balanced indicator as z=(x,y), degree vector d=K1.
    Weight crossing the cut equals z'd-z'Kz. Split the vertices in
    half and combine all x,y of complementary sizes. Fixing one bit
    eliminates exactly the complement symmetry. Table lookups add the
    two parts of x'K_AB y. Integer products and sums are safe in int32
    since 4*n*n*max_entry <= 7,200,000 under the checks below.
    """
    k = np.asarray(k)
    n = len(k)
    assert n % 2 == 0 and 2 <= n <= 30 and k.shape == (n, n)
    assert k.dtype.kind in 'iu' and 0 <= k.min() <= k.max() <= 2000
    assert not k.diagonal().any() and np.array_equal(k, k.T)
    k = k.astype(np.int32)
    m = n // 2
    s = m // 2
    masks = _bits(m)
    size = masks.sum(axis=1)
    deg = k.sum(axis=1, dtype=np.int32)
    low = int(k.max()) * m * m
    high = count = 0

    def base(z, block, degree):
        return z @ degree - ((z @ block) * z).sum(axis=1, dtype=np.int32)

    for j in range(1, m + 1):
        x = masks[(size == j) & (masks[:, 0] == 1)]
        ids = np.flatnonzero(size == m - j)
        y = masks[ids]
        assert len(x) == comb(m - 1, j - 1) and len(y) == comb(m, m - j)
        left = base(x, k[:m, :m], deg[:m])
        right = base(y, k[m:, m:], deg[m:])
        lo = ids & ((1 << s) - 1)
        hi = ids >> s
        for i in range(0, len(x), 128):
            cross = 2 * (x[i:i+128] @ k[:m, m:])
            p = _bits(s) @ cross[:, :s].T
            q = _bits(m - s) @ cross[:, s:].T
            vals = p[lo] + q[hi]
            vals *= -1
            vals += left[None, i:i+128]
            vals += right[:, None]
            low = min(low, int(vals.min()))
            high = max(high, int(vals.max()))
            count += vals.size
    assert count == comb(n, m) // 2
    assert 0 <= low <= high <= int(k.max()) * m * m
    return low, high, count


def direction_floors(lower, signed):
    """If G+L >= lower and G-L=signed, both nonnegative, bound each.

    G and L are positive and negative mass in the SAME weighted pairs.
    The signed value is an already known difference in the same units.
    These bounds need not be sharp conditional on that difference.
    """
    u, v = Fraction(lower), Fraction(signed)
    assert 0 <= u <= 1 and abs(v) <= 1
    return max(Fraction(0), (u+v)/2), max(Fraction(0), (u-v)/2)


def synthetic():
    """Small tied and untied integer examples checked by direct enumeration."""
    rng = np.random.default_rng(641)
    examples = 0
    for n, repeats in product((2, 4, 6, 8, 10), (1, 3, 20)):
        a = rng.integers(-2, 3, size=(repeats, n))
        for b in (a, -a, np.zeros_like(a), rng.integers(-2, 3, size=a.shape)):
            k = weights(a, b)
            costs = []
            for left in combinations(range(n), n//2):
                raw = 0
                for i in left:
                    for j in range(n):
                        if j in left:
                            continue
                        for row, col in zip(a, b):
                            old = int(row[i] > row[j]) + int(row[i] >= row[j])
                            new = int(col[i] > col[j]) + int(col[i] >= col[j])
                            raw += abs(new-old)
                costs.append(raw)
            assert extrema(k) == (min(costs), max(costs), len(costs)//2)
            examples += 1
    assert direction_floors('1/3', '-1/6') == (Fraction(1,12), Fraction(1,4))
    assert direction_floors('1/10', '1/5') == (Fraction(3,20), Fraction(0))
    return examples
