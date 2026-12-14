"""Synthetic exact tests and independent second-moment computation."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations, product
from math import factorial

import numpy as np
from scipy.stats import rankdata
from pairing import block, sharp_variance, strict_energy


def enumeration(a, b, shared_class=False):
    # Enumerate all independent permutations modulo a common relabeling.
    n, fits, d = a.shape
    m = len(b)
    perms = list(permutations(range(d)))
    moments = [0, 0, 0]
    for p in product(perms, repeat=1 if shared_class else n+m-1):
        idx = [perms[0]]*n + [p[0]]*m if shared_class else [perms[0], *p]
        wins = 0
        for i, j, f, t in product(range(n), range(m), range(fits), range(d)):
            x = a[i, f, idx[i][t]]
            y = b[j, f, idx[n+j][t]]
            wins += int(x > y) + int(x >= y)
        moments[0] += 1
        moments[1] += wins
        moments[2] += wins**2
    N, s, q = moments
    z = 2*fits*n*m*d
    return N, Q(s, N*z), Q(q, N*z*z)-Q(s, N*z)**2


def alternate(a, b):
    """Independent pooled midranks and direct distinct-index product sums.

    For integer pair matrix K, an entry is selected with probability 1/d.
    Entries in different rows AND different columns are jointly selected
    with probability 1/(d*(d-1)). No double-centering in this calculation.
    """
    n, f, d = a.shape
    m = len(b)
    rankwins = 0
    for j in range(f):
        r = rankdata(np.r_[a[:, j, :].ravel(), b[:, j, :].ravel()], method='average')
        rankwins += int(2*r[:n*d].sum())-n*d*(n*d+1)
    pooled = Q(rankwins, 2*n*m*f*d*d)
    numerator = 0
    for x in a:
        k = np.zeros((m, d, d), dtype=np.int64)
        for j in range(f):
            u, v = x[j, None, :, None], b[:, j, None, :]
            k += np.where(u == v, 1, np.where(u < v, 0, 2))
        s = k.sum((1, 2))
        others = s[:, None, None]-k.sum(1, keepdims=True)-k.sum(2, keepdims=True)+k
        second = (d-1)*(k*k).sum((1, 2))+(k*others).sum((1, 2))
        numerator += int((d*second-(d-1)*s*s).sum())
    return pooled, Q(numerator, (2*n*m*f)**2 * d**4 * (d-1))


def tests():
    families = {}
    for d in range(2, 10):
        count = attained = 0
        for cuts in combinations_with_replacement(range(d+1), d):
            k = np.asarray(cuts, dtype=np.int64)
            h = (k[:, None] > np.arange(d)).astype(np.int64)
            j = np.eye(d, dtype=np.int64)*d - 1
            energy = Q(int(np.square(j@h@j).sum()), d**4)
            assert energy == strict_energy(cuts)
            assert energy <= Q(d*d-1, 12)
            attained += energy == Q(d*d-1, 12)
            count += 1
        assert count == factorial(2*d)//factorial(d)**2 and attained == 2
        families[d] = count
    # Every assignment from {0,1,2}, including ties and constant scores.
    tie_count = 0
    for d in (2, 3):
        for vals in product(range(3), repeat=2*d):
            a = np.asarray(vals[:d]).reshape(1, 1, d)
            b = np.asarray(vals[d:]).reshape(1, 1, d)
            res = block(a, b)
            _, mu, v = enumeration(a, b)
            assert (mu, v) == alternate(a, b) == (res['all_combinations'], res['variance'])
            tie_count += 1
    sums = 0
    rng = np.random.default_rng(872911)
    for n, m, f, d in [(2,2,2,3),(3,2,5,3),(2,2,1,4)]:
        a = rng.integers(0, 7, (n, f, d))
        b = rng.integers(0, 7, (m, f, d))
        actual = block(a, b)
        total, mu, v = enumeration(a, b)
        assert (mu, v) == alternate(a, b) == (actual['all_combinations'], actual['variance'])
        sums += total
    sharp = {}
    for d in [2, 3, 4, 8, 16, 32, 64]:
        a = np.tile(2*np.arange(d)+1, (2, 5, 1))
        b = np.tile(2*np.arange(d), (3, 5, 1))
        q = block(a, b)
        assert q['variance'] == sharp_variance(d)/6
        assert (q['all_combinations'], q['variance']) == alternate(a, b)
        sharp[d] = str(q['variance'])
    # Permuting all trials in the same class together breaks the 1/(n*m) reduction.
    a = np.tile([1, 3, 5, 7], (2, 5, 1))
    b = np.tile([0, 2, 4, 6], (3, 5, 1))
    _, _, shared = enumeration(a, b, shared_class=True)
    independent = block(a, b)['variance']
    assert shared == independent*6
    # Zero technical pairing variance can coexist with a large ranking-order effect.
    a = np.array([[[.51,.51,.51,.05]]])
    b = np.full((1, 1, 4), .5)
    ex = block(a, b)
    assert ex['variance'] == 0 and ex['matched'] == Q(3, 4) and a.mean() < b.mean()
    # Two identical fits share the draw. They cannot halve the variance.
    a = np.array([[[1,3,5,7]]])
    b = np.array([[[0,2,4,6]]])
    assert block(a,b) == block(np.repeat(a, 2, 1), np.repeat(b, 2, 1))
    # Opposite fits cancel all variation only when the draw is shared.
    anti = block(np.concatenate([a,-a],axis=1), np.concatenate([b,-b],axis=1))
    assert anti['variance'] == 0 and anti['matched'] == Q(1,2)
    return dict(opposite_fit_variance=str(anti['variance']), strict_families=families, strict_count=sum(families.values()),
                tie_inclusive_cases=tie_count, shared_trial_matchings=sums,
                attained_variance_2_by_3=sharp, common_class_variance=str(shared),
                independent_trial_variance=str(independent),
                zero_variance_nonzero_order=str(-ex['matched']), passed=True)


if __name__ == '__main__':
    import json
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    print(json.dumps(tests(), indent=2))
