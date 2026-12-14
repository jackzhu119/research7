"""Lower bounds after matching row amplitudes. Only artificial test inputs."""
from itertools import permutations, product
from math import dist, isfinite, sqrt


def order_bounds(pairs, eta=0.0):
    """Return bounds for all draws in one common normalization group.

    Let x and each y_j have the same nonzero Frobenius norm h. Denote
    max_k |<y_j, shift_k(x)>| / h**2 by A_j. The shift acts jointly
    across rows. For V_j obtained by reassigning x's levels in the order
    of each row of y_j, E_j = ||V_j-y_j|| / h is the distance between
    the two row-sorted arrays divided by h. All tie resolutions qualify.

    The reported nonnegative pairs (a_j, e_j) must admit a common q > 0
    such that |A_j - q*a_j| <= eta and |E_j - sqrt(q)*e_j| <= eta.
    A denominator s for the error and s**2 for the correlation gives
    q = (s/h)**2 in exact arithmetic. This includes a clipped s.

    For M = max_j a_j > 0, A_j <= 1 gives q <= (1+eta)/M.
    The distance of y_j to the signed shift orbit divided by h equals
    sqrt(2-2*A_j). Distance to a set is 1-Lipschitz. Subtract E_j and
    truncate at zero to bound the distance of V_j from below. Replacing
    q with its upper bound only decreases this lower bound. At least one
    entry is structurally zero. A zero bound is inconclusive. Reversal
    is outside the tested group. Rematching need not preserve spectra.

    The return values use ordinary floating-point evaluation. The error
    allowance is a hypothesis on the diagnostics, not a rounding proof.
    """
    rows = tuple(pairs)
    if not rows or not isfinite(eta) or eta < 0:
        raise ValueError("Invalid group or allowance")
    if any(not isfinite(z) or z < 0 for p in rows for z in p):
        raise ValueError("Diagnostics must be finite and nonnegative")
    peak = max(a for a, _ in rows)
    if peak == 0:
        return (0.0,) * len(rows)
    root = sqrt(1 + eta) / sqrt(peak)
    return tuple(max(0.0, sqrt(max(0.0, 2 * (1 - eta - (1 + eta) * (a / peak))))
                     - root * e - eta) for a, e in rows)


def self_test():
    """Enumerate toy signed permutations and check the actual distances."""
    x = (0, 1, 4, 2, 2)
    h = sqrt(sum(v*v for v in x))
    orbit = [tuple(s*v for v in x[k:]+x[:k])
             for k in range(len(x)) for s in (1, -1)]
    trials = 0
    for y in set(permutations(x)):
        for signs in product((1, -1), repeat=len(x)):
            w = tuple(v*s for v, s in zip(y, signs))
            a = max(sum(i*j for i, j in zip(w, g)) for g in orbit) / h**2
            e = dist(sorted(x), sorted(w)) / h
            ordered = sorted(range(len(w)), key=w.__getitem__)
            v = [0]*len(w)
            for i, value in zip(ordered, sorted(x)):
                v[i] = value
            actual = min(dist(v, g) for g in orbit) / h
            group = [(1., 0.), (a, e), (a, e), (1., 0.)]
            low = order_bounds(group)
            assert low[0] == low[3] == 0 and low[1] == low[2] <= actual + 1e-12
            assert order_bounds(group, 1e-4)[1] <= low[1]
            assert low == order_bounds([(c*4, d*2) for c, d in group])
            if w == x[::-1]:
                assert low[1] > 0 and abs(low[1]-actual) < 1e-12
            trials += 1
    assert order_bounds([(0., 0.)]*4) == (0.,)*4
    assert order_bounds([(0.75, 0.)]*4) == (0.,)*4
    assert trials == 1920
    return trials


if __name__ == "__main__":
    print(self_test())

