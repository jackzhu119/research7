"""Lower bound on distance to all signed circular shifts and reflections."""
from math import dist, fsum, isfinite, sqrt


def joint_bound(rows, length, eta=0.0):
    """Bound the mean distance for one group of matched draws of one x.

    Use units of h = ||x|| > 0. Let y_j have the same bin outer products
    as x. Let v_j restore the levels of x in the order of y_j within rows.
    Write A_j for the maximal absolute normalized inner product over common
    circular shifts of x against y_j, E_j for ||y_j-v_j||/h. Each reported
    pair (a_j,e_j) admits the same q>0 within the stated diagnostic error:
          |A_j-q*a_j| <= eta, |E_j-sqrt(q)*e_j| <= eta.

    The normalized circular dot products are Fourier sums of coefficients
    with magnitudes p_k = ||X_k||^2/(length*h^2) for the unnormalized DFT.
    Here sum p_k=1, since equal outer products allow only a common phase
    at each active bin. Parseval gives rms = sqrt(sum p_k^2) >= 1/sqrt(length).
    Thus q lies between lo and hi below. No channel-specific shifts.

    For signed shifts the equal-norm distance of y_j is sqrt(2-2*A_j).
    Subtract E_j with the worst allowed scale to bound it for v_j.
    For signed reflected shifts every candidate has the SAME alignment R
    with x. The alignment function is 1-Lipschitz in units of h, being
    the maximum of linear functionals of unit norm. Therefore the distance
    from v_j to this second orbit is at least
          [q*abs(a_j-R/q)-sqrt(q)*e_j-2*eta]_+.
    For fixed R/q this positive part is nondecreasing in q. Once positive,
    the linear term grows faster than the square-root term. Relax q to lo.
    The result is distance from the shared t=lo*R/q to an interval. Take
    the smaller of that and the signed-shift bound for each draw.

    Allowing all real t enlarges the feasible set. Between consecutive
    interval endpoints each distance is affine, so the sum capped term
    by term is concave there. On the two exterior rays it cannot decrease
    going outwards. A minimum is attained at an endpoint. This is a joint
    lower bound, with no assertion that a minimizing t is attainable.
    Values computed in floating point. Zero is inconclusive.
    """
    rows = tuple(rows)
    if not rows or length < 1 or not 0 <= eta < 1/sqrt(length):
        raise ValueError("Invalid diagnostic setup")
    if any(z < 0 or not isfinite(z) for row in rows for z in row):
        raise ValueError("Invalid reported pair")
    amin = min(a for a, _ in rows)
    amax = max(a for a, _ in rows)
    if amax == 0:
        return 0.0  # Defined convention for an uninformative group.
    if amin == 0:
        raise ValueError("Incompatible partial-zero peak")
    lo = (1/sqrt(length)-eta)/amin
    hi = (1+eta)/amax
    if lo > hi:
        raise ValueError("Common scale excluded by Parseval")
    terms = []
    for a, e in rows:
        shift = max(0., sqrt(max(0., 2*(1-eta-(1+eta)*(a/amax)))) - sqrt(hi)*e - eta)
        radius = sqrt(lo)*e + 2*eta
        terms.append((lo*a-radius, lo*a+radius, shift))

    def total(t):
        return fsum(min(cap, max(left-t, t-right, 0.)) for left, right, cap in terms)
    return min(total(t) for p in terms for t in p[:2])/len(rows)


def check():
    # Coprime periods. Reflecting either component preserves the level
    # multiset by the Chinese remainder theorem. Non-DC spectra are disjoint.
    u, v = (1, 2, 5), (0, 1, 2, 4, 8)
    n = len(u)*len(v)
    signals = [tuple(u[i*s % len(u)] + v[i*t % len(v)] for i in range(n))
               for s in (1, -1) for t in (1, -1)]
    x = signals[0]
    norm2 = sum(z*z for z in x)
    def corr(y):
        return tuple(sum(y[j]*y[(j+k)%n] for j in range(n)) for k in range(n))
    assert all(sorted(y)==sorted(x) and corr(y)==corr(x) for y in signals)
    shifts = [tuple(s*x[(j+k)%n] for j in range(n)) for s in (1,-1) for k in range(n)]
    both = shifts + [g[::-1] for g in shifts]
    pairs = [(max(sum(a*b for a,b in zip(y,g)) for g in shifts)/norm2, 0.) for y in signals]
    actual = fsum(min(dist(y,g) for g in both) for y in signals)/(len(signals)*sqrt(norm2))
    value = joint_bound(pairs,n)
    assert 0 < value <= actual
    assert joint_bound([pairs[0], pairs[3]]*2,n)==0.
    assert joint_bound([pairs[3]]*4,n)==0.
    assert joint_bound([(0.,0.)]*4,n)==0.
    assert joint_bound([(a*4,e*2) for a,e in pairs],n)==value
    assert 0 <= joint_bound(pairs,n,1e-4) <= value
    return dict(length=n,computed=value,actual=actual,alignments=[a for a,e in pairs])


if __name__ == "__main__":
    print(check())
