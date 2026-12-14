"""Independent verification by a squared inequality for a signed-shift bound."""
from decimal import Decimal as D, localcontext
from itertools import combinations

ZERO = D(0)


def squared_bound(a, e, m, n, d):
    """High precision relative bound for one draw, eta=n/d.

    Let h be the common norm of the nonzero input and the projected draw.
    For a candidate relative distance r to a signed shift after restoring
    levels, the triangle inequality requires
        2 - 2 A <= (r + E)**2.
    Here A is maximum normalized absolute circular inner product and E
    is normalized sorted discrepancy. A common q across draws relates the
    reported a,e to A,E with additive error at most eta in each:
        A <= q*a + eta, E <= sqrt(q)*e + eta, q*m <= 1 + eta,
    with m the largest reported a. Relax both errors at their upper ends.
    Multiplication by d**2*m gives T <= (r*d*sqrt(m)+sqrt(U)+sqrt(W))**2.
    A strictly positive bound requires T-U-W > 2*sqrt(U*W).
    Rationalize twice for the smallest admissible r in this relaxation.
    Inputs are decimal scalars. An uninformative m gives zero by convention.
    """
    if not (0 <= a <= m and e >= 0 and 0 <= n < d):
        raise ValueError("Invalid inputs")
    if not m:
        return ZERO
    T = 2*d*((d-n)*m - (d+n)*a)
    U = d*(d+n)*e*e
    W = n*n*m
    b = T-U-W
    gap = b*b - 4*U*W
    if b <= 0 or gap <= 0:
        return ZERO
    u, w = U.sqrt(), W.sqrt()
    result = gap / ((b+2*u*w)*(T.sqrt()+u+w)*d*m.sqrt())
    assert abs((d*m.sqrt()*result+u+w)**2 - T) <= D('1e-40')*max(T, D(1))
    return result


def t_critical(n):
    """Invert the exact two-sided Student tail with the regularized beta."""
    import mpmath as mp
    nu = n-1
    with mp.workdps(55):
        lo, hi = mp.mpf(0), mp.mpf(16)
        def tail(x):
            return mp.betainc(mp.mpf(nu)/2, mp.mpf('0.5'), 0, nu/(nu+x*x), regularized=True)
        assert tail(hi) < mp.mpf('0.05') < tail(lo)
        for _ in range(165):
            mid = (hi+lo)/2
            if tail(mid) > mp.mpf('0.05'):
                lo = mid
            else:
                hi = mid
        return D(str((lo+hi)/2))


def people_stats(xs):
    n = len(xs)
    center = sum(xs)/n
    sd = (sum((x-y)**2 for x,y in combinations(xs, 2))/(n*(n-1))).sqrt()
    rad = t_critical(n)*sd / D(n).sqrt()
    return dict(n=n, mean=center, sd=sd, t95=[center-rad, center+rad],
                minimum=min(xs), maximum=max(xs), zero_people=xs.count(0))


def check():
    with localcontext() as ctx:
        ctx.prec = 60
        assert squared_bound(D(0), D(0), D(0), 0, 1) == 0
        assert squared_bound(D('0.5'), D(1), D(1), 0, 1) == 0
        assert squared_bound(D('0.5'), D('0.25'), D(1), 0, 1) == D('0.75')
        assert squared_bound(D(2), D('0.5'), D(4), 0, 1) == D('0.75')
        assert 0 < squared_bound(D(2), D('0.5'), D(4), 1, 100) < D('0.75')
        assert abs(t_critical(3)-(D(722)/39).sqrt()) < D('1e-14')


if __name__ == "__main__":
    check()
