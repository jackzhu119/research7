"""Finite independence checks for bounded pair averages on balanced blocks.

Each vertex has one random vector. Coordinates within it can be dependent.
Every summand sees two vertices. Thus a central moment of even order 2r
uses at most 4r vertices per monomial. Work under the product law for
that moment only. Center each edge before averaging over matchings.
All demonstrations use artificial binary variables.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import factorial, lcm


def log_bounds(value, terms=48):
    """Rational bounds for log(value), value >= 1, using binary reduction."""
    value = F(value)
    if value < 1 or terms < 1:
        raise ValueError("positive series required")
    shifts = 0
    while value >= 2:
        shifts += 1
        value /= 2

    def series(x):
        z = (x - 1) / (x + 1)
        lo = 2 * sum(z**(2*j+1) / (2*j+1) for j in range(terms))
        rem = 2 * z**(2*terms+1) / ((2*terms+1) * (1 - z*z))
        return lo, lo + rem
    return tuple(shifts*a + b for a,b in zip(series(F(2)),series(value)))


def upper_root(q, degree, bits=160):
    """Smallest multiple of 2**(-bits) with the specified power at least q."""
    if q < 0 or degree < 1 or bits < 1:
        raise ValueError("invalid root")
    if not q:
        return F(0)
    scale = 1 << bits
    lo, hi = 0, scale
    target = q.numerator * scale**degree

    def sufficient(m):
        return m**degree * q.denominator >= target
    while not sufficient(hi):
        hi *= 2
    while hi-lo > 1:
        mid = (lo + hi)//2
        if sufficient(mid):
            hi = mid
        else:
            lo = mid
    assert not sufficient(hi-1) and sufficient(hi)
    return F(hi, scale)


def certificate(v, span, risk):
    """Two-sided Markov radius from a fixed, risk-only even moment."""
    assert v > 0 and span > 0 and 0 < risk < 1
    lower, upper = log_bounds(2 / F(risk))
    r = lower.numerator // lower.denominator + 1
    assert r-1 < lower <= upper < r
    moment = 2 * factorial(r) * (v * span**2 / 2)**r
    rad = upper_root(moment / risk, 2*r)
    return dict(degree=2*r, vertices=4*r, upper_moment=str(moment),
                radius_power=str(moment/risk), radius=str(rad))


def parity_example():
    """An even-parity law on eight bits is seven-wise independent."""
    laws = {'full': [], 'even': []}
    for b in product((0,1),repeat=8):
        p, q = sum(b[:4]), sum(b[4:])
        # Ordered levels for strict scores are L0 between R0 and R1, then L1.
        strict = F(p*(4-q),16)
        tied = F(1,2) + F(p-q,8)
        laws['full'].append((strict,tied))
        if (p+q)%2 == 0:
            laws['even'].append((strict,tied))
    out = {}
    for key,vals in laws.items():
        out[key] = {}
        for ix,kind in enumerate(('strict','tied')):
            xs = [x[ix] for x in vals]
            mu = sum(xs) / len(xs)
            cm = [sum((x-mu)**j for x in xs)/len(xs) for j in range(1,5)]
            out[key][kind] = [str(x) for x in [mu,*cm]]
    for k in ('strict','tied'):
        assert out['even'][k][:4] == out['full'][k][:4]
    assert out['even']['strict'][4] != out['full']['strict'][4]
    return out


def unequal_example(degree):
    """Verify conditional centering at every vertex state for two matchings."""
    p = (F(1,5),F(3,4),F(2,5),F(1,3))
    means = [(p[0]*(1-p[2+k]) + p[1]*(1-p[3-k]))/2 for k in range(2)]
    assert means[0] != means[1]
    lhs = rhs = baseline = F(0)
    for bits in product((0,1),repeat=4):
        prob = F(1)
        for bit,pi in zip(bits,p):
            prob *= pi if bit else 1-pi
        a,b,c,d = bits
        matches = [F(a*(1-c)+b*(1-d),2),F(a*(1-d)+b*(1-c),2)]
        value = F((a+b)*(2-c-d),4)
        centered = value - sum(means)/2
        terms = [x-mu for x,mu in zip(matches,means)]
        assert sum(terms)/2 == centered
        upper = sum(x**degree for x in terms)/2
        assert centered**degree <= upper
        lhs += prob * centered**degree
        rhs += prob * upper
        baseline += prob * centered
    assert baseline == 0 and 0 < lhs < rhs
    return dict(means=[str(x) for x in means], moment=str(lhs), bound=str(rhs))


def affine_histogram(weights):
    """Exact absolute deviations for a three-wise independent synthetic law.

    Use independent uniform coefficients of an affine bit. Columns (1,i)
    for three distinct binary addresses are linearly independent. Adding a
    fixed bit per address leaves that property intact. In each block the
    two sides encode their bits in opposite directions. Half-tie credit
    makes the centered statistic half the weighted sign sum.
    """
    if len(weights)<16 or sum(weights)!=1 or min(weights)<=0:
        raise ValueError("expected normalized positive rational weights")
    size = 1 << (len(weights)-1).bit_length()
    scale = lcm(*(w.denominator for w in weights))
    a = [0]*size
    for i,w in enumerate(weights):
        flip = ((i & 3)==3) ^ ((i & 12)==12)
        a[i] = (-1 if flip else 1) * int(w*scale)
    stride = 1
    while stride < size:
        for p in range(0,size,2*stride):
            for u in range(p,p+stride):
                v = u+stride
                a[u],a[v] = a[u]+a[v],a[u]-a[v]
        stride *= 2
    # Both values of the intercept give the same magnitude, opposite signs.
    hist = Counter()
    for coefficient in a:
        hist[F(abs(coefficient),2*scale)] += 2
    assert sum(hist.values()) == 2*size
    variance = sum(x*x*n for x,n in hist.items())/(2*size)
    assert variance == sum(w*w for w in weights)/4
    return hist, min(F(abs(x),2*scale) for x in a[:16]), variance


def exceedances(hist, lo_power, hi_power, degree, risk):
    """Compare strictly, with a certified enclosure of a powered radius."""
    low = sum(n for x,n in hist.items() if x**degree > hi_power)
    high = sum(n for x,n in hist.items() if x**degree > lo_power)
    assert low == high and not low%2
    prob = F(low,sum(hist.values()))
    return dict(two_sided=low, per_side=low//2, probability=str(prob),
                exceeds_entry_risk=prob>risk)
