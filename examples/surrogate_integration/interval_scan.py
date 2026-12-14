"""Independent exact checks for the final temporal reduction only."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import isqrt, comb


def error_bound():
    """Allow a tree of additions, a division or reciprocal/multiply and text IO.

    Each term of the exact mean lies in [0,1] before division. Expanding
    the tree, its coefficient has <=501 multiplicative errors bounded by u.
    The extremal deviations are bounded by g below, verified over rationals.
    R bounds the sum of propagated additive residuals before normalization.
    For a rounded reciprocal the absolute residual can multiply the whole
    computed sum S. Account for this separately in the two possible paths.
    """
    n = 500
    u, h = Q(1,2**24), Q(1,2**126)
    g = Q(501, 2**24-501)
    assert (1+u)**501-1 <= g and 1-(1-u)**501 <= g
    R = (n-1)*h*(1+u)**(n-1)
    S = n*(1+u)**(n-1)+R
    division = R*(1+u)/n + h
    reciprocal = R*(1+u)**2/n + S*h*(1+u) + h
    reserve = Q(1,2**110)
    assert max(division,reciprocal) < reserve
    return g + reserve + 2*u


def overlap_count(seq, d):
    """Count intersecting closed intervals around the reported decimals.

    If a stored decimal and each candidate final score have errors <=d
    relative to the same real mean, both scores are in [decimal-2d,
    decimal+2d]. Disjoint intervals force the same strict comparison.
    Include all ties and all same-class pairs. For sorted interval centers,
    the active previous intervals form a suffix. Each intersection is
    counted once, at the larger center. No class label enters the count.
    """
    x = sorted(seq)
    first = total = 0
    for j,right in enumerate(x):
        while first < j and x[first]+2*d < right-2*d:
            first += 1
        total += j-first
    return total


def critical_square_bounds(df):
    """Exact bracketing of the square of the two-sided t critical value.

    For T with even df, z=T/sqrt(df+T^2) has density proportional to
    (1-z^2)^(df/2-1) on (-1,1). Integrate the even polynomial exactly on
    [0,z]. Its ratio to the integral on [0,1] must be 19/20 by symmetry.
    """
    assert df >= 2 and df%2==0
    k = df//2-1
    coeff = [Q((-1)**i*comb(k,i),2*i+1) for i in range(k+1)]
    def integral(z):
        v = Q(0)
        for c in reversed(coeff):
            v = v*z*z+c
        return v*z
    goal = Q(19,20)*integral(Q(1))
    low,high = Q(0),Q(1)
    for _ in range(132):
        mid = (low+high)/2
        if integral(mid) < goal:
            low = mid
        else:
            high = mid
    assert integral(low) <= goal <= integral(high)
    left,right = (df*x*x/(1-x*x) for x in (low,high))
    assert 0 < left <= right and right-left < Q(1,2**116)
    return left,right


def upper_sqrt(value):
    assert value >= 0
    base = 2**120
    floor = isqrt(value.numerator*base*base//value.denominator)
    if Q(floor,base)**2 < value:
        floor += 1
    result = Q(floor,base)
    assert result**2 >= value
    return result


def endpoint_bound(widths, critical_sq_hi):
    """Movement of mean and either descriptive t endpoint.

    Sample SD equals the norm of all pair differences divided by
    sqrt(n(n-1)). By the reverse triangle inequality its movement is
    bounded using sum_{i<j}(e_i-e_j)^2 = n sum e_i^2 - (sum e_i)^2
    <= n sum widths_i^2, with e the unknown changes per person.
    This transfers a numerical bound, not population coverage.
    """
    n = len(widths)
    assert n>1 and all(0 <= w <= 1 for w in widths)
    mean = sum(widths,Q())/n
    extra = upper_sqrt(critical_sq_hi*sum(w*w for w in widths)/(n*(n-1)))
    return mean,mean+extra


def synthetic():
    d = error_bound()
    h = Q(1,2**128)
    grid = [Q(0),4*d-h,4*d,4*d+h,8*d,Q(1)]
    cases = 0
    for n in range(2,7):
        for points in combinations_with_replacement(grid,n):
            expected = sum(abs(a-b) <= 4*d for j,a in enumerate(points) for b in points[j+1:])
            assert overlap_count(reversed(points),d) == expected
            cases += 1
    # For df=2 the transformed variable is uniform.
    a,b = critical_square_bounds(2)
    assert a <= Q(722,39) <= b
    assert endpoint_bound([Q(0),Q(0)],b)==(0,0)
    assert upper_sqrt(Q(1,4))==Q(1,2)
    return cases
