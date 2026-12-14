"""Label-blind perturbation bound for averaging a fixed probability sequence."""
from fractions import Fraction as Q
from itertools import combinations
from math import lcm, sqrt


def reduction_error(n):
    """Conditional error of one implementation versus the exact average.

    Assume inputs in [0,1], round-to-nearest binary32 or better, finite
    outputs, and no overflow. An arbitrary binary reduction tree summing n
    inputs has depth <= n-1. Allow two further operations for division via
    reciprocal and multiplication. Each step has relative error <= u plus
    an absolute residual <= 2^-126, allowing small underflows. Each input
    is multiplied by at most n+1 factors (1+theta), |theta|<=u, whose
    product differs from 1 by <= (n+1)u/(1-(n+1)u). Nonnegativity makes
    this an absolute bound on the normalized sum as well. At n<=500,
    even allowing factor 2 for subsequent rounding and amplification n
    of a reciprocal residual, 2*(2*n+1)*2^-126 < 2^-110. Add 2u for
    decimal serialization and parsing, conditional on that error bound.
    No earlier part of the probability calculation is perturbed.
    """
    assert 1 <= n <= 500
    u = Q(1,2**24)
    assert 2*(2*n+1) < 2**16
    return (n+1)*u/(1-(n+1)*u) + 2*u + Q(1,2**110)


def movement(values, pair_total, d):
    """Each candidate score is within 2d of the stored decimal.

    Stored gaps exceeding 4d force both implementations to retain the
    same strict order. All remaining unordered pairs count as possible
    changes including same-class pairs and ties. A half-tie concordance
    changes by at most 1. No ranks are calculated and no ties redefined.
    """
    x = tuple(map(Q,values))
    assert d >= 0 and all(-d <= z <= 1+d for z in x)
    assert 0 < pair_total <= len(x)**2//4
    common = lcm(*(z.denominator for z in x))
    ints = [z.numerator*(common//z.denominator) for z in x]
    scale = 4*d*common
    radius = scale.numerator//scale.denominator
    count = sum(abs(i-j) <= radius for i,j in combinations(ints,2))
    return count,min(Q(1),Q(count,pair_total))


def propagation(w, critical):
    """Bound the perturbation of either descriptive t endpoint.

    If |change_i|<=w_i, the mean moves by at most mean(w). Centering
    is an orthogonal projection. The reverse triangle inequality bounds
    the change in sample SD by ||w||_2/sqrt(n-1). Preserve all entries.
    """
    n = len(w)
    assert n >= 2 and critical > 0 and all(0 <= z <= 1 for z in w)
    shift = sum(w,Q(0))/n
    return shift, float(shift)+critical*sqrt(float(sum(z*z for z in w)/(n*(n-1))))


def synthetic():
    d = reduction_error(500)
    assert 0 < 4*d < Q(1,1000)
    step = Q(1,2**120)
    assert movement([0,4*d],1,d)==(1,1)
    assert movement([0,4*d+step],1,d)==(0,0)
    assert movement([0,4*d-step],1,d)==(1,1)
    assert movement([1,1,1,1],4,d)==(6,1)
    assert movement([0,1,1,0],4,d)==(2,Q(1,2))
    x = [0,Q(1,2),Q(1,2)+4*d,4*d+step]
    assert movement(x,4,d)==movement([z+Q(1,4) for z in x],4,d)==(1,Q(1,4))
    assert propagation([Q(0),Q(0)],1)==(0,0)
    assert propagation([Q(0),Q(1)],2)[0]==Q(1,2)
    return True


if __name__ == '__main__':
    assert synthetic()
