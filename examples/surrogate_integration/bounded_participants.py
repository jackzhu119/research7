"""One-sided constraints on the mean of independent bounded observations.

Each observation may have a different law. Write u = sum E[X_i]/n.
Independence and AM-GM give E[prod X_i] <= u**n. Hence for fixed a
in (0,1), L(X) = (a prod X_i)**(1/n) exceeds u with probability at
most a. If u=0 all X_i are zero almost surely. Apply to 1-X for
the other tail. The estimand is still an arithmetic mean.

A separate limitation holds at any fixed vector x. Set X_i=x_i with
probability p_i and zero otherwise, independently. Any deterministic,
uniformly valid lower endpoint at x must be at most sum p_i x_i/n
when prod p_i > a. Continuity in p extends the constraint to equality.
This argument also works for paired vectors by keeping both values
together at each success, and replacing both with zero on failure.

The smallest such ceiling B uses p_i=1 at x_i=0, else min(1,t/x_i),
with t chosen for prod p_i=a unless all x_i=0. To see optimality,
let y_i=-log p_i. Minimize sum x_i exp(-y_i) at y_i>=0, sum y_i<=-log a.
Adding t times the sum constraint gives the stated coordinate minima,
and the constraint binds. Thus B = sum min(t,x_i)/n. It is a pointwise
obstruction, not a confidence procedure. No physical support restrictions
are imposed beyond the unit interval. Common-law samples could permit
other conclusions. Tail comparisons below use exact rational arithmetic.
"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import exp, fsum, log, prod


def _root(values, a):
    if not all(values):
        return 0.0
    logs = [log(float(x)) if float(x) else log(x.numerator) - log(x.denominator)
            for x in (*values, a)]
    return exp(fsum(logs) / len(values))


def lower(data, tail):
    """Exact comparisons against 1/2 and numerical values in [0,1]."""
    x = tuple(sorted(map(Q, data), reverse=True))
    n, a = len(x), Q(tail)
    if not n or not 0 < a < 1 or not 0 <= x[-1] <= x[0] <= 1:
        raise ValueError("Expected a nonempty unit vector and a tail in (0,1)")
    L = _root(x, a)
    above = a * prod(x) > Q(1, 2)**n
    if x[0] == 0:
        return dict(lower=0., ceiling=0., active=0, half_lower=False,
                    half_ceiling=False)
    power = a
    for k, value in enumerate(x, 1):
        power *= value
        if k == n or power >= x[k]**k:
            break
    assert 0 < power <= x[k-1]**k
    fixed = sum(x[k:], Q())
    t = _root(x[:k], a)
    B = (float(fixed) + k*t)/n
    room = (Q(n, 2) - fixed)/k
    possible = room <= 0 or power > room**k
    assert not above or possible
    assert L <= B + 1e-13 and B <= float(sum(x)/n)*_root([Q(1)]*n, a) + 1e-13
    return dict(lower=L, ceiling=B, active=k, half_lower=above,
                half_ceiling=possible)


def bounds(values, tail):
    x = tuple(map(Q, values))
    left = lower(x, tail)
    right = lower([1-z for z in x], tail)
    return dict(interval=[left['lower'], 1-right['lower']],
                lower_ceiling=left['ceiling'], upper_floor=1-right['ceiling'],
                counts=[left['active'], right['active']],
                lower_above_half=left['half_lower'],
                ceiling_above_half=left['half_ceiling'])


def self_test():
    grid = (Q(0), Q(1, 3), Q(2, 3), Q(1))
    sizes, laws, atoms, shared = 0, 0, 0, []
    for tail in (Q(1, 40), Q(1, 160)):
        for n in range(1, 6):
            for x in combinations_with_replacement(grid, n):
                b = bounds(x, tail)
                assert b == bounds(x[::-1], tail)
                assert b['interval'][0] <= float(sum(x)/n) <= b['interval'][1]
                assert b['lower_ceiling'] <= b['upper_floor'] + 1e-13
                if x[0] == x[-1]:
                    assert abs(b['interval'][0] - b['lower_ceiling']) < 1e-13
                # Every product-law witness must dominate the minimized
                # ceiling. Include atoms at zero and saturated probabilities.
                if n <= 4:
                    for p in product((tail, Q(1,10), Q(1,2), Q(1)), repeat=n):
                        if prod(p) >= tail:
                            m = sum(q*z for q,z in zip(p,x))/n
                            assert b['lower_ceiling'] <= float(m)+1e-13
                            atoms += 1
                sizes += 1
        for n in range(1, 5):
            # Independent, nonidentical two-point laws including atoms at 0 and 1.
            support = [(Q(i, 10), Q(1)-Q(n-i-1, 10)) for i in range(n)]
            outcomes = []
            for bits in product((0, 1), repeat=n):
                x = [v[j] for v,j in zip(support,bits)]
                outcomes.append((bits, tail*prod(x), tail*prod(1-z for z in x)))
            for p in product(grid, repeat=n):
                mu = sum((1-q)*lo+q*hi for q,(lo,hi) in zip(p,support))/n
                lo, hi = mu**n, (1-mu)**n
                failures = [Q(), Q()]
                mass = Q()
                for bits, left, right in outcomes:
                    w = prod(q if b else 1-q for b,q in zip(bits,p))
                    mass += w
                    failures[0] += w*(left > lo)
                    failures[1] += w*(right > hi)
                assert mass == 1 and max(failures) <= tail
                laws += 1
        # If every observation is the same fair coin, all ones occur with
        # probability 1/2. That violates the independent product guarantee.
        for n in (17, 27):
            assert lower([1]*n, tail)['half_lower'] and Q(1,2) > tail
            shared.append([n, str(tail), 0.5])
    assert not lower([1,1], Q(1,4))['half_ceiling']
    assert lower([0,1],Q(1,4))['ceiling'] == 0.125
    return dict(vector_tests=sizes, atom_tests=atoms, law_tests=laws, dependent_failure=shared)


if __name__ == '__main__':
    print(self_test())
