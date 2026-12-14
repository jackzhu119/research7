"""Check mean limits by maximizing the probability of a fixed observation.

For independent coordinates 0 <= X_i <= 1 define u = sum E[X_i]/n.
For an observed vector x and a fixed budget u <= m, write y_i for
min(E[X_i],x_i). At x_i>0 the atom probability cannot exceed y_i/x_i.
Independence bounds the joint atom by the product over positive x_i.
This is attainable by placing the other mass at zero and keeping zero
observations constant. Maximization over 0<=y_i<=x_i, sum y_i<=nm, gives
y_i=min(x_i,t): transferring a small amount from a larger coordinate
to a smaller unsaturated one increases their product. The same upper
bound follows for any competing vector z from log(z_i/y_i) <= z_i/y_i-1:
sum((z_i-y_i)/y_i) <= sum(z_i-y_i)/t <= 0 at a binding budget.
Zero budgets and budgets above the observation mean are immediate.

A deterministic lower confidence endpoint with error at most a cannot
exceed m at x when the largest atom is greater than a. Otherwise this
law would violate coverage. Let m decrease to the point where that
atom equals a. This yields a pointwise ceiling, with equality handled
by continuity. The ceiling itself is not used as a confidence rule.
For paired observations each success may retain the whole observed
pair, allowing arbitrary dependence within the participant.

Separately, independence and arithmetic-geometric mean give
E[prod X_i] <= u**n. Markov bounds the error of the product endpoint.
Use complements for upper tails. No assumption of identical laws.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product
from math import comb, prod


def _real(q):
    return D(q.numerator) / D(q.denominator)


def max_atom(x, m):
    """Exact probability and cost under a mean budget, in original order."""
    x = tuple(map(F, x))
    assert x and all(0 <= z <= 1 for z in x) and 0 <= m <= 1
    budget = len(x) * F(m)
    if sum(x) <= budget:
        return F(1), sum(x) / len(x)
    count = len(x)
    water = budget/count
    while True:
        above = sum(z > water for z in x)
        assert above > 0
        if above == count:
            break
        assert above < count
        count = above
        water = (budget-sum(z for z in x if z <= water))/count
    p = [water/z if z > water else F(1) for z in x]
    assert all(0 <= q <= 1 for q in p)
    cost = sum(z*q for z,q in zip(x,p))
    assert cost == budget
    return prod(p), cost/len(x)


def one_tail(values, a):
    """Reconstruct by direct products and monotone bisection, without sorting."""
    x = tuple(map(F, values))
    a = F(a)
    assert x and 0 < a < 1
    half = F(1, 2)
    mass, cost = max_atom(x, half)
    n = len(x)
    power = a * prod(x)
    with localcontext() as ctx:
        ctx.prec = 92
        level = _real(a)
        nonzero = [_real(z) for z in x if z]
        lower = _real(power) ** (D(1)/n) if power else D(0)
        def event(t):
            return prod((t/z for z in nonzero if t < z), start=D(1))
        left = D(0)
        right = D(1) if nonzero else D(0)
        for _ in range(264):
            t = (left+right)/2
            if event(t) < level:
                left = t
            else:
                right = t
        if nonzero:
            assert event(left) <= level <= event(right)
        cap = sum((min(z,right) for z in nonzero), D(0))/n
        strict = sum(prod((z/v for v in x if v > z),start=F(1)) > a for z in x if z)
        assert lower <= cap+D('1e-73')
        if abs(cap-D('0.5')) > D('1e-70'):
            assert (cap > D('0.5')) == (mass < a)
        if abs(lower-D('0.5')) > D('1e-70'):
            assert (lower > D('0.5')) == (power > half**n)
        assert power <= half**n or mass < a
        return lower,cap,strict,power > half**n,mass < a,mass,cost


def self_checks():
    assert max_atom([0, 1], F(1,8)) == (F(1,4), F(1,8))
    assert one_tail([1,1], F(1,4))[3:5] == (False, False)
    assert one_tail([0,0,0], F(1,40))[:3] == (0,0,0)
    assert one_tail([1,F(1,4),0], F(1,4))[2] == 1
    # Independently count the original test designs by multiplicities.
    vectors = laws = atoms = 0
    failures = []
    for a in (F(1,40), F(1,160)):
        for n in range(1,6):
            vectors += comb(n+3,3)
            if n > 4:
                continue
            valid = 0
            for i in range(n+1):
                for j in range(n-i+1):
                    for k in range(n-i-j+1):
                        if a**i * F(1,10)**j * F(1,2)**k >= a:
                            valid += comb(n,i)*comb(n-i,j)*comb(n-i-j,k)
            atoms += comb(n+3,3)*valid
            # Exact expectation and coverage by accumulating product masses.
            for probs in product((F(0),F(1,3),F(2,3),F(1)), repeat=n):
                laws += 1
                for flip in (False, True):
                    masses = {F(1):F(1)}
                    means = []
                    for i,q in enumerate(probs):
                        points = (F(i,10), 1-F(n-1-i,10))
                        if flip:
                            points = tuple(1-z for z in points)
                        new = {}
                        for z,w in zip(points,(1-q,q)):
                            for y,v in masses.items():
                                new[z*y] = new.get(z*y,0)+w*v
                        means.append(points[0]*(1-q)+points[1]*q)
                        masses = new
                    limit = (sum(means)/n)**n
                    assert sum(masses.values()) == 1
                    assert sum(z*w for z,w in masses.items()) == prod(means) <= limit
                    assert sum(v for z,v in masses.items() if a*z > limit) <= a
        for n in (17,27):
            # A shared fair coin violates the independence hypothesis.
            fail = sum(F(1,2) for v in (0,1) if one_tail([v]*n,a)[3])
            assert fail == F(1,2) > a
            failures.append([n,str(a),float(fail)])
    return dict(vector_tests=vectors, atom_tests=atoms, law_tests=laws,
                dependent_failure=failures)


if __name__ == '__main__':
    print(self_checks())
