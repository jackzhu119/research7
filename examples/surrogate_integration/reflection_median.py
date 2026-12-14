"""Independent evaluation of a shared-reflection relaxation for four draws."""
from decimal import Decimal as D, localcontext
from itertools import product
from squared_order import squared_bound


def median_cost(intervals):
    """Sum of distances to the intervals at an endpoint median.

    Twice the distance from t to [l,r] equals |t-l|+|t-r|-(r-l).
    A median of the pooled endpoints minimizes the sum. The nonsubtractive
    evaluation below gives exact zero for an intersection of intervals.
    """
    if not intervals:
        return D(0)
    t = sorted(v for lr in intervals for v in lr)[len(intervals)-1]
    return sum(max(D(0), l-t, t-r) for l,r in intervals)


def four(rows, length, num=0, den=1):
    """Return a joint relative lower bound, with decimal inputs.

    Stack the N common circular shifts of a unit-norm input as columns X.
    A real draw having equal bin outer products gives columns Y=XQ with Q
    orthogonal circulant (complete inactive frequencies with unit phases).
    X'Y and X'X have equal Frobenius norm. Squared norm of X'X is at least
    trace(X'X)^2/N=N. Columns of X'Y are permutations of each other. Each
    has squared length >=1, hence peak absolute entry A >= 1/sqrt(N).

    All signed reflected shifts have the same peak R against X since the
    group permutes columns up to sign. If the rematched vector is distance
    d away from one, a shift maximizing the larger peak and Cauchy give
    |A-R| <= d+E with E its rematching cost. Given common q, nonnegative
    reports a,e within eta of A,E after scaling by q,sqrt(q) respectively,
    L=(1/sqrt(N)-eta)/min(a) <= q. Multiply |q*a-R| <= d+sqrt(q)*e+2*eta
    by L/q. Then |L*a-L*R/q| <= d+sqrt(L)*e+2*eta. The same L*R/q must
    work for all reflected draws. The signed shift term follows separately
    from the squared distance inequality. Enumerate every assignment before
    optimizing the common scalar. No assignment identifies true orientation.
    """
    if len(rows)!=4 or not (0 <= num < den and length > 0):
        raise ValueError("Expected four reports and a valid allowance")
    if any(not x.is_finite() or x<0 for r in rows for x in r):
        raise ValueError("Invalid reported value")
    m, M = min(a for a,e in rows), max(a for a,e in rows)
    if M == 0:
        return D(0)
    eta = D(num)/den
    if not m or eta*eta*length >= 1:
        raise ValueError("Unsupported scale")
    L = (D(1)/D(length).sqrt()-eta)/m
    if L*M > 1+eta:
        raise ValueError("Incompatible peaks")
    shifted = [squared_bound(a,e,M,num,den) for a,e in rows]
    intervals = [(L*a-L.sqrt()*e-2*eta,L*a+L.sqrt()*e+2*eta) for a,e in rows]
    costs = []
    for reverse in product((False,True),repeat=4):
        fixed = sum(v for v,r in zip(shifted,reverse) if not r)
        free = [i for i,r in zip(intervals,reverse) if r]
        costs.append(fixed+median_cost(free))
    assert len(costs)==16
    return min(costs)/4


def synthetic():
    """Recover an additive example via independent component displacement."""
    with localcontext() as ctx:
        ctx.prec=60
        u,v = (1,2,5),(0,1,2,4,8)
        # Coprime periods allow both offsets to be fixed independently.
        # All values are positive, so negative signs cannot improve distance.
        def discrepancy(x):
            n=len(x)
            return min(sum((x[j]-x[(i-j)%n])**2 for j in range(n)) for i in range(n))
        energy = 5*sum(x*x for x in u)+3*sum(x*x for x in v)+2*sum(u)*sum(v)
        p,r = 5*discrepancy(u),3*discrepancy(v)
        aligned = [D(1)-D(loss)/(2*energy) for loss in (0,r,p,r+p)]
        # Only the two partial reflections have positive distance.
        actual = (D(min(p,r))/energy).sqrt()/2
        rows = [(a,D(0)) for a in aligned]
        bound = four(rows,15)
        assert 0 < bound <= actual
        assert four([rows[0],rows[-1]]*2,15)==0
        assert four([(D(0), D(0))]*4,15)==0
        assert abs(four([(a*9,e*3) for a,e in rows],15)-bound)<D('1e-48')
        return dict(length=15,computed=bound,actual=actual,alignments=aligned)


if __name__=="__main__":
    print(synthetic())
