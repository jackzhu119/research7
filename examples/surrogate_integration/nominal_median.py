"""Independent check for a lower-clipped denominator and a common reflection."""
from decimal import Decimal as D, localcontext
from itertools import product
from squared_order import squared_bound
from reflection_median import median_cost


def evaluate(rows, size, num, den):
    """Check all assignments using the same nominal scale across four draws.

    The exact denominator s=max(h,epsilon) for h=||x||>0 implies
    q=s^2/h^2 >= 1 even if clipping is active. The error budget eta=num/den
    must hold at this q, including any rounding of s. For normalized peak A
    and ordered error E the reports satisfy |A-qa|, |E-sqrt(q)e| <= eta.
    Equal bin outer products imply 1/sqrt(size) <= A <= 1 as obtained
    from the circulant Gram identity in reflection_median. Intersect all
    four admissible q intervals with [1,infinity) and call the left end L.

    Let u=R/q with R the common peak alignment of signed reflected copies.
    A distance d to such a copy after rematching must satisfy
        |a-u| <= (d+2 eta)/q + e/sqrt(q) <= (d+2 eta)/L + e/sqrt(L).
    Therefore the cost for any subset assigned to reflection is at least
    L times the minimum total distance from u to intervals centered at a
    with half-width 2 eta/L + e/sqrt(L). Nested intervals shrink as L grows.
    Their minimum total distance cannot decrease, and the factor L grows.
    The unreflected terms use the upper scale (1+eta)/max(a), unchanged.
    Each of the sixteen assignment costs is nondecreasing, hence so is
    their minimum. A tighter bound alone says nothing about how a decoder
    responds to the signal.
    """
    if len(rows)!=4 or size<=0 or not 0<=num<den or num*num*size>=den*den:
        raise ValueError("Expected four pairs and a valid error allowance")
    if any(not v.is_finite() or v<0 for pair in rows for v in pair):
        raise ValueError("Invalid diagnostic")
    peak = max(a for a,e in rows)
    if not peak:
        return D(0)  # no information by convention
    if any(a==0 for a,e in rows):
        return None
    eta = D(num)/den
    floor = D(size).sqrt().normalize()
    L = max([D(1)] + [(1/floor-eta)/a for a,e in rows])
    if any(L*a > 1+eta for a,e in rows):
        return None
    s = L.sqrt()
    widths = [2*eta/L+e/s for a,e in rows]
    spans = [(a-w,a+w) for (a,e),w in zip(rows,widths)]
    caps = [squared_bound(a,e,peak,num,den) for a,e in rows]
    costs = []
    for choices in product((False,True), repeat=4):
        u = [span for span,reverse in zip(spans,choices) if reverse]
        v = sum(cap for cap,reverse in zip(caps,choices) if not reverse)
        costs.append(v + L*median_cost(u))
    assert len(costs)==16
    return min(costs)/4


def check():
    # Artificial diagnostics test the interval arithmetic only.
    with localcontext() as ctx:
        ctx.prec = 60
        rows = [(D(a),D(e)) for a,e in [('1','0'),('.8','.1'),('.5','.1'),('.5','.1')]]
        assert evaluate(rows,500,0,1)==D('.025')
        assert evaluate(rows[:2]*2,500,0,1)==0
        assert evaluate([(D(0),D(0))]*4,500,0,1)==0
        assert evaluate([(D('1.00001'),D(0))]*4,500,0,1) is None
        assert evaluate([(D('1.00001'),D(0))]*4,500,1,50000)==0
        assert evaluate([(D('.01'),D(0))]*4,500,0,1)==0
        assert evaluate([(D('.001'),D(0))]+rows[1:],500,0,1) is None
        return True


if __name__ == "__main__":
    check()
