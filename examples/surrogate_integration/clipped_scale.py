"""What clipping the normalization from below implies for a reflection test."""
from math import fsum, isfinite, sqrt


def clipped_scale_bound(rows, length, eta=0.0):
    """Joint bound for a rematched order and the signed dihedral orbit.

    All distances are divided by the input Frobenius norm h. Assume the
    input is nonzero, all draws preserve the bin outer products, and the
    reported alignment a and rematching error e satisfy
       |A - q a| <= eta, |E - sqrt(q) e| <= eta.
    Here A is peak absolute inner product with the signed shift orbit and
    E is distance to the order-preserving level rematch in these units.
    The hypothesis applies at q = (max(h,epsilon)/h)**2 with a common
    epsilon >= 0, including denominator and diagnostic rounding in eta.

    By Parseval and Cauchy, 1/sqrt(length) <= A <= 1. Thus the common q
    is between L = max(1,(1/sqrt(length)-eta)/min(a)) and H=(1+eta)/max(a).
    Relative to the scale-free relaxation, only the 1 in L is new.
    It follows from the direction of clipping. No assumption of inactive
    clipping is necessary. Use H only for the unreflected distance bound.

    For a signed reflection the absolute alignment is a common R. For
    r = R/q the lower bound on distance to this class is
       [L |a-r| - sqrt(L) e - 2 eta]_+.
    In fact the alignment is 1-Lipschitz and the display at q follows by
    two applications of the triangle inequality. Replacing q by a lower
    L is conservative. At each r this cost is nondecreasing with L since
    it is L times [|a-r| - e/sqrt(L) - 2 eta/L]_+. Capping each term by
    the unreflected bound, summing and minimizing preserve that ordering.
    Use the same relaxation over all r as in joint_reflection. Between
    interval endpoints the capped terms are concave, and exterior rays
    give no smaller minimum. The two group bounds concern one distance.
    Their difference measures looseness, never a change of signal.

    Returns None for incompatible reports. All-zero peaks receive zero
    by convention. The result is conditional on the supplied error model.
    """
    if not rows or length < 1 or not 0 <= eta < 1/sqrt(length):
        raise ValueError("Invalid setup")
    if any(x < 0 or not isfinite(x) for row in rows for x in row):
        raise ValueError("Invalid pair")
    low = min(a for a,e in rows)
    high = max(a for a,e in rows)
    if high == 0:
        return 0.
    if low == 0:
        return None
    lo = max(1., (1/sqrt(length)-eta)/low)
    hi = (1+eta)/high
    if lo > hi:
        return None
    edges = []
    for a,e in rows:
        cap = max(0., sqrt(max(0.,2*(1-eta-(1+eta)*(a/high)))) - sqrt(hi)*e - eta)
        width = sqrt(lo)*e+2*eta
        edges.append((lo*a-width, lo*a+width, cap))
    return min(fsum(min(cap,max(0.,left-t,t-right)) for left,right,cap in edges)
               for interval in edges for t in interval[:2])/len(rows)


def self_test():
    # Algebraic reports only. No assumption of simultaneous attainability.
    # The high-alignment draw has a zero cap. The other three intervals at
    # L=1 have centers 0.8,0.5,0.5 and widths 0.1. Their minimum total
    # is 0.1. At L=1/(sqrt(500)*0.5) they intersect.
    rows = [(1.,0.),(.8,.1),(.5,.1),(.5,.1)]
    assert abs(clipped_scale_bound(rows,500)-.025)<1e-14
    assert .3/sqrt(.5*sqrt(500))<.2
    assert clipped_scale_bound([rows[0],rows[1]]*2,500)==0
    assert clipped_scale_bound([(0.,0.)]*4,500)==0
    assert clipped_scale_bound([(1.01,0.)]*4,500) is None
    assert clipped_scale_bound([(1.00001,0.)]*4,500,.00002)==0
    assert clipped_scale_bound([(.01,.01)]*4,500)==0
    return True


if __name__ == "__main__":
    print(self_test())
