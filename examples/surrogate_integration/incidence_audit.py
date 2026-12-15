"""Independent proof and numerical certification for random pair comparisons.

Each independent input vector is a vertex. It may contain dependent
draws and fitted outputs. With independent draws one may instead use a
vertex for each item and draw. Edge e has weight a_e >= 0, sum a_e = 1.
Its credit X_e in [0,1] depends only on the two incident vectors.
Let h be the greatest incident weight sum and put b_e = a_e/h.

For any nonnegative g_e on these pairs,
    E product_e g_e**b_e <= product_e (E g_e)**b_e.
Indeed, integrate one vertex, keeping all others fixed. Holder applied
to incident factors, with residual weight 1-sum b_e on the constant 1,
replaces each g_e by its integral over that vertex. Other factors are
unchanged. The vertex inputs have a product law, so iteration proves
the inequality, including cases of unequal edge expectations.

Take g_e = exp(t X_e), S = sum a_e X_e and p = E S. For any real t
the [0,1] chord on each edge followed by weighted AM-GM gives
    E exp(t S/h) <= (1-p+p exp(t))**(1/h).
Minimizing the exponential Markov bound with
t = log(x(1-p)/(p(1-x))) gives exp(-KL(x,p)/h) on the appropriate
side of p. Values at 0 and 1 follow by taking limits. No independence
of edges sharing a vertex is required.

Per person choose the smaller direction in expectation for the proof
alone, with deterministic tie breaking. The mean of the resulting
observations is S. Its expectation is theta = average min(E G_i,E F_i).
The average bound on observed min(G_i,F_i) is at most S, including
when the direction observed to be smaller differs from the fixed one.
Also 2 theta <= E D for D = average(G_i + F_i). Use the observed
ceiling on D for the upper endpoint, then divide that endpoint by two.
Both inverses increase in their observation: the partial derivatives
of KL(x,p) with respect to x and p have opposite signs on either side
of x=p. Thus these substitutions are conservative. No inference about
future individual comparisons or participant sampling follows.
"""
from fractions import Fraction as Q
from functools import lru_cache
import mpmath as mp


def _series(y):
    # 1 <= y <= 2. All terms nonnegative. Bound the tail geometrically.
    assert 1 <= y <= 2
    r = (y-1)/(y+1)
    assert 0 <= r <= Q(1,3)
    terms = 80
    r2 = r*r
    s = Q(0)
    for j in reversed(range(terms)):
        s = Q(2, 2*j+1) + r2*s
    lower = r*s
    return lower, lower+2*r**(2*terms+1)/((2*terms+1)*(1-r2))


@lru_cache(None)
def logs(q):
    """Certify log(q) via powers of two and an exact rational series."""
    assert isinstance(q,Q) and q>0
    shift = q.numerator.bit_length()-q.denominator.bit_length()
    x = q/Q(2)**shift
    if x < 1:
        shift -= 1
        x *= 2
    l,u = _series(x)
    a,b = _series(Q(2))
    return l+min(a*shift,b*shift),u+max(a*shift,b*shift)


def residual(x,p,h,alpha):
    """Enclose KL(x,p) + h log(alpha)."""
    assert 0 < p < 1 and 0 < x < 1
    a = logs(x/p)
    b = logs((1-x)/(1-p))
    c = logs(alpha)
    return tuple(x*a[j] + (1-x)*b[j] + h*c[j] for j in (0,1))


def endpoint(x,h,alpha,lower,depth=148):
    """Propose a rational point by log-odds inversion and certify both signs.

    p(t) = x exp(t) / (1-x+x exp(t)). Substitution gives
    KL(x,p(t)) = log(1-x+x exp(t)) - x*t.
    Only the proposal uses transcendental floating-point operations.
    The outer grid cell is accepted only with both rational certificates.
    """
    assert all(isinstance(q,Q) and 0<q<1 for q in (x,h,alpha))
    with mp.workdps(105):
        def real(v):
            return mp.mpf(v.numerator)/v.denominator
        v=real(x)
        goal=-real(h)*mp.log(real(alpha))
        s=-1 if lower else 1
        def gap(t):
            return mp.log1p(v*mp.expm1(s*t))-v*s*t-goal
        start,end=mp.mpf(0),mp.mpf(1)
        while gap(end)<0:
            end *= 2
        for _ in range(246):
            middle=(start+end)/2
            if gap(middle)<0:
                start=middle
            else:
                end=middle
        odds=v*mp.exp(s*(start+end)/2)/(1-v)
        p=odds/(1+odds)
        stride=(x if lower else 1-x)/(2**depth)
        index=int(mp.ceil(s*(p-v)/real(stride)))
    assert 0 < index < 2**depth
    out=x+s*index*stride
    inside=out-s*stride
    out_min,out_max=residual(x,out,h,alpha)
    in_min,in_max=residual(x,inside,h,alpha)
    assert out_min>0>in_max
    assert max(out_max-out_min,in_max-in_min)<Q(1,2**218)
    return out


def check_dependency(alpha):
    # A single Bernoulli switch couples all 200 synthetic items. One
    # class occupies the lowest and highest quarters, the other the
    # middle half. Reversing all scores changes every opposite-class
    # comparison, half in each direction. Any balanced cut has the same
    # unsigned cost. The lower bound survives even if classes are hidden.
    left=list(range(50,150))
    right=list(range(50))+list(range(150,200))
    p=Q(1,8)
    outcomes=[]
    for switch in (0,1):
        scale=1-2*switch
        changes=[int(scale*r>scale*l)-int(r>l) for r in right for l in left]
        outcomes.append(tuple(Q(changes.count(k),len(changes)) for k in (-1,1)))
    assert outcomes==[(0,0),(Q(1,2),Q(1,2))]
    val=min((1-p)*a+p*b for a,b in zip(*outcomes))
    nominal=endpoint(Q(1,2),Q(1,100),alpha,True)
    assert nominal>val and p>8*alpha
    return val,p,nominal


def square_tests():
    # Four independent bits, two per side. Sum out each side by its
    # number of ones so no joint bit configurations are needed.
    def law(a,b):
        return ((1-a)*(1-b),a*(1-b)+b*(1-a),a*b)
    A=law(Q(1,7),Q(2,5))
    B=law(Q(1,4),Q(5,6))
    checks=0
    for formula in (lambda i,j: 4*(i+j-i*j),
                    lambda i,j: 2*(i+j),
                    lambda i,j: 2*i*(2-j)):
        poly=[Q(0)]*9
        for i,u in enumerate(A):
            for j,v in enumerate(B):
                poly[formula(i,j)] += u*v
        assert sum(poly)==1
        mu=sum(k*p for k,p in enumerate(poly))/8
        for b in (Q(1,3),Q(1,2),Q(1),Q(2),Q(3)):
            assert sum(c*b**k for k,c in enumerate(poly)) <= (1+mu*(b**4-1))**2
            checks+=1
    return checks
