"""Conditional tail inversion for weighted comparisons with shared items.

In each block, the complete balanced bipartite comparison graph is the
union of m matchings of m edges. The statistic S is the run-weighted
average over these matchings. Assume independent items, arbitrary joint
dependence within an item, and a fixed [0,1] contribution per edge as a
function of its two random item vectors. All other inputs are fixed.

Let w be the weight of a single pair within one matching, h=max w.
For t of either sign, apply Holder's inequality to exp(t*S/h) over
the matching choices. This bounds its log expectation by the average
log moment generating function of the matching totals. Each matching
uses disjoint inputs, so for an edge X with mean p the log term is

  log E exp(t*w*X/h) <= (w/h) log E exp(t*X)
                      <= (w/h) log(1-p+p exp(t)).

The first inequality is convexity in t, the second is the chord on
[0,1]. Concavity in p after averaging over matchings and weights gives
log E exp(t*S/h) <= log(1-mu+mu exp(t))/h, with mu=E S. Centering at
a common mean for each matching would need an extra assumption.
Chernoff optimization gives the binary relative entropy tail.

For nonnegative paired changes G_i,F_i, put theta=mean_i min(E G_i,E F_i).
In the proof only, take the direction with smaller conditional expectation
for each i, resolving equality deterministically. Its aggregate S has
mean theta. Any observed lower bound on mean_i min(G_i,F_i) is <= S.
The lower limit is monotone in this observation. Also 2 theta <= E D
for D=mean_i(G_i+F_i). An observed upper bound on D gives a conservative
upper limit by monotonicity. This needs G+F<=1 per edge. It does not
bound the probability of a reversal for every individual or identify
which direction has the smaller expected contribution.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product


def real(q):
    return Decimal(q.numerator) / Decimal(q.denominator)


def entropy(x, p):
    assert 0 <= x <= 1 and 0 < p < 1
    return ((x * (x/p).ln() if x else Decimal(0)) +
            ((1-x) * ((1-x)/(1-p)).ln() if x < 1 else Decimal(0)))


def invert(obs, h, risk, lower):
    """Return the outer endpoint as a rational, using a fixed binary grid."""
    assert 0 <= obs <= 1 and 0 < h <= 1 and 0 < risk < 1
    if (lower and obs==0) or (not lower and obs==1):
        return obs
    with localcontext() as ctx:
        ctx.prec=85
        x=real(obs)
        target=-real(h)*real(risk).ln()
        outer=F(0 if lower else 1)
        inner=obs
        for _ in range(148):
            q=(outer+inner)/2
            if entropy(x,real(q))>target:
                outer=q
            else:
                inner=q
        assert abs(outer-inner) <= F(1,2**148)
        assert entropy(x,real(outer))>target>=entropy(x,real(inner))
        return outer


def interval(lo, hi, h, risk):
    assert 0 <= 2*lo <= hi <= 1
    lower=invert(lo,h,risk,True)
    upper=invert(hi,h,risk,False)/2
    assert 0 <= lower <= lo <= hi/2 <= upper <= F(1,2)
    return lower,upper


def artificial():
    # Two disjoint matchings of a square. The edge laws are heterogeneous.
    # Choose t=log(b^4) and h=1/2. This choice makes all
    # exponents integers for the half-credit contributions.
    probabilities=[F(1,7),F(2,5),F(1,4),F(5,6)]
    examples=0
    for kind in range(3):
        laws=[]
        for bits in product((0,1),repeat=4):
            mass=F(1)
            for p,x in zip(probabilities,bits):
                mass*=p if x else 1-p
            units=0
            for i,j in product(range(2),range(2,4)):
                u,v=bits[i],bits[j]
                units+=(2*(u!=v),u+v,2*(u>v))[kind]
            laws.append((mass,units))
        assert sum(p for p,_ in laws)==1
        mu=sum(p*k for p,k in laws)/8
        for base in (F(1,3),F(1,2),F(1),F(2),F(3)):
            moment=sum(p*base**k for p,k in laws)
            assert moment <= (1-mu+mu*base**4)**2
            examples+=1
    return examples


def shared_switch():
    # Independent items are essential. All blocks share a single switch.
    # Before activation the two arms agree. Upon activation half of the
    # comparisons gain one and the rest lose one in every block. Thus the
    # observed smaller direction is 1/2, but its expectation is 1/16.
    # A balanced graph realizes this with two equal sets of positive items
    # crossing a common negative score in opposite directions.
    probability=F(1,8)
    truth=probability/2
    observed=F(1,2)
    invalid=invert(observed,F(1,100),F(1,160),True)
    assert invalid>truth and probability>F(1,20)
    return dict(true_mean=str(truth),probability=str(probability),
                invalid_lower=str(invalid),trial_independence_violated=True)
