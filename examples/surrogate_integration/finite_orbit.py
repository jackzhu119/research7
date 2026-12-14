"""Exact four-sample check on a fixed three-row exception.

Time points in a row are (8a+d,8-d,-8a+d,-8-d). The positive
interior Fourier vector has entries 16(a-i), and Nyquist is 4d.
Angles are represented by an integer pair p,q divided by its norm.
Cyclically advance the entire reference by cut positions, pair the
initial phases, then undo the advance on every comparison. A sorted
assignment in these reference coordinates breaks ties by the index
(t-cut) mod 4. The spectral step in aligned coordinates is unchanged,
since the translation factors cancel.

On the first-quadrant interval 1/4 < tan(theta) < 1/3, even positions
are the strict extremes. Indeed a+r-|1-ar| is at least its smaller
endpoint value for r in this interval, exceeding the required
(2|d|/8)*sqrt(1+r*r). The sign of 1-ar is positive, negative, negative
for the three rows. Thus the first ordering assigns b=1,-1,-1 in
the odd pairs instead of the three original b=1 values. The spectral
direction is the sum of (a-i b)(a+i), namely 60+20i, up to scale.
The first row now ties at its two odd times, despite strict initial
orders. At the next pass origins 0 and 1 assign b=-1 in that row,
giving 58+26i. Origins 2 and 3 keep b=1 and the tied state. Both
choices persist at their respective cuts.

A paired failure alone cannot prove inequality in distribution.
Use all formal first assignments as an outer set for the first
projection. If a direction is absent from an aligned outer image,
a positive-measure interval reaching it at a different origin proves
inequality of those aligned waveform laws. Inclusion gives no mass
guarantee. This test is confined to the four-sample construction.
"""
from functools import cmp_to_key
from math import gcd, atan, pi
from itertools import permutations, product

PARAMETERS=((3,1),(4,0),(6,0))
ROWS=tuple((8*a+d,8-d,-8*a+d,-8-d) for a,d in PARAMETERS)
TIED=(3,1)
OTHER=(29,13)


def primitive(p,q):
    m=gcd(p,q)
    return (p//m,q//m) if m else (1,0)


def overlap(rows):
    # Gaussian-integer evaluation of the unnormalized DFT inner product.
    p=q=0
    for y,x in zip(rows,ROWS):
        u,v=y[0]-y[2], y[3]-y[1]
        a,b=x[0]-x[2], x[3]-x[1]
        p+=u*a+v*b
        q+=v*a-u*b
    return primitive(p,q)


def sign_exact(a,b,n):
    """Sign of a+b sqrt(n), including exact ties."""
    if a*b>=0:
        return (a+b>0)-(a+b<0)
    diff=a*a-n*b*b
    return ((diff>0)-(diff<0))*(1 if a>0 else -1)


def step(direction,cut):
    p,q=direction
    denom=p*p+q*q
    assigned=[]
    ties=0
    for (a,d),values in zip(PARAMETERS,ROWS):
        x,y=8*(a*p+q),8*(p-a*q)
        u=(x,y,-x,-y)
        v=(d,-d,d,-d)
        def cmp(i,j):
            return sign_exact(u[i]-u[j],v[i]-v[j],denom)
        order=sorted([(cut+k)%4 for k in range(4)],key=cmp_to_key(cmp))
        ties+=sum(cmp(i,j)==0 for i,j in zip(order,order[1:]))
        vals=[0]*4
        for k,h in zip(order,sorted(values)):
            vals[k]=h
        assigned.append(vals)
    return overlap(assigned),ties


def outer():
    # No rank pattern is selected by its outcome.
    return {overlap(w) for w in product(*(permutations(row) for row in ROWS))}


def trace_set(directions, transitions):
    current=set(directions)
    history=[frozenset(current)]
    for _ in range(23):
        current={transitions[x][0] for x in current}
        history.append(frozenset(current))
    return history


def check():
    choices=outer()
    prob=(atan(1/3)-atan(1/4))/(2*pi)
    assert abs(prob-atan(1/13)/(2*pi))<1e-15
    for a,d in PARAMETERS:
        for p in (4,3):
            assert 8*(a*p+1-abs(p-a)) > 2*abs(d)*(p+1)
    result={}
    transitions=[]
    for cut in range(4):
        nxt={z:step(z,cut) for z in choices}
        assert all(x in choices for x,t in nxt.values())
        states=trace_set(choices,nxt)
        assert step((7,2),cut)==(TIED,0)
        expected=OTHER if cut<2 else TIED
        assert nxt[TIED]==(expected,1)
        assert nxt[expected][0]==expected
        result[str(cut)]=dict(first=TIED,second=expected,pass24=expected,
             n_by_pass=[len(s) for s in states],
             tied_possible_outer=[TIED in s for s in states],
             interval_mass_lower=prob)
        transitions.append(nxt)
    status={}
    for j in range(4):
        k=(j+1)%4
        def has_tie(i):
            return result[str(i)]['pass24']==TIED
        def excludes(i):
            return not result[str(i)]['tied_possible_outer'][-1]
        cert=(has_tie(j) and excludes(k)) or (has_tie(k) and excludes(j))
        status[str(j)]=dict(successor=k,different_on_interval=has_tie(j)!=has_tie(k),
                  aligned_laws_provably_different_by_atom=cert,
                  total_variation_lower_by_this_test=prob if cert else 0.)
    return choices,transitions,dict(formal_assignments=24**3,outer_directions=len(choices),
        directions_by_cut=result,adjacent=status,uniform_mass=prob)
