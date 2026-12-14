"""Independent exact arithmetic for joint marginal and spectrum checks.

For ambient generic coordinates a zero-lag mixed product first forces
a common permutation. Indeed P^T Q fixes constants. Its compression
to the zero-sum space is the identity only if P=Q. A directed lag-one
product forces P to commute with one-step advance on that subspace
and on constants, hence everywhere. The image of one site then fixes
the entire shift. For the real outer-product coordinates the rows
can still coincide at any centered vector. Equality of two differently
permuted copies in the zero-lag Cauchy bound would require the two
permutations to agree. The unrestricted single-row quadratic form
at lag one fixes the cycle adjacency, whose automorphisms are rotations
and reflections. Conjugation preserves exactly real outer products.
A polynomial discrepancy with a nonzero witness has null zero set in
the ambient coordinates. In the separate real-bin parameterization
the discrepancies are finite trigonometric polynomials with polynomial
coefficients. Slice successively in each variable to obtain the same
null-set conclusion. The exceptional set remains null after the finite
union over permutations. Nonzero signed Nyquist keeps even translation
or reflection offsets.

For the positional examples every distinct directed edge occupies one
binary place i+n*j. In the duplicate-row case zero lag achieves the
norm bound. Each undirected ring edge occupies one place 2^i+2^j.
Centering only subtracts constants common to compared lag sums.
This proves the counts without generating all permutation tuples.
"""
from itertools import combinations, product
from math import factorial, gcd, isfinite, sqrt
import json


def coords(x):
    return x[0]+x[2],x[0]-x[2],x[1]-x[3]


def forms(x,y):
    p,u,v=x
    q,r,s=y
    return 2*p*q+u*r+v*s,-2*p*p,-2*p*q+u*s-v*r


def quotient(x,axis):
    for pair in combinations(x,2):
        a,b=pair
        c,d=[i for i in x if i not in pair]
        # A simultaneous advance by two fixes the first difference
        # sign. In the real case also quotient out reflection.
        for h,k in product((1,) if axis else (-1,1),
                           (1,) if axis==2 else (-1,1)):
            yield a+b,h*(a-b),k*(c-d)


def margin(real):
    x=(-270,-262,-214,746) if real else (-11,-7,1,17)
    y=x if real else (-4365,-4305,-3345,12015)
    assert sum(x)==sum(y)==0
    total=sum(t*t for t in x+y)
    a,b=coords(x),coords(y)
    f=forms(a,b)
    best=None
    count=zeros=0
    for u,v in product(quotient(x,2 if real else 1),quotient(y,0)):
        m=max(abs(i-j) for i,j in zip(f,forms(u,v)))
        d=max(abs(u[0]-a[0]),abs(v[0]-b[0]))
        squared=max(m*m,4*total*d*d)
        count+=1
        if squared==0:
            zeros+=1
        elif best is None or squared<best:
            best=squared
    assert zeros==1 and count*(4 if real else 2)==576
    return sqrt(best)/(2*total)


def arrays(perturb):
    # The common factor is 500 after perturbation. The integer impulse
    # has height 125. Removing twice its quarter-frequency projection
    # adds a correction that repeats every four samples.
    residues=((0,357,70,219),(276,109,38,383),(204,25,442,103))
    ramps=((37,0),(29,17),(48,23))
    x,y=[],[]
    for c,(w,(a,b)) in enumerate(zip(residues,ramps)):
        assert gcd(a,125)==1 and len({z%4 for z in w})==4
        def value(t):
            j,i=divmod(t,4)
            b0=16*((a*j+b)%125-62)-sum(w)
            return b0+4*w[i]
        raw=[value(t) for t in range(500)]
        shifted=[value(t^2) for t in range(500)]
        assert len(set(raw))==500 and set(raw)==set(shifted)
        if perturb:
            raw=[500*u for u in raw]
            shifted=[500*u for u in shifted]
            if c==0:
                for t in range(500):
                    impulse=125*((t==0)-(t==1))
                    raw[t]+=impulse
                    shifted[t]+=impulse+(-1,1,1,-1)[t%4]
        assert sum(raw)==sum(shifted)==0
        assert len(set(raw))==len(set(shifted))==500
        assert sum(raw[::2])==sum(shifted[::2])
        x.append(raw)
        y.append(shifted)
    # Outside multiples of 125 a permuted ramp has coefficient modulus
    # >=125/2 by the differentiated geometric sum. Block replication
    # contributes |1-z^4|/|1-z| >= sin(pi/125) >= 2/125.
    # The factor 16 leaves a lower bound of 16 before perturbation.
    scale=500 if perturb else 1
    assert 16*125*2*scale//(2*125)>(250 if perturb else 0) and gcd(37,125)==1
    assert sum(x[0][::2])!=0
    def quarter(row):
        v=[sum(row[i::4]) for i in range(4)]
        return v[0]-v[2],v[3]-v[1]
    (h,k),(m,n)=map(quarter,x[:2])
    assert h*n!=k*m
    assert all(quarter(v)==tuple(-z for z in quarter(u)) for u,v in zip(x,y))
    return x,y


def packed(x,y):
    # Coefficients become unsigned after the offset. A base larger than
    # the largest possible circular coefficient prevents any carry.
    n=len(x[0])
    bias=max(abs(z) for row in x+y for z in row)+1
    bits=(4*n*bias*bias).bit_length()
    mask=(1<<bits)-1
    modulus=(1<<(n*bits))-1
    def pack(row):
        return sum((u+bias)<<(bits*j) for j,u in enumerate(row))
    def pairs(z):
        return [(pack(v),pack(v[:1]+v[:0:-1])) for v in z]
    a,b=pairs(x),pairs(y)
    for i,j in product(range(3),repeat=2):
        assert (a[i][0]*a[j][1]-b[i][0]*b[j][1])%modulus==0
    norm=sum(u*u for row in x for u in row)
    assert norm==sum(u*u for row in y for u in row)
    dist=[]
    for o in (1,0):
        encoded=[v[0]*u[o]%modulus for u,v in zip(a,b)]
        peak=max(abs(sum((v>>(bits*k))&mask for v in encoded)-3*n*bias*bias)
                 for k in range(n))
        dist.append(2*(norm-peak))
    return norm,dist


def verify(path):
    assert __debug__
    saved=json.loads(path.read_text())
    assert saved['passed'] and len(saved['small'])==4
    assert {(z['n'],z['real_bins']) for z in saved['small']}==set(product((4,6),(False,True)))
    margins=[]
    for z in saved['small']:
        n,real=z['n'],z['real_bins']
        assert z['tested']==factorial(n)**2
        assert z['matched']==n*(1+real)==2*z['matched_signed']
        if n==4:
            m=margin(real)
            assert m>0 and abs(z['target_delta']-m)<=2e-13
            margins.append(m)
    records=[]
    for k,perturb in [('example',False),('perturbation',True)]:
        x,y=arrays(perturb)
        norm,dist=packed(x,y)
        # Unperturbed levels have gap >=4. At scale 500, the changes
        # are <=126, preserving the order. Four entries of each block
        # differ by +/- (125*indicator(block=0)-1) after matching.
        mismatch=4*(124**2+124) if perturb else 0
        assert sum((u[t^2]-v[t])**2 for u,v in zip(x,y) for t in range(500))==mismatch
        w=saved[k]
        assert w['sorted_squared']==mismatch and w['norm_squared']==norm
        assert w['orbit_squared']==dist and min(dist)>0 and w['ordered_lags']==4500
        values=[sqrt(z/norm) for z in [mismatch]+dist]
        assert len(w['relative_orbit'])==2
        diff=[abs(a-b) for a,b in zip(values,[w['relative_sorted']]+w['relative_orbit'])]
        assert all(q<=2e-13 for q in diff)
        assert set(w['errors'])=={'action','gram','stable_bins','distance_squared_0','distance_squared_1'}
        assert all(isfinite(e) and 0<=e<=1e-10 for e in w['errors'].values())
        records.append(dict(perturbed=perturb,sorted_squared=mismatch,norm_squared=norm,
            signed_orbit_squared=dist,relative_sorted=values[0],nearest_signed_orbit=min(values[1:]),
            max_relative_value_difference=max(diff)))
    assert records[1]['sorted_squared']<=8*125**2
    for d,e in zip(records[0]['signed_orbit_squared'],records[1]['signed_orbit_squared']):
        assert abs(sqrt(e)-500*sqrt(d))<=250*sqrt(2)
    return dict(passed=True,positive_margins=margins,results=records,lag_identities=9000,
                scope='Exact arithmetic and a perturbation. Attainment by an iterative projection is separate.')


if __name__=='__main__':
    from pathlib import Path
    import sys
    print(json.dumps(verify(Path(sys.argv[1])),indent=2,allow_nan=False))
