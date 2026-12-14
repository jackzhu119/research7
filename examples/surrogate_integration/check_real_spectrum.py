"""Independent real-coordinate checks of the restricted witnesses."""
import json
import math
import numpy as np
from real_spectrum import fixtures,spectral


def real_path(n,loc,t,lag,aux,obs):
    j = np.arange(n)
    c,s = np.cos(2*np.pi*j/n), np.sin(2*np.pi*j/n)
    if n==4:
        c,s = np.array([1,0,-1,0]), np.array([0,1,0,-1])
    # Read the impulse source location and destination independently.
    assert np.array_equal(np.argmax(aux==loc[:,None],axis=1),t)
    if n==500:
        assert np.array_equal(t,(7*loc+lag)%n)
        expect = np.where(j[None,:]==loc[:,None],(loc[:,None]+lag)%n,
                 np.where(j[None,:]==(loc[:,None]+lag)%n, loc[:,None],j[None,:]))
        assert np.array_equal(obs,expect)
    # Time signal (2/n) cos(2pi(t-ell)/n) after the indicated permutation.
    vals = c[(obs-loc[:,None])%n]
    re = np.sum(vals*c,axis=1)
    im = -np.sum(vals*s,axis=1)
    # At the first bin, before normalization, the reset coefficient
    # points along n^2 times the displaced impulse phase plus the
    # observed harmonic of the permuted row. Use an additional factor
    # n throughout to keep the four-sample inequalities integral.
    a = n**3*c[t]+2*re
    b = n**3*s[t]-2*im
    u = (t+lag)%n
    h = (c[t]-c[u])**2+(s[t]-s[u])**2
    dot = (c[t]-c[u])*a+(s[t]-s[u])*b
    if n==4:
        assert np.issubdtype(dot.dtype,np.integer)
        assert np.all(dot>0) and np.all(h>=2)
        assert np.all(4*(re**2+im**2)<=n*n)
    return (2*dot/np.hypot(a,b),h/2,2*re/n,2*im/n)


def certify(n):
    number,batches = 0,0
    low,slack,minimum = math.inf,math.inf,math.inf
    errors = dict(gap=0.,slope=0.,slope_formula=0.,gram=0.,quadrature=0.)
    for loc,t,lag,aux,obs in fixtures(n):
        if n==4:
            assert len(set(zip(map(tuple,aux),map(tuple,obs))))==24**2
            assert np.all(np.sort(aux)==np.arange(n))
            assert np.all(np.sort(obs)==np.arange(n))
        else:
            assert np.array_equal(loc,np.arange(n))
            assert lag==batches+1
        v = spectral(n,loc,t,lag,aux,obs)
        gap,slope,r,i = real_path(n,loc,t,lag,aux,obs)
        h = 2*math.sin(math.pi*lag/n)
        bound = 2*(h*h/2-h/n**2)/(1+1/n**2)
        assert bound>0 and min(gap)>0 and min(v['gap'])>0 and min(slope)>0
        assert max(abs(v['perturb']))<=1+1e-9
        assert v['minimum']>=1-1/n**2-1e-9
        minimum = min(minimum,v['minimum'])
        low = min(low,float(min(gap)),float(min(v['gap'])))
        slack = min(slack,float(min(gap))-bound,float(min(v['gap']))-bound)
        for key,x in (('gap',gap-v['gap']),('slope',slope-v['slope']),
                      ('slope_formula',slope-h*h/2),('gram',v['gram_error']),
                      ('quadrature',v['perturb']-(r+1j*i))):
            assert np.all(np.isfinite(x))
            errors[key] = max(errors[key],float(np.max(abs(x))))
        batches+=1
        number+=len(t)
    assert number==(6912 if n==4 else n*(n-1))
    assert max(errors.values())<=1e-9 and slack>=-1e-9
    return dict(n=n,checks=number,batches=batches,errors=errors,
                minimum_scaled_gap=low,min_slack=slack,minimum_normalized_overlap=minimum)


def limits():
    # Real outer products. Reversal preserves levels and negates Nyquist.
    # Editing only Nyquist negates it as well but changes the levels.
    n=500
    a=[n-1]+[-1]*(n-1)
    b=[v-2*(-1)**t for t,v in enumerate(a)]
    r=a[::-1]
    def ny(x):
        return sum(x[::2])-sum(x[1::2])
    assert sum(a)==sum(b)==sum(r)==0 and ny(a)==-ny(b)==-ny(r)==n
    assert sorted(r)==sorted(a) and sorted(a)!=sorted(b)
    assert (max(r),max(b))==(499,497)
    # The exact DFT of the edit vanishes at all interior bins by the
    # geometric sum. Multiplication by real channel scales keeps every
    # outer product real. This gives no statement on resulting scores.
    # The all-permutations condition need not hold for a fixed target.
    x=[1,0,-1,0]
    y=x[2:]+x[:2]
    f=lambda row:row[0]-row[2]
    assert all(row[1]==row[3] for row in (x,y))
    assert f(x)**2+f(x)*f(y)==0 and f(x)!=0
    return dict(n=n,reflected_max=max(r),isolated_max=max(b),
                formal_zero_overlap=True,reachable_claimed=False)


if __name__=='__main__':
    assert __debug__
    print(json.dumps(dict(witness=[certify(n) for n in (4,500)],
                          limitations=limits()),indent=2,allow_nan=False))
