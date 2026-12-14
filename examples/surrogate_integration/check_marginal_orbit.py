"""Integer permutation tests and independent cyclic correlation checks."""
from itertools import permutations
from math import sqrt, factorial
import numpy as np
from marginal_orbit import fixed_examples,statistics


def centered(powers):
    values=[1<<k for k in powers]
    return np.asarray([len(values)*v-sum(values) for v in values],dtype=object)


def small(n,real):
    # Python integers avoid overflow. With unrelated rows, cross-products
    # have distinct binary places i+n*j and give directed edge labels.
    # For identical rows, products have places 2^i+2^j, identifying
    # unordered edges. Centering leaves the comparisons unchanged.
    idx=range(n)
    x=centered([1<<i for i in idx] if real else idx)
    y=x.copy() if real else centered([n*i for i in idx])
    orders=list(permutations(idx))
    p=np.array(orders)
    u,v=x[p],y[p]
    alt=np.array([(-1)**i for i in idx],dtype=object)
    u1=np.roll(u,-1,axis=1)
    v1=np.roll(v,-1,axis=1)
    zero=u@v.T-x@y
    ring=(u*u1).sum(1)[:,None] - x@np.roll(x,-1)
    edge=u@v1.T-x@np.roll(y,-1)
    first=(u@alt-x@alt)[:,None]
    second=(v@alt-y@alt)[None,:]
    moment=(zero==0)&(ring==0)&(edge==0)
    matched=moment&(first==0)&(second==0)
    expected=set()
    parity=set()
    for direction in ((1,-1) if real else (1,)):
        for r in idx:
            k=orders.index(tuple((r+direction*j)%n for j in idx))
            expected.add((k,k))
            if r%2==0:
                parity.add((k,k))
    assert set(zip(*np.nonzero(moment)))==expected
    assert set(zip(*np.nonzero(matched)))==parity
    for i,j in expected:
        for a,b,c,d in [(u[i],u[i],x,x),(u[i],v[j],x,y),
                        (v[j],u[i],y,x),(v[j],v[j],y,y)]:
            for r in idx:
                assert a@np.roll(b,r)==c@np.roll(d,r)
    out=dict(n=n,real_bins=real,tested=factorial(n)**2,matched=len(expected),
             matched_signed=len(parity))
    if n==4:
        norm2=x@x+y@y
        # Compute common-denominator squared maximum differences in H.
        exact=[]
        for i,j in zip(*np.nonzero(~matched)):
            h=max(abs(zero[i,j]),abs(ring[i,0]),abs(edge[i,j]))
            b=max(abs(first[i,0]),abs(second[0,j]))
            exact.append(max(n*h*h,norm2*b*b))
        assert min(exact)>0 and len(exact)+len(parity)==factorial(n)**2
        delta=sqrt(min(exact)/(n*norm2**2))
        # Independent floating-point check after unit normalization.
        mat=np.maximum(np.maximum(abs(zero),abs(ring)),abs(edge)).astype(float)/norm2
        ny=np.maximum(abs(first),abs(second)).astype(float)/sqrt(n*norm2)
        assert abs(np.maximum(mat,ny)[~matched].min()-delta)<1e-12
        out['target_delta']=delta
    return out


def frequency_check(x,y,report):
    # Reconstruct distances by maximizing absolute correlation, without
    # scanning differences of time vectors.
    a,b=np.fft.fft(x),np.fft.fft(y)
    expected=a.copy()
    expected[:,[125,375]]*=-1
    mask=np.ones(500,dtype=bool)
    mask[[125,375]]=False
    assert np.min(np.abs(a[0,1:]))>0
    assert np.all(np.abs(a[:,125])>0)
    assert (a[0,125]*a[1,125].conjugate()).imag!=0
    outer=lambda f:f[:,None,:]*f[None,:,:].conj()
    errors=dict(action=float(np.linalg.norm(expected-b)/np.linalg.norm(a)),
        gram=float(np.linalg.norm(outer(a)-outer(b))/np.linalg.norm(outer(a))),
        stable_bins=float(np.linalg.norm((a-b)[:,mask])/np.linalg.norm(a)))
    for k,frame in enumerate((x,x[:,::-1])):
        correlation=np.fft.ifft((b*np.fft.fft(frame).conj()).sum(0)).real
        delta=report['orbit_squared'][k]
        predicted=2-2*np.max(abs(correlation))/report['norm_squared']
        errors['distance_squared_'+str(k)]=abs(float(predicted)-delta/report['norm_squared'])
    assert all(np.isfinite(v) and v<=1e-10 for v in errors.values())
    return errors


def verify():
    assert __debug__
    records=[small(n,real) for n in (4,6) for real in [False,True]]
    pairs=fixed_examples()
    checks=[]
    for x,y in pairs:
        z=statistics(x,y)
        z['errors']=frequency_check(x,y,z)
        checks.append(z)
    original,near=checks
    assert original['sorted_squared']==0
    # The perturbed pair has an extra scale factor 4*125.
    err2=2*125**2
    assert 0<near['sorted_squared']<=4*err2
    for near2,base2 in zip(near['orbit_squared'],original['orbit_squared']):
        # sqrt(near2) + 2 sqrt(err2) >= 500 sqrt(base2), squared twice.
        diff=500**2*base2-near2-4*err2
        assert diff<=0 or diff**2<=16*near2*err2
    return dict(small=records,example=original,perturbation=near,passed=True,
                scope='Deterministic algebraic examples only. No claim of algorithmic reachability.')


if __name__=='__main__':
    import json
    print(json.dumps(verify(),indent=2,allow_nan=False))
