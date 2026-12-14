"""Synthetic identities only. Run with Python and NumPy, assertions enabled."""
from fractions import Fraction
from itertools import product
from math import pi
import json
import numpy as np
from shift_ranks import shift_radius, twice_interval, twice_h, rank_orbit, moment, limit_bound, algebra


def overlap(n,r,step):
    # Independent enumeration of original sample identifiers, including padding.
    def windows(labels):
        w = [None]*r+labels+[None]*r
        return [tuple(w[j:j+2*r+1]) for j in range(n)]
    a = windows(list(range(n)))
    b = windows([(j+step)%n for j in range(n)])
    match = sum(b[j]==a[(j+step)%n] for j in range(n))
    assert Fraction(n-match,n) == shift_radius(n,r)
    return match


def gram(x):
    f = np.fft.rfft(x,axis=0)/len(x)
    return f[:,:,None]*np.conj(f[:,None,:])


def symmetry():
    n=500
    t=np.arange(n)
    w=2*np.pi*13/n
    alt=(-1.)**t
    x=np.column_stack((np.cos(t*w+.3),np.sin(t*w+.3),alt))
    errors=[]
    for a in [x,x[:,[0,0,2]]]:
        g=gram(a)
        y=a[::-1]
        b=np.roll(a,-1,axis=0)
        err=[np.max(abs(gram(y)-g.conj())),np.max(abs(gram(b)-g)),
             abs(y[:,2]@alt/n+1), abs(b[:,2]@alt/n+1)]
        assert max(err)<1e-10
        errors.append(dict(max_error=float(max(err)),reversed_gram_gap=float(np.max(abs(gram(y)-g)))))
    assert errors[0]['reversed_gram_gap']>.49 and errors[1]['reversed_gram_gap']<1e-10
    return errors


def continuous_check(m,eta):
    n=500
    c=Fraction(1)
    for i in range(1,m+1):
        c*=Fraction(2*i-1,2*i)
    assert c==moment(m)
    t=np.arange(n)
    phi=(np.arange(1024)+.5)*2*pi/1024
    angle=phi[:,None]+(t%4)*pi/2
    u=np.stack([np.cos(angle),np.sin(angle)],axis=-1)
    z=(-1.)**t
    q=float(c)-np.cos(2*phi)**(2*m)
    expect=.5+(2*eta/n)*q
    pos=algebra(u,z,m,eta)
    neg=algebra(u,-z,m,eta)
    assert np.max(abs(pos[:,1:-1]-.5))<1e-10 and np.max(abs(neg[:,1:-1]-.5))<1e-10
    assert pos.min()>=0 and pos.max()<=1 and neg.min()>=0 and neg.max()<=1
    err=max(np.max(abs(pos.mean(1)-expect)),np.max(abs(neg.mean(1)-(1-expect))),
            abs(pos.mean()-.5),abs(neg.mean()-.5),abs(q.mean()))
    assert err<1e-10
    # Reversal of the time sequence leaves local values reversed pointwise.
    assert np.max(abs(algebra(u[:,::-1],z[::-1],m,eta)-pos[:,::-1]))<1e-10
    for j in [0,37,242]:
        a=np.column_stack((u[j],z))
        b=np.column_stack((u[(j+159)%len(u)],-z))
        assert np.max(abs(gram(a)-gram(b)))<1e-10
    # Cross-check the lattice concordance with a sorted one-dimensional integral.
    k=twice_h(pos.mean(1)[:,None]-neg.mean(1)[None,:]).sum()
    a=np.sort(q)
    c0=np.searchsorted(a,-q,side='left')+np.searchsorted(a,-q,side='right')
    assert k==2*len(q)**2-int(c0.sum())
    info=limit_bound(m)
    assert abs((q>0).mean()-info['p'])<=4/len(q)
    assert k>=2*int((q>0).sum())**2
    return dict(eta=eta,score_change_upper=4*eta/n,continuous=info,
                lattice_A=float(k/(2*len(q)**2)),lattice_n=len(q),identity_error=float(err))


def test():
    assert __debug__
    checks=[overlap(n,r,s) for n in range(2,30,2) for r in range(1,n//2) for s in [-1,1]]
    # Radius zero has the stronger identity of a pointwise multiset under rotations.
    large=[overlap(500,25,s) for s in [-1,1]]
    assert large==[449,449]
    count=0
    for a,b,c,d in product(range(5),repeat=4):
        for r in range(max(abs(a-c),abs(b-d)),5):
            lo,hi=twice_interval(a-b,2*r)
            assert lo<=1+(c>d)-(c<d)<=hi
            count+=1
    tiny=rank_orbit([.5,.375,.625],[.375,.5,.625],8,1,4)
    # Full enumeration of 9^4 equiprobable sequences for a tie-containing check.
    x=[4,3,5]
    y=[3,4,5]
    def h(a,b):
        return 1+(a>b)-(a<b)
    vals=[h(x[i],y[j])-h(y[(i+1)%3],x[(j+1)%3]) for i,j in product(range(3),repeat=2)]
    hist=[0]*17
    for z in product(vals,repeat=4):
        hist[sum(z)+8]+=1
    assert hist==tiny['law_counts']
    return dict(passed=True,overlap_500=large,small_window_checks=len(checks),
                margin_checks=count,tie_law_checks=sum(hist),reversal=symmetry(),
                witnesses=[continuous_check(m,e) for m in (2,32) for e in (.125,2**-13)])


if __name__=='__main__':
    print(json.dumps(test(),indent=2,allow_nan=False))
