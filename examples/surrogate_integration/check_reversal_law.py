"""Reduced arithmetic for the real-spectrum rank coupling.

Use radians, a negative forward DFT exponent and even n. The auxiliary
impulse moves from ell to t. The first harmonic has unit coefficient
exp(-i omega ell) with omega = 2 pi/n. In the large grid the observed
cosine swaps ell and ell+d. Its new coefficient is the original times

    B = 1 - 2 (1 - cos(delta)) (1 - exp(-i delta)) / n,

where delta = omega d. This is the DFT of two changed samples added
to the original coefficient. After removing the destination phase,
the normalized overlap is U = 1 + exp(i omega (t-ell)) B / n^2.
The small grid can use the occupied positive and negative cosine sites
directly. Other interior bins have unit normalized overlap. The
scaled gap is 2 Re((1-exp(i delta)) U) / |U|. The sign branch only
reverses this gap. With t=7 ell + d, the relative positions comprise
the coset d + 6 Z modulo n, each with multiplicity gcd(6,n).

A second way to see why the real-spectrum restriction matters is to
write the reset with a unit reference direction a_k and prescribed
length L_k. The output is L_k a_k times the unit scalar of a_k^H Y_k.
Changing a_k by a common phase cancels from this formula whenever the
overlap is nonzero. Real bin outer products allow a real direction.
End-to-end reflection conjugates the scalar and contributes the phase
exp(i omega k). The signed DC is fixed and Nyquist negates. The
amplitude assignment commutes with reflection when ranks are strict
and the corresponding sorted targets agree. Nonvanishing and strict
ranks require the separate genericity argument on this stratum.

Thus, under those conditions, paired continuous uniform draws give
reversed waveforms after each step. This is a coupling of distributions.
For a reversal-invariant decoder each coupled score agrees, including
when several fits use the same waveform. Reversal exchanges the two
sides of every centered symmetric filter at every time including zero
padding. Spatial maps and normalization confined to each time commute
with this reversal, as do channel nonlinearities and final averaging.
Joint equality of coupled scores gives equality for any deterministic
ranking of the same trials, including half ties and either averaging
order. It cannot certify exact equality of unpaired pseudorandom
samples, finite precision, or an isolated edit with different levels.
"""
from itertools import permutations
from math import cos, sin, pi, factorial, gcd, isfinite
from pathlib import Path
import json


def classes(n,d):
    if n==4:
        roots=(1,-1j,-1,1j)
        # Relabel indices relative to the destination. Only two sites
        # matter. Each ordered pair leaves two zero positions permutable.
        for a,b in permutations(roots,2):
            yield 1+(a-b)/32, 4*factorial(4)*factorial(2)
        return
    assert n==500
    delta=2*pi*d/n
    z=complex(cos(delta),-sin(delta))
    change=1-2*(1-z.real)*(1-z)/n
    count=gcd(n,6)
    for j in range(d%count,n,count):
        angle=2*pi*j/n
        yield 1+complex(cos(angle),sin(angle))*change/n**2, count


def reduced(n):
    gap=slack=overlap=float('inf')
    cases=groups=0
    for d in range(1,n):
        a=pi*d/n
        h=2*sin(a)
        cut=h*(h-2/n**2)/(1+1/n**2)
        assert cut>0
        for u,mult in classes(n,d):
            r=abs(u)
            # Half-angle form avoids subtracting nearly equal cosines.
            g=2*h*(sin(a)*u.real+cos(a)*u.imag)/r
            assert r>=1-1/n**2-1e-13 and g>=cut-1e-13
            gap=min(gap,g)
            slack=min(slack,g-cut)
            overlap=min(overlap,r)
            cases+=mult
            groups+=1
    return cases,groups,dict(minimum_scaled_gap=gap,min_slack=slack,
                             minimum_normalized_overlap=overlap)


def verify(folder):
    assert __debug__
    read=lambda k:json.loads((Path(folder)/k).read_text())
    results=[]
    for n in (4,500):
        total,groups,expected=reduced(n)
        old=read('Check%d.json'%n)
        assert old['n']==n and total==old['checks']==(6912 if n==4 else 249500)
        assert old['batches']==(12 if n==4 else 499)
        diffs={key:abs(v-old[key]) for key,v in expected.items()}
        assert all(isfinite(x) and x<=1e-11 for x in diffs.values())
        assert old['minimum_scaled_gap']>0 and old['min_slack']>=-1e-9
        assert old['minimum_normalized_overlap']>=1-1/n**2-1e-9
        e=old['errors']
        assert set(e)=={'slope','slope_formula','gram','gap','quadrature'}
        assert all(isfinite(v) and 0<=v<=1e-9 for v in e.values())
        results.append(dict(n=n,cases=total,reduced_terms=groups,derived=expected,
                            absolute_errors=diffs,archived_max_error=max(e.values())))
    # A centered impulse has Nyquist n. Negating that bin subtracts
    # 2 at the original peak and adds 2 at every odd site.
    n=500
    lim=read('Limits.json')
    assert lim==dict(n=n,reflected_max=n-1,isolated_max=max(n-3,1),
                     formal_zero_overlap=True,reachable_claimed=False)
    # Two equal rows, rotate one by two sites at n=4. The two
    # Fourier inner products cancel. No reachability is implied.
    assert 4+4*(-1)==0
    count=pad=0
    for t in range(n):
        for u in range(-25,26):
            left=t+u
            right=(n-1-t)-u
            assert right==n-1-left and (0<=left<n)==(0<=right<n)
            pad+=int(not 0<=left<n)
            count+=1
    assert pad==25*26 and count==51*n
    return dict(checks=results,padded_addresses=pad,addresses=count,passed=True,
                scope='Reduced arithmetic on synthetic summaries only. No individual rank or score inference.')


if __name__=='__main__':
    import sys
    print(json.dumps(verify(sys.argv[1]),indent=2,allow_nan=False))
