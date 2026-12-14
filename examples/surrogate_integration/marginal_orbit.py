"""Exact sorted levels and global complex bin outer products.

Let X be a real C by n time array with C>=2 and n even, n>=4. Here
F_k is its vector of unnormalized DFT coefficients at k. Fix all
F_k F_k^H and every sorted row. Write T for advance by one sample.
The inverse DFT of the bin products fixes each ordered circular lag
inner product. Equality of sorted rows means Y_c=P_c X_c for
permutations P_c. The following applies to exact matching, irrespective
of the process used to generate Y.

Outside a null set in full or row-centered time coordinates the only
matches are joint circular shifts. On the separate space with real
bin outer products, use Lebesgue measure in the coordinates
F_k=exp(i theta_k) v_k with real v_k for positive interior k, real
Nyquist and fixed or free DC. Here the generic set also permits joint
reflections. In both cases fixing signed Nyquist keeps only even r
in the admitted maps t -> t+r or t -> r-t if Nyquist is nonzero.

Proof. For each fixed permutation tuple, zero-lag inner products
between row 0 and every other row require common permutations
generically. If two permutations differ, set the two rows equal with
distinct values. Cauchy-Schwarz gives strict loss. This example is
legal on the real-bin space too. Centering or arbitrary fixed row
offsets do not affect these differences. A nonzero polynomial, or a
nonidentically zero real analytic restriction to the connected spectral
parameter space, has null zero set. There are only finitely many tuples.

For a common permutation, the row 0 lag-one inner product encodes
the unordered edges of the cycle. A permutation changing an edge
changes that quadratic form, as seen by putting ones only on the
two sites of the edge. This row is arbitrary also on the real-bin
space by taking the other rows constant. The automorphisms of the
cycle are precisely rotations and reflections, since the image of a
site and the choice of its next neighbor determine the rest.
A reflection transposes every oriented lag matrix. In the ambient
case the single constraint <X_0,T X_1> excludes it generically,
as impulse rows on consecutive sites distinguish the two directions.
On the real-bin space the bin matrices equal their conjugates, so a
reflection preserves all of them. DC never changes. The parity rule
is the Fourier character at n/2. The proof does not condition on
an arbitrary single fixed collection of spectra.

Finite errors. Normalize X and Y separately to unit Frobenius norm.
Let H contain the above moments and signed Nyquist divided by sqrt(n).
Write G for the allowed coordinate maps, and delta(X) for the minimum
infinity-norm difference of H(PX) from H(X) over tuples outside G.
The proof shows delta(X)>0 generically. If d is the Frobenius distance
between sorted rows, some permutation tuple attains ||Y-PX||=d by
one-dimensional sorted matching. Every moment on this sphere is
2-Lipschitz by two inner-product differences, and the Nyquist part
is 1-Lipschitz. Thus

    2 d + ||H(Y)-H(X)||_infinity < delta(X)

implies P belongs to G, so the orbit distance is d. This is a
target-specific sufficient condition. It is generally expensive and
does not give a uniform modulus.

A fixed obstruction. At n=500 use t=4j+i. A four-periodic row lives
on the multiples of 125. A row constant on each four-point block
has zero coefficients at 125,250,375 by the geometric sum. Moving
the periodic term by two samples within each block preserves all
levels and negates exactly the frequency pair 125,375. This is the
same operation across rows. Denote this orthogonal action by U.
It preserves the bin products and signed endpoints for every input.
The time formula is X minus its class mean at i plus the class mean
at i+2. The first ramp has full nonzero support outside multiples
of 125, because multiplication of j by 37 permutes residues mod 125,
and the transform of a ramp is nonzero away from DC. The first
four-periodic term supplies the remaining nonzero bins. Distinct
residues of its four levels modulo four before centering, and
injective block ramps, make each row strict. Thus the within-block
index permutation is unique and is neither a shift nor a reflection.

If X is the example and Z is within epsilon of it, the sorted
distance between Z and UZ is <=2 epsilon by matching with the original
block permutation. The distance to every signed shift or reflection
is >= its value at X minus 2 epsilon by orthogonality. These bounds
use unnormalized norms. Dividing by ||Z|| transfers the separation
to unit norm. Generic centered Z are dense, so one can have arbitrarily
small nonzero marginal error with nonvanishing orbit distance, even
among generic inputs. The example concerns feasibility only. It does
not describe what an iterative surrogate actually samples.
"""
import numpy as np


def fixed_examples():
    n=500
    i=np.arange(4,dtype=np.int64)
    j=np.arange(125,dtype=np.int64)
    base=np.array([[0,89,17,54],[69,27,9,95],[51,6,110,25]],dtype=np.int64)
    a=4*base+i
    b=np.array([(p*j+q)%125-62 for p,q in [(37,0),(29,17),(48,23)]])
    x=(16*b[:,:,None]+(4*a-a.sum(1,keepdims=True))[:,None,:]).reshape(3,n)
    y=np.roll(x.reshape(3,125,4),-2,axis=-1).reshape(3,n)
    def scaled_action(z):
        v=z.reshape(3,125,4)
        sums=v.sum(axis=1,keepdims=True)
        return (125*v-sums+np.roll(sums,-2,axis=-1)).reshape(3,n)
    assert np.array_equal(scaled_action(x),125*y)
    w=4*x
    w[0,0]+=1
    w[0,1]-=1
    return (x,y),(125*w,scaled_action(w))


def statistics(x,y):
    n=x.shape[1]
    peak=int(max(abs(x).max(),abs(y).max()))
    # Includes products, the largest difference and every squared norm.
    assert 4*peak**2*x.size<2**63
    assert x.dtype==y.dtype==np.int64
    for arr in (x,y):
        assert np.all(arr.sum(axis=1)==0)
        assert np.min(np.diff(np.sort(arr,axis=1),axis=1))>0
    assert np.array_equal(x@((-1)**np.arange(n)),y@((-1)**np.arange(n)))
    norm=int((x*x).sum())
    assert norm==int((y*y).sum()) and norm>0
    mismatch=int(((np.sort(x)-np.sort(y))**2).sum())
    lags=0
    for r in range(n):
        assert np.array_equal(x@np.roll(x,-r,axis=1).T,y@np.roll(y,-r,axis=1).T)
        lags+=x.shape[0]**2
    distances=[]
    for frame in (x,x[:,::-1]):
        sq=[int(((y-sign*np.roll(frame,r,axis=1))**2).sum())
            for r in range(n) for sign in (1,-1)]
        distances.append(min(sq))
    assert min(distances)>0
    return dict(ordered_lags=lags,norm_squared=norm,sorted_squared=mismatch,
                orbit_squared=distances,relative_sorted=(mismatch/norm)**.5,
                relative_orbit=[(v/norm)**.5 for v in distances])
