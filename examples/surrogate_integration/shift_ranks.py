"""Rank stability under a change of the real Nyquist vector.

All identities concern exact arithmetic. For each trial let every nonreal
DFT bin be multiplied by a uniform common channel phase, independently
across positive interior frequencies. Use conjugates at the negatives.
Hold DC fixed. For even N write R(x)[t] = x[(t+1) mod N]. R adds a
constant to each interior phase, flips Nyquist, and preserves DC. Thus it
couples the two laws. Use the same R for every fit evaluating one trial.
Independent trial/draw phases give the desired joint law. This is a
comparison between probability laws. Equal pseudorandom seeds, arbitrary
coupled trial phases and other projections need separate checks.

Suppose each scalar score is the mean of shared local [0,1] responses
with radius r and zero padding. Compare shifted response t with original
response t+1 modulo N. For t=r,...,N-r-2 all entries of the windows
agree. The other 2r+1 terms can each change by at most one. Under a
backward shift the common range becomes r+1,...,N-r-1. A whole-score
coupling uses a single shift. Switching direction for alternating
positions only gives a statement about the expected mean.

For a right-minus-left score gap g, let b sum the two individual bounds.
Monotonicity of H(g) (half credit at equality) gives H(g-b) <= H(g')
<= H(g+b). Use the same nonnegative normalized weights at every stage
including fit, pair, draw and recording. This also encloses T_D for any
D under this coupling. Integrating gives an interval for its expectation.
A bound on the score perturbation alone gives no small universal AUROC
bound. Positions with gaps near zero can change order.

Stronger symmetry: reverse each trial end to end. Then X'_k is
exp(2 pi i k/N) times conjugate(X_k). S'_k is conjugate(S_k), DC is
unchanged and Nyquist flips. For a real S_k the two rank-one factors
are proportional by a common phase whenever nonzero. The reflected
uniform interior phases thus have the required law. Any local readout
invariant under window reversal with symmetric padding and time averaging
has identical scalar outputs in this coupling. The full rank law,
including ties, is then unchanged for any D. Non-real S_k obstructs
this specific coupling. It does not imply sensitivity.
"""
from math import asin, pi, comb
from fractions import Fraction
import numpy as np


def shift_radius(n, r):
    if n < 2 or n % 2 or r < 0 or 2*r >= n:
        raise ValueError("Even length and an interior centre required")
    return Fraction(2*r+1, n)


def twice_h(gap):
    gap = np.asarray(gap)
    if not np.isfinite(gap).all():
        raise ValueError("Nonfinite gap")
    return 1 + np.sign(gap).astype(np.int64)


def twice_interval(gap, combined_bound):
    if combined_bound < 0:
        raise ValueError("Negative radius")
    return twice_h(gap-combined_bound), twice_h(gap+combined_bound)


def rank_orbit(plus, minus, n=500, r=25, draws=4):
    """All ordered pairs of independent uniform cyclic indices, plus versus minus.

    A forward shift swaps signs and adds one to each index. With independent
    replications of one pair, the exact finite law of twice the sum of
    paired changes is the D-th polynomial power of the five count bins.
    The sampling unit here is an artificial draw pair.
    """
    u, v = (np.asarray(z, dtype=np.float64) for z in (plus, minus))
    if u.ndim != 1 or not u.size or u.shape != v.shape or draws < 1:
        raise ValueError("Incompatible or empty orbit")
    if not np.all((u>=0)&(u<=1)&(v>=0)&(v<=1)):
        raise ValueError("Scores outside the unit interval")
    radius = float(shift_radius(n,r))
    up, vp = np.roll(u,-1), np.roll(v,-1)
    eps = float(max(np.max(np.abs(u-vp)),np.max(np.abs(v-up))))
    if eps > radius:
        raise ValueError("Shift certificate failed")
    d = u[:,None]-v[None,:]
    ds = vp[:,None]-up[None,:]
    first, second = twice_h(d), twice_h(ds)
    lo, hi = twice_interval(d, 2*radius)
    assert np.all((lo<=second)&(second<=hi))
    tot = d.size
    assert int(first.sum()+second.sum()) == 2*tot
    p = np.bincount((first-second+2).ravel(),minlength=5).tolist()
    law = np.array([1],dtype=object)
    for _ in range(draws):
        law = np.convolve(law,np.asarray(p,dtype=object))
    denominator = tot**draws
    assert sum(law) == denominator
    return dict(counts_ltw=np.bincount(first.ravel(),minlength=3).tolist(),
                twice_A_sum=int(first.sum()), twice_swap_sum=int(second.sum()),
                pairs=tot, A=float(first.mean()/2), swapped=float(second.mean()/2),
                signed_change=float((first-second).mean()/2),
                max_shift_change=eps, structural_interval=[float(lo.mean()/2),float(hi.mean()/2)],
                delta2_counts=p, draws=draws, law_counts=law.tolist(), denominator=denominator,
                zero_mass=law[2*draws]/denominator)


def moment(m):
    return Fraction(comb(2*m,m),4**m)


def limit_bound(m):
    """Continuous uniform phase bound with equal expected mean scores.

    Algebraic witness only. Take N divisible by 4, planar unit vectors
    u_t=(cos(phi+t*pi/2),sin(phi+t*pi/2)) and z_t=b*(-1)^t for b=+1,-1.
    All bin outer products are independent of phi and b. The interior
    cross-periodogram at N/4 has a nonzero imaginary off-diagonal.
    Both signals have zero DC. Take a zero-padded local expression

        1/2 + eta z_t det(u_t,u_{t-1}+u_{t+1}) q(u_t)
        q(u) = c_m - (u_1^2-u_2^2)^(2m).

    It is reversal symmetric, lies in [0,1] on the unit disk and |z|<=1
    for 0<eta<=1/4, and uses only the nearest neighbors of a larger
    allowed window. Interior vectors cancel. Both endpoints contribute
    eta*b*q(u_0) each, so the mean is 1/2 + 2 eta b q(u_0)/N.
    The uniform average of cos(2 phi)^(2m) is c_m by the constant term
    of its exponential expansion. Both expected means are exactly 1/2.
    Yet q>0 with probability p=2 asin(c_m^(1/(2m)))/pi. Two independent
    phases with both q positive give strict concordance. Therefore the
    expected mean AUROC for plus versus minus is at least p^2. With
    signs exchanged it is at most 1-p^2. This holds at every D.
    Since 1/(2m+1)<=c_m<=1, p tends to one. The individual sign effect
    is at most 4 eta/N and eta can be arbitrarily small and positive.
    No claim about fitted networks or physiological signals follows.
    """
    if m < 1:
        raise ValueError("Positive integer required")
    c = moment(m)
    p = 2*asin(float(c)**(1/(2*m)))/pi
    return dict(m=m,c_exact=str(c),p=p,A_lower=p*p,swapped_upper=1-p*p,
                change_lower=2*p*p-1)


def algebra(u, z, m, eta):
    left = np.zeros_like(u)
    right = np.zeros_like(u)
    left[...,1:,:] = u[...,:-1,:]
    right[...,:-1,:] = u[...,1:,:]
    w = left+right
    det = u[...,0]*w[...,1]-u[...,1]*w[...,0]
    q = float(moment(m))-(u[...,0]**2-u[...,1]**2)**(2*m)
    return .5+eta*z*det*q
