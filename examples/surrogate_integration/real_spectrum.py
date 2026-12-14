"""When a reversal coupling transfers through amplitude restoration.

At each positive interior frequency k suppose the real multi-channel
record has X_k = exp(i theta_k) v_k with v_k real. This parametrizes
real outer products, since division by any nonzero component makes
every component real. Use Lebesgue measure in these parameters and the
real Nyquist coordinates. DC can be fixed or free. All assertions below
are in exact arithmetic for even n >= 4 and at least two channels.

For a prescribed within-row permutation tuple P, put Y = DFT(Px),
d_k = sum_c Y_ck conj(X_ck), and reset bin k to X_k d_k/|d_k|. Leave
the real endpoints unchanged. Almost everywhere in these coordinates,
for all P the interior overlaps are nonzero and the reset has no
within-row ties. This requires a proof on this parameter space.

Proof 1. For output row c and two distinct times t,u put
w_k = exp(2 pi i k t/n) - exp(2 pi i k u/n). The gap times n equals
the signed Nyquist difference plus sum_k 2 Re(w_k X_ck d_k)/|d_k|.
Multiply all branches formed by putting both signs on each summand.
The product is even in each reciprocal radius. Clearing powers of the
squared radii gives a real analytic function of the stated parameters.

Here is a witness for each P,c,t,u. In another row put n times a
centered impulse at ell, choosing ell so P sends it to t. In row c
use only the first harmonic with X_c1 = exp(-2 pi i ell/n). Set other
oscillating components to zero. Arbitrary constant offsets have no
effect. The two rows have real outer products. The auxiliary term in
d_k is n^2 exp(-2 pi i k(t-ell)/n). At k=1 the perturbation has modulus
at most one by Parseval and reality. Elsewhere it vanishes. Hence all
radii are positive. Write h = 2 |sin(pi (u-t)/n)|. In either branch
the absolute scaled gap is at least

    2 (h^2/2 - h/n^2) / (1 + 1/n^2) > 0,

since h/2 >= sin(pi/n) >= 2/n. Thus the cleared function and each
squared radius are nonzero somewhere in this connected parameter
space. Their zero sets have measure zero. Union over the finite set
of permutations, times and channels.

Proof 2. Freeze all other rows and the common phases. Write d_k^0 for
the overlap from the other rows alone. Generically these are nonzero
and Re(w_1 exp(i theta_1) d_1^0) is nonzero. These claims concern
trigonometric polynomials with polynomial coefficients. For the
auxiliary impulse just used the last value is n^2 h^2/2, and the
other overlaps have modulus n^2. Nonzero finite trigonometric and
ordinary polynomials vanish on null sets by slicing one variable
at a time and excluding exceptional zero coefficients inductively.

Scale the free spectral amplitudes of row c by a radial parameter s,
keeping their direction fixed, including the signed Nyquist coordinate.
Then d_k(s) = d_k^0 + s^2 d_k^c. Divide the gap by s and remove
all real roots of the overlaps with multiplicities. The normalized
remaining factors are real analytic on the line. Retain both signs
for each removed real factor's effect. At zero, every such branch
gives a linear functional of the row direction with nonzero first
harmonic coefficient by the previous calculation. Exclude the finite
union of the corresponding great spheres. Each branch now has only
isolated zeros. Polar integration and Fubini give the assertion.
The auxiliary impulse need not realize a feasible rank assignment.

Consequences. With independent uniform initial interior phases shared
across rows, a nonzero first harmonic makes every initial gap strict
almost surely by conditioning on the other phases. Later steps select
one of the permutations covered above. No independence of the iterates
is needed. For R x at index t defined by x[n-1-t], the Fourier action
is exp(2 pi i k/n) conj(X_k). It preserves sorted levels, signed DC
and real bin outer products, and negates the Nyquist vector. Pair
initial phases by conjugation. Strict ranks commute with R. The
overlap conjugates, so every reset commutes with R by induction.

For any other target with these same sorted levels and bin outer
products, the same DC and the new Nyquist, its interior reference
phases differ from those of R x by some common unit scalars at each
bin. Absorb their inverses into the initial phases. At every reset
the nonzero overlap contributes the inverse scalar and cancels the
reference change. Thus its output law equals the reversed original
output law. Any exactly reversal-invariant scalar score agrees
pathwise under this coupling. Apply it separately per trial and
replicate to preserve the joint score and rank law including exact
ties, averaging scores before ranking or ranking first.

This is conditional on the target and a law for the draws. It gives
no identity for unpaired finite draws or rounded implementations.
It does not establish genericity within arbitrary fixed spectra,
circular-even records or other singular subclasses. For complex
outer products reversal conjugates them. An isolated sign edit
can also change the sorted targets. Neither change is covered.
"""
from itertools import permutations
import numpy as np


def fixtures(n):
    k = np.arange(n)
    if n == 4:
        perms = list(permutations(range(n)))
        aux = np.repeat(np.array(perms),len(perms),axis=0)
        obs = np.tile(np.array(perms),(len(perms),1))
        for t in range(n):
            for lag in range(1,n):
                loc = aux[:,t]
                yield loc, np.full(len(loc),t), lag, aux, obs
    elif n == 500:
        for lag in range(1,n):
            t = (7*k+lag)%n
            aux = (k[None,:]-t[:,None]+k[:,None])%n
            obs = np.tile(k,(n,1))
            obs[k,k],obs[k,(k+lag)%n] = (k+lag)%n,k
            yield k,t,lag,aux,obs
    else:
        raise ValueError('Unsupported check size')


def spectral(n,loc,t,lag,aux,obs):
    indices = np.arange(n)
    unit = np.exp(-2j*np.pi*indices/n)
    temp = np.zeros((len(loc),n//2+1),complex)
    temp[:,1] = unit[loc]
    wave = np.fft.irfft(temp,n=n,axis=1)
    impulse = n*(indices[None,:]==loc[:,None])-1
    a = np.fft.rfft(impulse,axis=1)[:,1:-1]
    b = np.fft.rfft(np.take_along_axis(impulse,aux,axis=1),axis=1)[:,1:-1]
    v = np.fft.rfft(np.take_along_axis(wave,obs,axis=1),axis=1)[:,1]
    assert np.all(aux[np.arange(len(loc)),t]==loc)
    gram_error = np.max(abs((temp[:,1]*a[:,0].conj()).imag))/n
    overlap = b*a.conj()/n**2
    leading = overlap[:,0].copy()
    overlap[:,0] += v*unit[loc].conj()/n**2
    minimum = np.min(abs(overlap))
    assert minimum > 0
    diff = (unit[t]-unit[(t+lag)%n]).conj()
    slope = (diff*unit[loc]*leading).real
    rotated = unit[loc]*overlap[:,0]/abs(overlap[:,0])
    gap = 2*(diff*rotated).real
    return dict(gap=gap,slope=slope,perturb=v,minimum=float(minimum),
                gram_error=float(gram_error))
