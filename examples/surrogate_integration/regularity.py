"""Exact-arithmetic conditions for stable marginal and Fourier updates.

For even N >= 4 and C >= 2 let z be real. Write X=DFT(z). After a
within-row amplitude assignment the ordered points are Pz for some
tuple P of row permutations. Put Y=DFT(Pz), d_k=sum_c Y_ck conj(X_ck),
D_k=|d_k|^2. Reset each interior bin to X_k d_k/|d_k|, with the original
real endpoints. If d_k vanishes the convention is direction 1.

Claim. Outside a Lebesgue null set of z, for EVERY tuple P every
interior overlap is nonzero and no two times of a row of the reset
signal tie. This holds also relative to the channel-centered subspace.
The claim is about the target z. The first random point being
tie-free by itself does not imply the claim for an arbitrary fixed z.

Proof by a polynomial. Fix P, row c, times t != u. Let
w_k=exp(2 pi i k t/N)-exp(2 pi i k u/N). N times the reset gap is

    A + sum_k B_k/sqrt(D_k)
    A = X_c,N/2 ((-1)^t - (-1)^u)
    B_k = 2 Re(w_k X_ck d_k).

Here k runs over the N/2-1 positive interior bins. A,B_k,D_k are real
polynomials in z. Take the product over all sign choices in front of
the B_k. It is even in each indeterminate 1/sqrt(D_k), since a sign
change just permutes factors. Multiplication by the product of
D_k^(2^(N/2-2)) clears denominators. A tie with all D_k nonzero forces
this polynomial to vanish. The sign product is only for the proof.

Nonzero witness for the whole product. In a different row put an
impulse at zero, optionally centered, which P sends to position j.
It contributes lambda_k=exp(-2 pi i k j/N) to each interior d_k.
Put just the first harmonic in row c. Set X_c1 to magnitude b=1/2
with phase cancelling arg(w_1 lambda_1), and impose conjugate symmetry.
All remaining rows vanish. By Parseval, reality and norm conservation
under P, |Y_c1| <= b. Thus |d_1-lambda_1| <= b^2, while d_k=lambda_k
elsewhere. A=0 and the absolute value of every signed gap times N
is at least 2 b |w_1| (1-b^2)/(1+b^2) > 0. Therefore the polynomial
and all overlap polynomials are nonzero on both spaces. This witness
may lie outside the cell producing P. Polynomial nonidentity is all
that is needed. Finite union over P, rows, and pairs proves the claim.

Second proof by slicing. Vary the auxiliary row along the impulse at
zero, centered if needed. Each d_k(s) is a complex quadratic with
leading coefficient lambda_k. Extract all real linear factors with
multiplicity, leaving a complex polynomial nonzero on the real axis.
The latter divided by its modulus is real analytic on the entire
line. The removed factors give only signs away from finitely many
roots. Allow every possible sign pattern globally. As s tends to
positive infinity each branch has limiting multiplier +/- lambda_k.
For row c each limiting gap is a nonzero linear functional of that
row, since these phases with the fixed endpoints are invertible real
orthogonal Fourier maps preserving the mean-zero subspace. Outside
finitely many hyperplanes in row c every limiting gap is nonzero.
Hence none of the real analytic branches on this slice is identically
zero. Their isolated zeros and the removed roots have measure zero.
Fubini followed by the same finite union gives the result.

Initialization and scope. With a uniform first common phase and
independent other interior phases, condition on all but frequency 1.
If X_c1 != 0 the first gap is a nonconstant sinusoid plus a constant.
For generic z the initial ranks are strict almost surely. Every
subsequent ranking selects a permutation from the finite family above.
No independence of the later iterates is used. The result also holds
under a fixed rotation of a continuously distributed z since that
initial map is invertible. A normalization by a common positive scalar
preserves the no-tie property. No assertion is made for measures
concentrated on additional subspaces, quantized inputs, or rounding.

Joint circular translations with paired phases and end-to-end time
reversal with conjugate phases now commute through every step almost
surely. Reflection conjugates the cross-periodogram. The generic
argument does not imply genericity restricted to real cross-periodograms.
For two targets with the same bin outer products, same signed endpoints
and same sorted row values, uniform phases can be coupled to start
identically. Then common interior reference multipliers cancel against
their conjugates in the overlap whenever nonzero. Induction gives equal
output laws under those conditions. No sufficiency for observed EEG
or invariance to merely changing one endpoint follows.
"""
import math
import numpy as np


def harmonic_certificate(n):
    # Numerical test of the existence argument. Each row represents one
    # image of the auxiliary impulse. Distance zero is excluded.
    b = .5
    k = np.arange(n//2 + 1)
    j = np.arange(n)
    aux = np.zeros(n)
    aux[0] = 1
    aux -= aux.mean()
    a = np.fft.rfft(aux)
    moved = np.fft.rfft(aux[(j[None,:]-j[:,None]) % n], axis=1)
    overlap = moved*a.conjugate()[None,:]
    phase = np.exp(-2j*np.pi*j/n)
    assert np.max(abs(overlap[:,1]-phase)) < 1e-10
    assert np.max(abs(abs(overlap[:,1:-1])-1)) < 1e-10
    lower_slack = math.inf
    max_error = 0.
    smallest = math.inf
    for offset in range(1,n//2+1):
        w = np.exp(2j*np.pi*offset/n)-1
        x = b*np.conjugate(w*phase)/abs(w)
        coeff = np.zeros((n,len(k)),complex)
        coeff[:,1] = x
        obs = np.fft.irfft(coeff, n=n, axis=1)
        # A permutation independent of the proof, including noncyclic orders.
        idx = (j[None,:] + j[:,None] + offset) % n
        idx[:,[0,offset]] = idx[:,[offset,0]]
        after = np.take_along_axis(obs,idx,axis=1)
        f = np.fft.rfft(after,axis=1)
        assert max(abs(f[:,1]))<=b+1e-10
        d = overlap[:,1]+f[:,1]*x.conjugate()
        assert min(abs(d))>=1-b*b-1e-10
        term = w*x*d/abs(d)
        expected = 2*term.real
        bound = 2*b*abs(w)*(1-b*b)/(1+b*b)
        for sign in [-1,1]:
            z = coeff.copy()
            z[:,1] *= sign*d/abs(d)
            y = np.fft.irfft(z,n=n,axis=1)
            check = n*(y[:,offset]-y[:,0])
            max_error=max(max_error,float(max(abs(check-sign*expected))))
            lower_slack=min(lower_slack,float(min(abs(check)))-bound)
            smallest=min(smallest,float(min(abs(check))))
    assert lower_slack>=-1e-10 and max_error<1e-10
    return dict(n=n,positions_distances=n*(n//2),max_error=max_error,
                min_scaled_gap=smallest,min_slack=lower_slack)
