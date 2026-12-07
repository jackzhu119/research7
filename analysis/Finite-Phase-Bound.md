# Finite waveform bounds for common Fourier phases

For a real multichannel window, rotate both members of each Fourier pair
with conjugate phases and keep the nonrotatable bins fixed. Write the
waveform difference as
\[
\delta=D_s\sin\theta+D_c(\cos\theta-1).
\]
The Fourier quadrature operators are mutually orthogonal, and
\(D_s^TD_s=D_c^TD_c=W^2\), where
\(W_{kk}=\sqrt{2/N}\lVert X_k\rVert_2\) for the unnormalized DFT.

Let \(d=\lVert\delta\rVert_2\) and \(\lVert\theta\rVert_2\le R\le\pi\).
Then \(d\le R\lVert W\rVert_2\) and
\(\lVert W\sin\theta\rVert_2\ge \cos(R/2)d\).
Also \(\lVert W(\cos\theta-1)\rVert_2\le\sin(R/2)d\).
These follow term by term from the Fourier representation of the change.

Let \(M(x)\) concatenate within-block uncentered cross-moments, using
complete aperiodic pairs, and let \(L\) be its derivative at \(x\).
Its exact quadratic remainder \(q(\delta)\) satisfies
\(\lVert q(\delta)\rVert_2\le C d^2\), where
\(C=\sqrt{\sum_\ell (n_b-\ell)^{-2}}\) for blocks of length \(n_b\).
For each lag the squared block energies sum to at most \(d^4\).
Deleting repeated moment entries preserves this upper bound.

Set \(J=LD_s\) and \(H=LD_cW^+\), with \(W^+\) zero at zero-power bins.
For any fixed matrix \(B\), the identity
\[
W\sin\theta=(W-BJ)\sin\theta+B\left[M(x+\delta)-M(x)
          -H W(\cos\theta-1)-q(\delta)\right]
\]
yields the necessary inequality
\[
\left[\cos(R/2)-\lVert BH\rVert_2\sin(R/2)\right]d
\le R\lVert W-BJ\rVert_2+\lVert B\rVert_2\epsilon
   + C\lVert B\rVert_2 d^2
\]
when the moment discrepancy is at most \(\epsilon\).
A fixed truncated inverse may be used to construct \(B\). Every such
inequality holds independently, so a tighter bound can be taken over
several choices without making a numerical rank decision.

If the concave quadratic obtained by moving the right-hand side to the
left has two roots, an open interval of distances between them is excluded.
The small root bounds all feasible distances within the Fourier cap when
that cap lies below the large root. With coefficients evaluated in ordinary
floating point the result is a numerical assessment. Machine certification
requires outward error bounds for the norms and subsequent arithmetic.
