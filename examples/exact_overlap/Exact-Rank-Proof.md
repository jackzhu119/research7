# Local full rank with exact finite ambiguity

## A structural upper bound for the polar operator

Fix one window with samples indexed \(0,\ldots,n-1\), where \(n=125\).
The anchor \(a_t\) is a real vector signal with two positive Fourier modes
and their conjugates. Extend the anchor by its Fourier expression to all
integer indices. For any candidate \(b_t\), the difference of local
moment rows at \(a+b\) and \(a-b\) is twice the corresponding polar
cross-moment. Factors \(1/(n-\ell)\) do not affect rank.

A linear combination of the polar rows for lags \(0,1,2,4\) has the
form \(\sum_t b_t^T(Ka)_t\). Its 33 free coefficients specify
\[
(Ka)_t=S a_t+
 \sum_{\ell\in\{1,2,4\}}
 [\,\mathbf 1_{t+\ell<n}A_\ell a_{t+\ell}
  +\mathbf 1_{t-\ell\ge0}A_\ell^T a_{t-\ell}\,],
\]
where \(S\) is symmetric and the three \(A_\ell\) are unrestricted
\(3\times3\) matrices. This parameterization absorbs the factor on
zero-lag diagonal entries.

Require \(A_4 a_n=A_4 a_{n+1}=0\) and
\(A_4^T a_{-1}=A_4^T a_{-2}=0\). The space of eligible \(A_4\)
contains the outer products of vectors in the respective two-anchor
orthogonal complements, so it has dimension at least one. The allowed
coefficient space thus has dimension at least \(6+9+9+1=25\).
For an anchor frequency \(\omega\), the unrestricted convolution
symbol \(H(\omega)\) is Hermitian. Its output \(z=H(\omega)u\)
on a complex anchor vector \(u\) satisfies
\(\operatorname{Im}(u^H z)=0\). Requiring that output to vanish
imposes at most five real independent equations per positive mode
(with zero equations if \(u=0\)). Enforce these at both modes, so
the unrestricted convolution of the anchor vanishes for every \(t\).

The omissions at \(t=2,3,n-4,n-3\) vanish by the \(A_4\) restrictions.
The only remaining omitted values are
\[
\begin{aligned}
r_0&=A_1^T a_{-1}+A_2^T a_{-2}+A_4^T a_{-4},\\
r_1&=A_2^T a_{-1}+A_4^T a_{-3},\\
s_{n-2}&=A_2 a_n+A_4 a_{n+2},\\
s_{n-1}&=A_1 a_n+A_2 a_{n+1}+A_4 a_{n+3}.
\end{aligned}
\]
By transposing the scalar products and cancelling the \(A_4\) contributions,
\[
a_n^T r_1=a_{-1}^T s_{n-2},\qquad
a_n^T r_0+a_{n+1}^T r_1=a_{-1}^T s_{n-1}+a_{-2}^T s_{n-2}.
\]
If at least one of \(a_n,a_{-1}\) is nonzero, these are independent
relations on the 12 remaining boundary scalars. Thus setting the boundary
residuals to zero imposes at most ten additional conditions. For exceptional
anchors the same rank bound extends by continuity of minors in the
anchor coefficients. At least five of the 33 lag-0-through-4 rows are
dependent. The remaining lags 8, 12, 16 contribute at most 27 rows, so the
polar rank is at most 55 in each window and at most 440 for eight windows.
Restricting \(b\) to its Fourier subspace preserves this upper bound.

## Exact lift and endpoint rank

Set \(\zeta=\exp(2\pi i/500)\). Real Fourier basis entries are the
algebraic expressions \((\zeta^k+\zeta^{-k})/2\) and
\((\zeta^k-\zeta^{-k})/(2\zeta^{125})\), with time absorbed into \(k\).
Evaluating \(\zeta\) at a primitive 500th root in a tested prime field
preserves these arithmetic expressions. The checker independently tests
the order, cyclotomic polynomial, and pivot determinants. An invertible
440-square polar minor proves that the exact polar rank equals its
structural upper bound. Prescribe the free coefficients as the frozen
integers and define pivot coefficients by the exact inverse of that minor.
Every omitted row is an exact linear combination of the pivot rows.
Reduction commutes with the solve because its determinant is nonzero
in the field. No claim is made that the numerical representative
of a finite-field coefficient is its real value.

The anchor uses adjacent frequencies 12 and 13. The variable part uses
the other positive bins in the strict passband. Disjoint support makes
the entire complex cross-spectrum of \(a+b\) and \(a-b\) coincide.
The lifted kernel equations give exact equality of the overlapping local
moments. Nonzero consecutive anchor coefficients exclude equivalence by
a common signed integer circular shift. A nonreal cross-channel anchor
entry excludes reversal even with a shift and sign.

Positive-bin common-phase derivatives rotate a real coefficient pair
\((c,s)\) into \((s,-c)\). The 89-column endpoint Jacobians therefore
have entries in the same field. Nonzero 89-square endpoint minors lifted
from the prime field imply real full column rank at both solutions.
Taking the corresponding output coordinates, the inverse function theorem
implies local injectivity within the full active phase orbit. Cases at
different primes are separate exact charts, even with the same seed.

A positive rational scale on \(b\) congruent to one at the certificate
prime preserves every nonzero modular minor. Such scales are dense and
can make the two disjoint components arbitrarily close in norm. The
normalized distance of the two solutions can consequently approach
\(\sqrt{2}\) without losing local injectivity. This is a statement about
constructed signals. It does not establish matched large displacements
for sampled human EEG.
