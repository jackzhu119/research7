# Stable sparse anchors for common-phase observations

Let \(x_t\in\mathbb R^C\) be a real finite waveform. With zero DC and
Nyquist terms, fixing all complex cross-spectra places every candidate
in the real linear span of the sine and cosine Fourier quadratures
for the active spectral topographies. A band with \(K\) positive bins
gives \(2K\) orthonormal real coordinates after each quadrature
column is normalized over the full waveform. The phase orbit is
a subset of this linear space.

## Obtain signed anchors from local moments

Let \(M_\ell(s,e)=\sum_{t=s+\ell}^e x_t x_{t-\ell}^T\) be an
unnormalized aperiodic lag moment, with the empty sum zero. For a fixed
start \(s\), adjacent ends give
\[
M_\ell(s,e)-M_\ell(s,e-1)=x_e x_{e-\ell}^T .
\]
Choose anchor times \(t_i\). Use zero lag at each anchor to get its
outer product, and lag \(t_i-t_{i-1}\) to get the product with the
preceding anchor. With nonzero anchors, these recover the vector
values up to one shared global sign. The chain could be replaced
by any connected observed edge graph. The differencing applies to
uncentered sums. A normalized mean must first be multiplied by its
own number of pairs, and a centered covariance does not obey the
identity without additional moment terms.

## Exact decimation condition and its finite error implication

Take \(N=mq\) and \(t_i=t_0+iq\) for \(0\le i<m\).
The unitary \(m\)-point Fourier transform of the signed anchors splits
the recovery into residue classes \(r=k\bmod m\). For each residue form
\(V_r\) with columns \(\exp(2\pi i k t_0/N)X_k/\|X_k\|\) over the active
signed frequencies, using \(X_{-k}=\overline{X_k}\). The observation on
that residue has matrix \(\sqrt{m/N}V_r\). Thus if every nonempty
\(V_r\) has full column rank, the anchors determine the waveform up to
global sign even among finite alternatives. The proof applies to the
linear span containing the phase orbit. Rank deficiency of this span
alone does not prove a particular phase orbit has a collision.

For a quantitative sufficient condition, let another candidate \(y\)
have the same full cross-spectrum. Put \(a_i=\|x_{t_i}\|>0\).
Suppose each self-product differs by at most \(\eta_i<a_i^2/2\)
in Frobenius norm. Orient \(y_{t_i}\) independently against \(x_{t_i}\).
The oriented vector error is at most \(e_i=2\eta_i/a_i\). This follows by
writing the squared outer-product distance as the sum of
\((\|x\|^2-\|y\|^2)^2\) and \(2\|x\|^2\|y\|^2\sin^2\alpha\),
with an acute angle after orientation. A disagreeing sign on an
edge \(i,j\) would cause an edge-product discrepancy at least
\(2a_i a_j-e_i a_j-a_i e_j-e_i e_j\) by the triangle inequality.
If the measured discrepancy stays below this bound on a connected
graph, the orientations share a global sign. The waveform difference,
up to that sign, is at most
\[
\frac{\sqrt{\sum_i e_i^2}}
     {\sqrt{m/N}\min_r\sigma_{\min}(V_r)} .
\]
This uses true reference anchor norms and a reference spectrum.
There is no lower bound uniform over all EEG topographies or
noise levels.

## Scope of the frozen synthetic examples

Three channels, 500 samples and signed active frequencies from
1–45 Hz at 250 Hz sampling give at most two columns in each alias
group under stride-five sampling. The comparison uses 100 contiguous
or 100 dispersed anchors and the same count of extracted self and
predecessor products. Each dispersed edge has lag five. The first
self product uses available aperiodic lengths five and four.

A separate rank-deficient example uses a common real topography,
equal amplitudes at bins 17 and 83, and the known anchor stride five.
At anchor times these two components become opposite signed
frequencies. Replacing phases \((\alpha,\beta)\) by
\((-\beta,-\alpha)\) interchanges their contributions on the anchor
grid and preserves every per-bin cross-spectrum. Two unchanged anchor
bins rule out the signed common circular shift, with a nonzero phase
not rational in units of \(\pi\) ruling out reversal. This gives an
exact collision of the derived anchor products. It does not assert
equality of both raw moment banks separately.
