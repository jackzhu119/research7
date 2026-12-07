# Finite anchor bounds with out-of-band leakage

Assume two real waveforms \(x,y\) have equal complete complex
cross-spectra. Normalize the waveform norm to one and use a unitary
Fourier transform. At every active signed bin their difference is
collinear with the normalized channel topography \(u_k\), with Fourier
coefficient bounded in modulus by \(2\|X_k\|\).

Let \(\Omega\) be the intended band. For uniform stride-\(q\) signed
anchors with \(N=mq\), the transform of the anchor differences satisfies,
in each residue \(r\) modulo \(m\),
\[
\sqrt{N/m}\,\widehat{(y-x)_{\rm anchors}}_r
=B_r d_{r,\Omega}+C_r d_{r,\Omega^c}.
\]
Columns of \(B_r,C_r\) are the normalized in-band and out-of-band
topographies times anchor-origin phases. Suppose that \(B_r\) has
full column rank for each nonempty in-band residue, and set
\(s=\sqrt{m/N}\min_r\sigma_{\min}(B_r)\).

Multiplication by \(B_r^\dagger\) yields two bounds on the leakage
contribution on this residue. The first is
\(2\|B_r^\dagger C_r\|_2\sqrt{E_{r,\Omega^c}}\), and the second is
\(2\sum_{k\in r,\Omega^c}\|B_r^\dagger C_{r,k}\|_2\|X_k\|\).
Both follow from the individual coefficient bounds or their Euclidean
consequence. Summing the lesser bounds in quadrature gives \(\Lambda\).
For signed anchor discrepancy at most \(\epsilon\), the relative
waveform discrepancy is at most
\[
\min\!\left(2,\sqrt{\,4E_{\Omega^c}
       +\min(2\sqrt{E_\Omega},\epsilon/s+\Lambda)^2\,}\right).
\]
The two bands are orthogonal in the full waveform, which gives the
last square root. Unit-modulus anchor-origin factors do not affect
the column norms or the singular values used here. If the signed
anchors are inferred from local product differences, their own
error and sign conditions must also hold.

## Exact leakage cancellation

For length 500 and stride five, use signed bin 2 in the intended band,
and its four out-of-band companions \(2+100j\), \(j=1,\ldots,4\).
Give the four companions the same channel direction and minus one
quarter of the bin 2 contribution after compensating for their
anchor-origin phases. Add the conjugate bins to make the signal real.
At anchor times these terms cancel exactly. Flipping the signs of
all five pairs preserves the whole cross-spectrum and leaves
the signed anchors unchanged.

The out-of-band energy fraction is \(\rho\). The hidden in-band
component has energy \(4\rho\), so the hidden total energy is
\(5\rho\). Leave nonzero components in consecutive bins 3 and 4,
with a nonreal cross-channel entry in bin 3, to exclude signed
circular shifts and reversals. For \(0<\rho\le 0.1\), waveform
distance modulo global sign is \(2\sqrt{5\rho}\), and the above bound
is attained in this construction. Even when the strict-band alias
matrices have orthonormal columns, broadband leakage can therefore
produce a finite ambiguity with identical signed anchors. This is
an existential synthetic example.
