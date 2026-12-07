# Finite phase ambiguity across overlapping local moments

Use three real channels, length 500 and positive DFT bins 2–90.
Let \(a\) use only bins 12 and 13 and let \(b\) use the remaining bins,
with conjugate symmetry in each case. The complex Fourier outer product
of \(a+b\) equals that of \(a-b\) at every bin because the two supports
are disjoint.

For each overlapping window and nonnegative lag, let \(Q\) be the
uncentered aperiodic channel cross-moment. Then
\[
Q(a+b)-Q(a-b)=2[Q_{\mathrm{bil}}(a,b)+Q_{\mathrm{bil}}(b,a)].
\]
The right side is linear in \(b\) for fixed \(a\). Eight 125-sample
windows and six positive lags plus zero impose at most
\(8(6+6\cdot9)=480\) real equations on \(2\cdot3\cdot87=522\)
real coefficients. The null space contains a nonzero vector. Scaling
that vector preserves all these equalities. With equal-norm \(a,b\),
the two normalized waveforms are orthogonal and their distance is
\(\sqrt{2}\).

With nonzero anchors on both consecutive bins, a common integer circular
shift followed by a global sign can preserve the two anchors only at
the identity, which does not flip the nonzero component \(b\). A reversal
conjugates the cross-spectrum, so a nonreal anchor cross-channel entry
also rules out signed and shifted reversal. These conditions follow
directly from both frequency anchors.

The bundled code uses a real Fourier basis and the last 42 right
singular directions of the polar cross-moment map. Four frozen seeds
give full sets of numerical examples. Independently reconstructed
Fourier outer products and aperiodic moment rows agree at floating
precision. The 89-column angle Jacobians at both endpoints have
positive numerical smallest singular values. A certified positive
singular lower bound would give local injectivity by the inverse
function theorem applied to suitable output coordinates. The floating
check does not certify such a lower bound for the exact construction.
The existence argument is a counterexample in the synthetic class.
