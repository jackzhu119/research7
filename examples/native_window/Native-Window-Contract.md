# Native cutoffs for prospective fixed-length EEG windows

The intended pre and post intervals are \([-2,0)\) and
\([0.5,2.5)\) seconds relative to the earlier of two measured
physical audio onsets. The example is for a 1,000 Hz native clock
and 250 Hz transformed data. If the observed onset is expressed as
an exact native sample fraction, take its ceiling as the first
native sample at or after the onset. This defines the extraction
grid and retains the requested intervals with less than one native
sample of alignment quantization. An uncertain physical onset
needs its own recorded uncertainty before applying this rule.

At each window separately, give the causal transform one second
of observed past input followed by exactly two seconds of retained
input with a half-open stop. Take 500 output samples and retain the
120 ms FIR delay of the frozen source transform. Crop before any
window-dependent centering, gain computation, or padded local model
convolution. An unavailable suffix after the requested stop is
irrelevant to that window. Paired availability still requires both
requested windows under the original plan.

The zero-phase timestamps of a symmetric FIR have different
causal support from its online endpoint timestamps. If the
filter half-width is \(D\), the centered sample at native index
\(q\) reads through \(q+D\). If the first forbidden sample is \(k\),
causal independence requires \(q+D<k\). At 1,000 Hz with a
4-sample decimation step and \(D=120\), advancing the frozen outputs
by 30 samples to compensate delay can therefore import material
into the last 30 nominally pre-cut outputs. A 51-sample centered
operation run before cropping can extend dependence by 25
additional transformed samples on the future side. The 51-sample
demonstration is a synthetic support proxy with fixed coefficients,
with no trained model or score read.

Finite changes to an unused suffix are distinct from suffix-based
validity. An existing transform can have causal coefficients and
still reject a complete early window if its initial validation
inspects an unnecessarily long segment containing NaN. Limiting
the call to observed data within the required dependency region
separates the two concerns. If an actual window or its warm-up is
missing, this contract supplies no substitute data.
