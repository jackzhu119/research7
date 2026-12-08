# Research7 reproducibility utilities

`analysis/aperiodic_moments.py` computes the uncentered, directional channel cross-moments of samples contained in each time block. It also provides the derivative of the moments when waveform derivatives are available.

`examples/CheckRingCertificate.py` checks weighted cycle identities on deterministic synthetic arrays. Its command takes an output JSON filename. The analysis utilities and this example require NumPy.

`examples/counterbalance_materials.py` generates synthetic stimulus files using the Python standard library. See its `--help` output for its arguments.

`SHA256.json` records the byte counts and checksums of these source files.

The `examples/active_support/` directory contains a deterministic finite-field rank witness and a separate minor checker for the fixed synthetic frequency supports in its protocol. The compressed evidence contains their complete synthetic outputs. Both programs require NumPy.

The `examples/spectral_leakage/` evidence bundle includes a fixed synthetic leakage experiment and an independent singular-value check. The inputs are generated from the archived random seeds. The Python sources require NumPy and SciPy.

`analysis/phase_geometry.py` computes common-phase waveform derivatives, the Jacobian of local cross-moments, and maximum infinitesimal waveform speeds in a row-count SVD witness. At rank deficiency the witness can cover only part of the kernel. The module accepts arrays supplied by the caller and requires NumPy.

The finite phase bound is implemented in the standard-library module
[finite_phase_bound.py](analysis/finite_phase_bound.py). The derivation and
numerical scope are documented in [Finite-Phase-Bound.md](analysis/Finite-Phase-Bound.md).

[Overlapping finite witnesses](examples/overlap_finite/Construction.md)
describe a deterministic strict-band synthetic construction. The evidence
bundle contains the frozen protocol, generators, an independent verifier and
all four waveform pairs. The scripts require NumPy and SciPy.

[Exact overlapping rank](examples/exact_overlap/Exact-Rank-Proof.md) gives
a structural rank bound and independently checked modular certificates
for the synthetic finite ambiguity. The pilot and lifted certificates
are both archived with their original frozen inputs.

[Decimated anchors](examples/decimated_anchors/Anchor-Design.md) derives a
sparse, graph-linked observation design with a Fourier alias condition.
Its archived synthetic comparison includes an independently checked
collinear-topography collision.

[Anchor leakage](examples/anchor_leakage/Leakage-Envelope.md) extends the
uniform-anchor proof to a full spectrum with out-of-band energy. Its
synthetic bundle contains the analytic cancellation examples, the generic
bound routine and the synthetic portion of independent verification.

[Counterbalance history audit](examples/counterbalance_history/Counterbalance-Interpretation.md)
documents synthetic native-event replay and an analytic carryover counterexample
for a randomized instruction AUROC contrast.

[Native window contract](examples/native_window/Native-Window-Contract.md)
documents an event-aligned synthetic replay, including an unused missing
suffix and examples of preprocessing order that can cross the cutoff.

[Native schema audit](examples/native_schema/Native-Schema-Audit.md)
provides a metadata-only ZIP and MATLAB verifier with a standalone
compressed synthetic fixture.

[Software clock bookkeeping](examples/native_schema/Software-Clock-Contract.md)
adds selective MATLAB timing decoding and two-origin consistency checks.
CheckBlindTiming.py exercises the masked numeric path with a synthetic input.

[Report-hand reveal](examples/effector_reveal/Effector-Reveal-Contract.md)
covers a prospective response-preparation control with exact factorial
coverage and repeatable synthetic chronology tests.
