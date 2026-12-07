# Research7 reproducibility utilities

`analysis/aperiodic_moments.py` computes the uncentered, directional channel cross-moments of samples contained in each time block. It also provides the derivative of the moments when waveform derivatives are available.

`examples/CheckRingCertificate.py` checks weighted cycle identities on deterministic synthetic arrays. Its command takes an output JSON filename. The analysis utilities and this example require NumPy.

`examples/counterbalance_materials.py` generates synthetic stimulus files using the Python standard library. See its `--help` output for its arguments.

`SHA256.json` records the byte counts and checksums of these source files.
