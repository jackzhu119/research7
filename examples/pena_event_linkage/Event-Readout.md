# Peña et al. native event linkage and design support

This audit uses the 41 INSTCOMP event tables in OpenNeuro ds005960 version 1.0.0, Git ref `a4f8d3d96a1d73efba13416c27b7459d67661d03`, and the authors’ original OSF behavioral archive. We used scheduled stimulus and instruction fields, digital-event codes and clocks. We did not read the observed response, reaction time or accuracy columns. No EEG samples or model effects were analyzed.

## Event coverage

The author archive contains 20,992 scheduled trials across 41 participants and 16 blocks per participant. We compared whole marker sequences with every behavioral file set. Two independent parsers, using 11 and five pre-response markers per trial, agreed on all 41 event file hashes and on 39 unique, same-index, complete cross-source links covering 19,968 trials. The other two recordings contain only contiguous pieces of their matched schedules. Those pieces account for 560 additional trials, for total verified coverage of 20,528 of 20,992. A published analysis roster cannot be inferred from these technical matches. The counts of participants in the paper and in the released archives differ.

For the 39 complete matches, the software-to-native difference in the interval from the first instruction to the probe has a median absolute value of 0.472 ms and a maximum of 2.548 ms. Across the 11 landmarks the largest within-trial discrepancy is 37.537 ms, at instruction 4. Anchoring each block at its first linked marker gives a median absolute difference of 1.983 ms and a maximum of 40.180 ms. These compare software onset intervals with stored EEG event times. The public release supplies no independently verified optical onset, contact timing or EMG. The device sidecar is nominally 1,000 Hz with two EOG channels.

## Design support

The fourth screen shows A or L. For a regular trial, the correct prescribed key is the displayed key when the probe fulfills the instruction and the opposite key otherwise. The paper specifies the left and right index fingers. The rule reconstructs the authored scheduled key for every regular trial. We did not enforce a correctness filter.

The 39 fully linked public sets contain 17,472 regular trials and 2,496 programmed catch trials. All 16 coarse combinations of attention task, feature domain, displayed key and fulfillment are represented. Exact comparisons used the recorded attention, category, task, cued feature text, instructed and presented image identities, spatial assignment, overlap, colors, shapes, and font/style of the four instruction screens. Key-letter identity is the varied context and is omitted from the matching key. There are 310 exact strata containing both prescribed keys across people (640 trials), 16 within the same person across runs (32 trials), and zero within a person and run. Two independent grouping implementations agree. Adding stricter matching fields can only split these strata.

This source can inform a separate symbolic response-rule or future-key control. Before the probe, the visible key cue also carries the response rule. At the probe the prescribed key can be computed by applying the rule to whether the target matches. Both pathways can produce task-related predictions. The released design gives no within-run fully matched estimate for the specified exact strata and contains no Imagine-versus-Retain manipulation. This audit does not authorize a waveform or decoder run.

## Sources

- [Article](https://doi.org/10.1523/JNEUROSCI.1964-24.2025)
- [Article correction and author code link](https://doi.org/10.1523/JNEUROSCI.1569-25.2025)
- [OpenNeuro ds005960 version 1.0.0 (CC0)](https://doi.org/10.18112/openneuro.ds005960.v1.0.0)
- [Peña et al. author materials (CC BY 4.0)](https://osf.io/7nptv/)
