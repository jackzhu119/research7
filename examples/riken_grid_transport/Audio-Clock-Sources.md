# Public audio hardware-clock comparators

Two public releases document a playback monitor sampled by the EEG acquisition clock. We screened methods and file headers, without reading any auxiliary signal values or behavioral outcomes.

- Veillette et al. released 32 recordings with a 10 kHz audio channel and electroglottography. We checked all 32 native BrainVision text headers against the published snapshot's content addresses. The audio channel records the delayed speech played back to the participant, sampled by the same hardware as the EEG. The data release declares CC0. [Article](https://doi.org/10.1523/JNEUROSCI.2294-24.2025) · [OpenNeuro](https://doi.org/10.18112/openneuro.ds005403.v1.0.1)
- Jehn et al. routed the two playback streams through an audio splitter and StimTrak units into the EEG amplifier. The public data dictionary documents 29 participants, 20 trials, and two playback rows at 1 kHz. A bounded byte read recovered the public example's native 33-channel BrainVision header and verified the stored ZIP CRC. Its final channels are Aux1 and Aux2. Their anatomical or speaker-side mapping has not been independently established. [Zenodo](https://doi.org/10.5281/zenodo.23232136) · [HDF5 documentation](https://zenodo.org/records/23232136/files/hdf5_dataset_info.txt)

Both are engineering comparators for an electrical playback monitor. Ear-level physical onset requires a separately characterized acoustic path. Neither dataset contains the matched bilateral Imagine/Retain contrast or an independent prospective audio calibration for Counterbalance V2.
