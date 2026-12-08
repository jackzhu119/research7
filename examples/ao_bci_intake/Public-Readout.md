# AO-BCI v4 event coverage

This was a metadata eligibility audit for an EEG study that independently assigns target hand, preceding actual action and an instruction to imagine or retain the target. Time-locked hardware and ocular or muscle measurements are needed to distinguish imagery, preparation and sensory effects.

| Observed in the released event archive | Count |
| --- | ---: |
| Participant keys | 30 |
| Event files | 240 |
| Rows | 14,400 |
| Instruction–imagery–feedback triplets | 4,800 |
| Triplets per movement class | 1,200 |

All event files have the same five columns. The four action values describe finger or grip movements. Every trial has all three stages in the same order. The response-time field is unused. The channel table lists 32 scalp EEG channels. The file set examined did not establish independent Imagine/Retain assignment, a counterbalanced hand mapping, or a separate hardware-onset record and synchronized EOG and EMG. The native waveform packages were outside the audit scope. The release is ineligible for the proposed contrast on the available evidence. No EEG or decoder effects were examined.

The repository API left the license fields empty. The dataset sidecar declares CC BY 4.0. The published event dictionary has a JSON syntax error at line 18, column 7. The original table headers and all rows were read directly, and the complete triplet counts were independently recreated using a second archive reader. Only original audit code and aggregate counts are included here.

## Design precedents

Twomey, Kelly and O’Connell used visual decisions with a late response mapping. During decision formation the response hand could remain unspecified while the centroparietal decision signal was visible. Hand-selective beta activity depended on when the hand was known. The study motivates independently timing response assignment and matching the required response across imagery and retention conditions. Its mapping varied by block, and the reported time of disclosure alone does not establish the time of random assignment. [Twomey et al.](https://doi.org/10.1523/JNEUROSCI.4162-15.2016)

Eaves et al. used an active observation-and-memory comparison. The observation and imagery conditions had different subsequent demands, so activity before the response could reflect different preparation or memory demands. Bruton et al. made the physical video common to observation and imagery and released the presentation materials, including timing programs. Their recordings are right-hand EMG and eye tracking, and observation came first. These studies support matched stimuli and comparable response demands in a new acquisition. [Eaves et al.](https://doi.org/10.1016/j.bandc.2016.04.013) · [Bruton et al.](https://doi.org/10.1016/j.cortex.2019.10.016) · [Presentation materials](https://doi.org/10.23634/mmu.00624008)

[Versioned data record](https://doi.org/10.6084/m9.figshare.33173546.v4)

From this directory, run `python ao_intake.py` and then `python verify_ao_intake.py`. The first command verifies the pinned Figshare inputs and reports only aggregate counts. The separate count requires Info-ZIP `unzip`. The generated receipts and intermediate reports are local outputs.
