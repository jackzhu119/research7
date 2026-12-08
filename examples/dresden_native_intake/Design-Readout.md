# Dresden Simon–NoGo event eligibility

This audit examined the relationship between screen location and letter-associated hand. It accessed the released BrainVision headers and stimulus markers, Presentation picture events, and the author's v3 mapping. It verified the small archives against their published MD5s and validated exact byte ranges, member CRCs and local SHA-256 fingerprints for the selected members in the 5.61 GB EEG ZIP. No waveform was downloaded. A second reader reproduced the cell counts and order-agreement results. [Data release](https://doi.org/10.25532/OPARA-642)

- 55 BrainVision recording triplets were found. Behavior logs matched 54, of which 52 used v3. Two used v2, for which the examined provider did not document an interchangeable codebook.
- Each of the 52 matched v3 participants has all eight task-presentation event categories in both sources. All 52 logs list 720 events. In the EEG markers, 48 sequences match in length and full code order. The other four contain 629, 719, 719 and 721 events. No row is imputed or removed. These are coverage results and establish no score-level cohort.
- All 55 headers declare 60 channels and 500 Hz, and each marker file declares one segment. None of the 55 headers names an auxiliary ocular, muscular, optical, or hardware-synchronization channel. The paper describes a 256 Hz analysis with stimulus epochs. The archive name and its native headers do not identify exactly how the released waveform relates to those analytic epochs.
- In the 48 exact code-order matches, 34,512 neighboring clock-interval differences ranged from −42.8 to +12.7 ms. These are differences between recorded EEG marker intervals and Presentation log intervals, after expressing each in the documented physical units. They do not measure light-on latency.

## Inference and decision

Within each fixed screen side, a contrast of A against B can challenge a pure screen-location hypothesis. If a score tracks screen side only, parsing trials by compatibility would reverse the direction of a fixed hand score across compatible and incompatible trials. It may reflect sensory input, ocular orienting, or an automatic motor activation on the stimulus side. The letters and their associated hands are always linked. A hand-like signal at fixed screen side can therefore arise from letter encoding. NoGo has no required response hand, and its bold italic font is physically different. NoGo does not assign imagery or active retention.

The paper reports a 200 ms stimulus, actual Go keypresses, and an additional visual warning after 500 ms when a Go response is late. Long postcue windows would combine stimulus-related, response-related and feedback-related activity. Physical timing, equivalent preprocessing and the four event mismatches need resolution before designing any prescoring protocol that uses this cohort. To distinguish a fixed letter source from assigned effector, a future acquisition can reverse the A/B-to-hand mapping within each participant while showing the same letter in the same location. [Original methods](https://doi.org/10.1038/s42003-025-07974-4)

## Reproduction

Run `python audit_dresden.py` followed by `python check_dresden.py`. Only public headers, marker files, and the small author archives are written to a local source cache. The repository distributes the audit implementation and original aggregate reporting. The source archives declare CC BY-NC-SA 4.0 and are not redistributed here.
