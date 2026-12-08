# Rewarded switching as a same-probe response-key control

This audit uses the Arnau et al. public archives to ask whether probe features can be held constant while the prescribed response key reverses within a participant. Scopes were pinned before aggregate counting. EEG waveforms, key traces, response accuracy and reaction times were outside the analysis. [Article](https://doi.org/10.1016/j.cortex.2024.08.004) · [Raw release](https://doi.org/10.5281/zenodo.13753036) · [Task source and cleaned trial tables](https://osf.io/ndgst/)

## What is present

- All 26 raw BrainVision triplets have a 1 kHz clock, 128 declared channels and named LeftKey and RightKey channels. Across the marker files, 43,228 rule-cue events match the probe event code and order. Their digital intervals span 798–820 ms. All 32 rule/probe conditions occur in every recording. The workbook's star-onset family is absent under the declared 1–32 codes. The archive was read through exact ranges and member CRCs. The published full-archive checksum was not evaluated, since the waveform bodies were never downloaded.
- The OSF cleaned release has 26 trial tables and 35,955 rows. Raw and cleaned rosters share 25 repository labels, with one label unique to each. Matching by list position would incorrectly treat the two as the same roster. This check makes no assumptions about whether the differing labels refer to the same person.
- In all 26 cleaned tables, the computed prescription agreed with every declared correct-key field. Color level, orientation level, both screen locations, reward status and cue family match across rules for 3,404 distinct participant-level configurations with opposite prescribed keys. There are 872 distinct configurations retaining the same block as well. All 26 people have same-block matches, median 36 and range 16–55 per person. Each count refers to a matched configuration within a person or within a person and block. It is neither a trial-pair count nor a future score denominator. An independent byte reader and SQL join reproduced the counts.

## Inference and boundaries

The exact-position contrast can challenge a probe-feature and location-only explanation. It changes the instruction cue before the probe, so rule maintenance, selective attention and stimulus-to-response translation remain competing explanations. The experiment and acquisition channels establish left and right response keys. They do not give independent evidence of each finger or anatomical hand. The numeric alternate-color code is used because source labels vary. Pixel identity, optical onset and timing of the actual press have not been confirmed in this audit. Named channels and millisecond digital marks are not physical validation.

The preregistered imagery-versus-retention study and the frozen preparation study remain separate. An eventual analysis would require a verifiable raw-to-cleaned trial crosswalk, measured pre-response timing, a matched rule-cue control and a separately fixed scientific protocol. The two assays here establish support in public source data only.

## Reproduction

Run `python audit_arnau.py` after installing `openpyxl`. The selected native members and trigger workbook are verified into a local source cache. Then run `python freeze_position.py`, `python audit_positions.py` and `python verify_intakes.py`. The second audit downloads the 26 pinned OSF tables and parses only specified design columns. Third-party archives and participant-level files are not distributed here.
