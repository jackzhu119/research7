# Horizontal attention control in rewarded task switching

The source tasks place a color Gabor and an orientation Gabor at distinct points on an eight-point ring with a 3° radius. The author program assigns coordinates using the cosine and sine of the eight azimuths. Positions 1 and 7 share a positive nominal horizontal coordinate, 3 and 5 share a negative horizontal coordinate, and 2 and 6 are on the centerline. Their nominal vertical separations are approximately 4.24°, 4.24° and 6°. Position matches describe the program geometry. Physical screen rendering and gaze were outside this audit. [Acquisition archive](https://osf.io/zktd7/)

## Existing design support

We used the previously verified provenance of 34,645 cleaned design rows from 25 shared recording labels. The coverage denominator was all 843 configurations with matching participant, block, reward, cue family, ordered stimulus positions and two physical feature levels. Opposite task rules prescribed opposite keys in each of these configurations. An independent SQL join reproduced the counts.

| Nominal relationship between selectable targets | Matched configurations | People represented | Strata with both key reversal directions at the same ordered positions |
| --- | ---: | ---: | ---: |
| Equal horizontal coordinate | 86 | 23 | 1 |
| Same hemifield and different horizontal coordinates | 146 | 25 | 4 |
| Opposite hemifields | 279 | 25 | 1 |
| One on and one off the centerline | 332 | 25 | 2 |

Of the 86 equal-horizontal configurations, 45 prescribe a left key under the tilt rule and 41 prescribe a right key under that rule. After holding participant, block, reward, cue family and the exact ordered positions fixed while comparing different probe feature configurations, both directions coexist in only one stratum from one individual. Nearby feature configurations from different people or blocks do not supply this stricter within-stratum contrast. These are design configuration counts. No task or score was conditioned on a behavioral outcome. [EEG event source](https://doi.org/10.5281/zenodo.13753036) · [Cleaned position tables](https://osf.io/ndgst/)

## Interpretation

Let (d_m) be the difference in mean frozen scores between tilt and color rules at matched physical configuration (m). Let (z_m=+1) if tilt prescribes the right key and color the left, and (z_m=-1) for the reverse. With both directions represented in the same stratum, comparing (d_m) across directions can cancel a rule or selected-position contribution that is common to the feature configurations in that stratum. Within a configuration, comparing its two rules also removes an additive contribution of the displayed probe. This argument concerns an additive mean-score model. Rule-by-feature selection, vertical attention, gaze and nonlinear contrasts remain separate explanations. The mean-score calculation is a prospective illustration. This audit has no EEG scores and defines no new primary estimator.

The acquisition code keeps the initial physical probe arrangement fixed at a matched configuration. Earlier rule cues differ. Probe duration depends on the first keypress or timeout and can diverge thereafter. Independent optical onset, actual hand use and cue-guided eye or muscle activity are still unverified. This supports a targeted acquisition design and establishes that strong same-position evidence is sparse in the current release. [Article](https://doi.org/10.1016/j.cortex.2024.08.004)

## Reproduction

Generate the verified event intake and crosswalk receipts first. Run `python audit_horizontal.py PRIOR_INTAKE CROSSWALK` from this directory and then `python independently_count.py PRIOR_INTAKE`. The calculations read only the selected design fields and confirm the frozen file digests. They do not download waveform, actual response, reaction time or accuracy data. No third-party source data are copied here.
