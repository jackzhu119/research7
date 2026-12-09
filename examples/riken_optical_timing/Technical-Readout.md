# RIKEN native digital trigger and corner photosensor

The RIKEN 10 kHz visual dataset provides a technical timing control, with digital trigger marks, an analog display sensor and electro-oculography on the same native clock. This audit uses the single preselected public visual run specified in Protocol.json. All 400 planned stimulus transition codes and sample indices match between the native BrainVision marker file and the BIDS event table. Numeric codes define transitions. The descriptive BIDS category for code 17 is inconsistent with the code-16 low-intensity onset for 40 offsets and was not used to group results.

We used only bounded HTTP range reads around the event markers. The raw container is multiplexed, so other channels are interleaved in the byte responses. They were neither decoded nor saved. Stored floats contain only the 750 photosensor samples around each planned marker, ordered by their original occurrence.

| Transition | Measured / planned | Median digital-to-light delay (ms) | Observed minimum and maximum (ms) | Largest estimator difference (ms) |
|---|---:|---:|---:|---:|
| Onset | 200 / 200 | 7.40 | 2.0 to 12.7 | 0.4 |
| Offset | 200 / 200 | 6.15 | 0.7 to 10.9 | 0.1 |

Every onset was a positive step and every offset negative. The two estimators fit a global one-step least-squares split and a local ten-sample contrast, respectively, inside the frozen windows. An independent verifier recalculated the aggregate summaries, checked all 400 retained photosensor spans against their hashes and re-downloaded six prespecified native windows. Both step locations agreed on the independently re-read subset.

These numbers describe the display corner patch and this run. The lower-left checkerboard, retinal exposure, other runs and physical audio use different timing questions. The observed range is descriptive and supplies no validated bound on future or cross-device clock error. The dataset has no bilateral imagery/retain contrast and no model scores were used.

To reproduce the public aggregate, obtain the original VHDR, VMRK and events files at the source and place them in the native header folder using the names expected by the archived scripts. Use the locked manifest and the native file only through range checks, with CC BY-NC 4.0 conditions. This technical report does not redistribute the source signal. [Dataset article](https://doi.org/10.1016/j.dib.2025.112400) · [RIKEN data and license](https://neurodata.riken.jp/id/20251213-001)
