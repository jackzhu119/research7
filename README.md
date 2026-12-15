# Decision stability in motor imagery EEG decoding

Analysis code for a frozen three-channel decoder evaluated on cross-spectrum-preserving surrogates. The four cohorts comprise 105 participants and 7,500 physical trials. This repository contains the intervention, paired decision and ranking analyses, verification routines and figure code. It does not distribute EEG recordings, model checkpoints, trial predictions or individual results.

## Run the numerical tests

Use Python 3.12 in a clean environment. The tests use deterministic synthetic arrays.

```sh
python -m pip install -r requirements.txt
python -m unittest -v
```

## Generate paired surrogates

Pass a float32 array of model inputs with shape (trials, 3, 500) in C3, Cz, C4 order at 250 Hz, after the preprocessing and alignment described in the paper. Keys are unique strings identifying the physical trials. Use the same keys and draw identifiers across the five frozen fits.

```python
import numpy as np
from surrogates import paired, fidelity, log_covariance

x = np.random.default_rng(13).standard_normal((8, 3, 500)).astype("f")
keys = [f"example/{i}" for i in range(len(x))]
projected, plain = paired(x, keys, draw=0)
print({k: v.max() for k, v in fidelity(x, projected).items()})
print(log_covariance(projected).shape)
```

At every interior frequency a single complex rotation acts on all three channels. DC and Nyquist stay fixed. The projected arm alternates channel rank replacement and spectral projection 24 times, finishing on the spectrum. The same starting rotation supplies the plain arm. Spectral preservation is exact in arithmetic and subject to rounding at model precision. Marginal matching is approximate. The log-covariance check uses demeaned samples, divisor 499 and eigenvalue floor 1e-10.

## Compare ranking with averaging

For one block and one fit, call `integration.block(y, intact, panel)`. Labels are zero for left and one for right. Supply one intact probability per trial and a trial-by-draw matrix of right-hand probabilities. Ties receive half credit. Scores are in AUROC fractions. Multiply differences by 100 for percentage points.

| Output | Quantity |
| --- | --- |
| intact | I, AUROC of intact scores |
| randomized | T_D, mean of D draw-specific AUROCs |
| integrated | M_D, AUROC of trialwise mean probabilities |
| total | I − T_D |
| residual | I − M_D |
| order_effect | M_D − T_D |

The last two rows sum to the total on the same draws. A new draw set adds a separate change in T. The residual depends on the finite panel and the particular decoder.

| Cohort | People | Left / right | Ranking blocks | Role |
| --- | ---: | ---: | --- | --- |
| Eye-BCI | 31 | 1260 / 1260 | 31 participants | Development |
| PhysioNet | 30 | 683 / 667 | 30 participants | Development |
| Bondi | 17 | 600 / 600 | 50 runs | External |
| MetroXRAINE | 27 | 1215 / 1215 | 81 runs | External |

Average across fits within each block, runs within each participant, then participants equally within cohort. Use the paired participant differences for intervals. The original endpoint is I − T_4. The four-draw order analysis is retrospective. The 32-draw analysis reuses the development cohorts with separate new draws.

## Measure changes in individual decisions

The change and inspection analyses are retrospective. Apply the original threshold separately to each fit. A right-hand probability of at least 0.5 gives a right-hand decision. For one fit and block, use the same arrays as for `integration.block`.

```python
from decisions import paired_changes, review_order
import numpy as np

labels = [0, 0, 1, 1]
scores = [.1, .9, .2, .8]
alternative = [.9, .1, .2, .8]
r = paired_changes(labels, scores, alternative)
print(r["change"], r["net"], r["gross"], r["net_auc"])  # 0.5 0.0 1.0 0.0
# For an offline review pass all intact fits, here illustrated with one.
order = review_order(np.array([scores]))
print(order[:len(order)//4])
```

* `change` is the fraction of trial and draw comparisons in which the class changes. It equals `worse` plus `better`. Their difference `net` is the loss in ordinary accuracy. All three rates use every comparison in the block.
* For each right-left pair in each draw, `loss` and `gain` partition the change in concordance credit. Their difference is the AUROC loss. Their sum `gross` counts a change involving a tie as one half. `strict` counts only outright reversals.
* `review_order` sorts physical trials within a block by the mean across fits of the absolute intact margin from 0.5. Supply trials in key order for deterministic ties. To evaluate a review of up to a quarter of each block, `review_block` uses the full perturbed array (fits by trials by draws). Aggregate the captured and total rates separately across runs and participants, then divide. Participants without changes stay in the calculation. This assesses offline inspection of changed decisions, including corrections. It does not estimate clinical risk or the error rate in an unscored stream.

## Replay from archived scores

These commands require authorised local input files. They do not train a network or retrieve any participant records. Leave assertions enabled. Use fresh output paths and keep all results private.

* `inputs/PhasePilot2/results` contains `by-subject.csv` and one `SEED.csv.gz` per fit (13, 29, 47, 71, 101), with subject, cohort, key, y, seed, rep, original and score columns.
* `inputs/BondiPilot/results` contains the source-geometry files ending in `-source.csv.gz` with geometry and primary fields. `inputs/MetroXRAINEPilot/results/checkpoints` contains the files ending in `-main.csv.gz` with window and valid fields. Both use subject, run, key, y, seed, rep, original, repaired, shift, cov_original and cov_repaired. Each external results directory also contains participant_metrics.csv and summary.json. Draw IDs are 0–3.
* `inputs/run` contains Completion.json and panels/ with one NPZ per development participant. Each holds keys, y, intact (5 × trials), scores (2 × 5 × trials × 32), qc (2 × trials × 32 × 4), fingerprint, models and draws (12000–12031). Arm order is projected then plain. The quality columns are relative cross-periodogram error, relative sorted-amplitude error, maximum absolute circular similarity and relative covariance error.

```sh
mkdir -p outputs
python four_draw.py inputs outputs/four
python aggregate.py inputs/run inputs/PhasePilot2/results/by-subject.csv outputs/development
python check_effects.py outputs/development inputs/PhasePilot2/results/by-subject.csv inputs/BondiPilot/results inputs/MetroXRAINEPilot/results outputs/checks.json
python decisions.py inputs outputs/decisions
python figures.py --tables outputs/decisions outputs/figures
```

The four-draw program checks trial pairing, counts, identical comparator AUROCs, midranks against pair counts and archived participant values. The development analysis verifies panel hashes, the Brier decomposition and the ranking calculations using `direct.py`. The decision analysis checks panel identity, verifies the two decompositions and calculates participant intervals and inspection curves. Its summary.json and review.json contain aggregate values in fractions. Its people.csv contains participant results. The last command writes both figures as PDF and 600 dpi PNG. Its local values.json contains unlabelled paired participant rates and cohort summaries and can be reused with `python figures.py --values outputs/figures/values.json outputs/redraw`.

## Sources

The study uses the [SincAdaptNet architecture](https://openreview.net/forum?id=VDg6Pv4S3v), [common-phase Fourier surrogates](https://doi.org/10.1103/PhysRevLett.73.951) and [iterative amplitude adjustment](https://doi.org/10.1103/PhysRevLett.77.635). The source is [BCI Competition IV 2a](https://bnci-horizon-2020.eu/database/data-sets). The evaluation data are [Eye-BCI](https://doi.org/10.5281/zenodo.18970793), [PhysioNet](https://doi.org/10.13026/C28G6P), [Bondi](https://doi.org/10.1184/R1/29264621.v1) and [MetroXRAINE](https://metroxraine.org/metroxraine2022/contest-dataset). Follow each provider's terms and citation instructions.
