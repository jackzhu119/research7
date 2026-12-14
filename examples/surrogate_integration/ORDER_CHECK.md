# Checking the order of averaging and ranking

For a fixed reader, person and ranking block, let I denote the AUROC on intact trials. T4 averages four AUROCs, one per randomized version of all the trials. M4 is a single AUROC of the trialwise mean of the same four surrogate probabilities. Use the same right and left trials and the same frozen fit. Compute each of these quantities before averaging over fits, runs or people.

    I − T4 = (I − M4) + (M4 − T4)

This descriptive identity separates a change of ranking order from the residual at a **finite** draw budget. Neither term identifies a neural mechanism. M4 − T4 can have either sign. It differs from changing the set of random draws, which introduces an additional sampling term. The four-draw comparison is a retrospective sensitivity analysis, separate from the 32-draw protocol. No study is pooled and no individual is removed to improve a result.

## Running the checks

Use Python 3.11 or later with NumPy and SciPy. Run with assertions enabled. Run `python test_four_draw.py` for a synthetic tie, constant-score and order-reversal test. No files from a participant are needed for this test.

With access to the corresponding archived tables, run `python four_draw.py ROOT NEW_OUTPUT`. ROOT contains these subdirectories.

- `PhasePilot2/results` contains one gzip CSV per source fit with subject, cohort, key, seed, rep, y, original and score columns, plus by-subject.csv with original and projected AUROCs.
- `BondiPilot/results` contains source-geometry per-run CSV files ending in -source.csv.gz. The frozen primary indicator selects the original ranking blocks.
- `MetroXRAINEPilot/results/checkpoints` supplies only the files ending in -main.csv.gz from the original analysis. Both external folders keep participant_metrics.csv under results. Their trial tables include subject, run, key, y, seed, rep, original and repaired.

The script requires the entire declared inventory. It checks class totals, keys, complete fit and draw panels, participant values, direct pair counts and midranks. Output tables contain participant information. Follow the source-specific usage agreements.

The separate command `python check_effects.py ANALYSIS ORIGINAL_TABLE BONDI_RESULTS METRO_RESULTS NEW_JSON` verifies the 32-draw participant summaries and the two archived external primary estimates. ANALYSIS contains Participants.csv and Results.json from aggregate.py. ORIGINAL_TABLE is by-subject.csv. Each external results directory has summary.json with participant table checksums. The deletion ranges describe influence on the full mean. They are neither selected subgroups nor confidence limits.

This directory supplies original analysis code and a synthetic check. Participant files, frozen model assets and restricted project material are outside this distribution.
