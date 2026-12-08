# Internal and external selection coverage in Experiment 2b

The public release crosses four positions of the remembered target
with four positions of the external search target. The external
position defines the required directional arrow key. The audit used
native EyeLink event messages, selected behavioral design columns and
BioSemi headers. It used no EEG values, gaze trajectories, response
outcomes or scores. [Publication](https://doi.org/10.1126/sciadv.adx8191) ·
[Data and trigger dictionary](https://doi.org/10.5281/zenodo.17209362)

## Observed event coverage

- Each of the 25 behavior files contains 1,536 formal trials and 32
  practice trials. The design locations recreate the archived trigger
  key on all 39,200 rows. There are exactly 96 formal trials in each of
  the 16 cells per person, giving 38,400 formal trials overall.
- Each EyeLink file has one encoding and one search/cue message per
  formal trial. Their chronological condition sequences agree exactly
  with each other and with the formal behavior table for all 25
  recordings. The paired digital EyeLink intervals span 1,503–1,508 ms.
  Practice trials remain in the behavior coverage log.
- There are 72 BDF headers for 24 people, three sessions each. Every
  header includes Status and EXG1–EXG8. Sixty-six headers declare
  1,024 Hz and six declare 2,048 Hz. There are 69 declarations of 73
  channels and three of 80. The paper's standard montage labels are
  applied by analysis code from a layout, rather than serving as the
  literal channel names in these headers.
- The acknowledged EEG recording failure accounts for one behavior/
  eye-only label. No BDF signal or Status pulse was interpreted by this
  audit. EyeLink event times and EEG header rates do not establish
  per-trial EEG/eye clock alignment or physical display onset.

## Scientific boundary

With external target and prescribed arrow held fixed, one can test
whether an independently frozen decoder distinguishes remembered left
versus right. External target and required arrow are coupled when
varying the external direction. The study already quantified internal
and external selection using posterior EEG and eye tracking. New
claims would require a separate frozen decoder-specific protocol and
verified cohort and channel provenance. Distinct recruitment from
Experiment 2a is documented. Overlap with Nasrawi or other laboratory
samples is unknown. This event audit neither changes the frozen
Imagine–Retain endpoint nor initiates scoring.
[Research article](https://doi.org/10.1126/sciadv.adx8191) ·
[Author analysis scripts](https://osf.io/sxq2j/)

## Reproduction

Run `python audit_liu.py` followed by `python independently_verify.py`.
The first program range-reads BDF header prefixes and streams roughly
1.05 GB of compressed public EyeLink text without saving ocular samples.
It retains verified per-file task messages in a local private ledger
and honors the source's Retry-After response. The second derives
behavior condition keys independently and compares event counts and
chronological sequences. Publish the aggregate report only.
