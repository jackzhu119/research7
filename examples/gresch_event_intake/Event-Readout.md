# Gresch memory location by prescribed finger event coverage

The public source for Gresch et al. specifies left and right index
fingers for F/J. Remembered location and prescribed finger are encoded
separately, while tilt remains bound to finger. The scope was fixed
before counting. Behavioral responses and waveform amplitudes were
outside scope. [Study](https://doi.org/10.1523/JNEUROSCI.2347-24.2025) ·
[Archive](https://osf.io/c56eb/) · [Task](https://osf.io/5ynek/)

## Audit results

- The manifest contains 34 behavioral tables, 34 retrocue EEG files,
  34 interruption-response EEG files and 32 gaze files. One
  interruption-response EEG file is filed in the retrocue folder.
  This is the released roster. Published analyses report 30 people.
- All 22,032 behavioral design rows have the predicted retrocue code.
  All 34 recordings carry the four remembered-side by finger cells
  in each of seven conditions. For each participant, the blank
  condition has 54 trials per cell. The six active conditions also
  cross the interruption's prescribed hand, assigning nine per cell
  to each of eight combinations in each condition.
- The retrocue EEG event arrays have 20,784 rows. All 52 available
  condition codes are present in every retrocue recording and belong
  to the corresponding behavior codebook. All four remembered-side
  by finger cells remain in each of seven conditions for every
  released participant label. Code support does not by itself provide
  exact epoch-to-trial identity or exclude selection effects. The
  response-locked files declare 13,734 rows. Their actual
  response codes were not decoded.
- All 68 FIF files declare a 250 Hz epoch grid. Retrocue epochs span
  −200 to +4,200 ms and interruption-response epochs −400 to +400 ms
  on the saved relative grid. All name C3/Cz/C4. The processed
  waveform headers have no named EOG, optical, key or EMG channel.
  Raw EOG is reported by the publication. Neither source supplies an
  independently verified mechanical press or optical clock here.

The blank delay provides the clearest prospective contrast for fixed
prescribed finger versus remembered side before the task permits
the planned memory response. This does not show that the finger was
motionless. Tilt and prescribed finger are inseparable. Actual
physical display timing and the construction of the response-locked
zero still require upstream provenance. No EEG effect is estimated
and no change to the frozen Imagine–Retain or Nasrawi analysis follows.
[Clock source note](Source-Clock.md)

## Reproduction

Run `python freeze.py` to pin public OSF file identities. Then run
`python audit_gresch.py` and `python independently_verify.py`. The
transport uses bounded FIF byte ranges, skips metadata blocks with
trial outcomes, and stops parsing at the waveform tag. The independent
recount verifies cell counts through SQL. The private working ledger
and participant-level data do not belong in the public repository.
