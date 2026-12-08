# Timing and response interpretation in the Gresch archive

The paper explicitly instructs left and right index fingers on F and J.
Within a delay condition, remembered hemifield and tilt-linked
prescribed hand have distinct task codes. Comparing left versus right
remembered position with the prescribed hand fixed addresses a
visual-location question. Comparing prescribed hands still changes
tilt. The blank delay contains no intended interruption or
interruption hand and still requires future orientation recall.
[Paper](https://doi.org/10.1523/JNEUROSCI.2347-24.2025)

The archive exposes retrocue- and interruption-response-locked
preprocessed FIF files. The file name and fields can establish the
relative epoch grid. They cannot establish that the saved event index
measures physical onset. Task code sends the retrocue's EEG trigger on
a requested window flip. No photodiode calibration was confirmed.

For interruption responses the program retrieves keys before queueing
TTL on a following flip. The task does not specify the keyboard
backend in that call. In the published PsychoPy version, PTB and
ioHub can wait for key release by default even when the returned
reaction time represents key-down. The final memory response uses a
different keyboard call with waitRelease=False. An EEG event marked
after a display flip and a behavioral RT therefore cannot be
interchanged. The released epoch-generation code found in this intake
does not resolve which event timing was used for the interruption
epoch zero. The paper describes EOG and EEG, with no verified
forearm EMG or mechanical-contact clock in the audited materials.
[Task implementation](https://osf.io/5ynek/) ·
[Keyboard implementation](https://github.com/psychopy/psychopy/blob/2021.2.3/psychopy/hardware/keyboard.py#L217)
