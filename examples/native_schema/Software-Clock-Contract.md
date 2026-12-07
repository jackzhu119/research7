# Software clock bookkeeping without trial values

A MATLAB v5 real-double array stores columns contiguously. Validate
the shape, dtype and payload length before decoding an allowlisted
slice. In the example schema, skip the first column and decode only
columns two through four plus the first three scalar entries of column
five. The second of these scalars is a block number. It is not a clock
anchor. The compressed stream may pass withheld bytes through the
inflater. The numeric decoder does not interpret or retain them.

Let p denote the recorded prompt-program origin, a the recorded
amplifier origin and q an event system timestamp. The two relative
times q−p and q−a differ by a constant within the block. It is possible
for both to give plausible event order and recording coverage while
differing substantially in absolute location. Compare amplifier span
against both N/Fs and (N−1)/Fs, because these encode different sample
endpoint conventions. Duration agreement is insufficient to verify
an absolute event origin or clock drift.

For prompt-relative onsets u_j and desired left and right window
boundaries L and R relative to those onsets, a possible common offset
a0 compatible with recording length D must satisfy
max_j(−u_j−L) ≤ a0 ≤ min_j(D−u_j−R).
This interval uses only recording containment. It does not recover
the time of any physical stimulus edge. Compare stage containment
separately, as time differences within the same declared clock
cancel any common additive shift.
