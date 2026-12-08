# Response-key identification under cue counterbalance and post-selection

## The question

The source design audit found only one strictly bidirectional
equal-horizontal stratum in the archived rewarded switching task.
A prospective control can independently cross semantic rule, response
key and the physical cue forms while holding the displayed probe fixed.
The construction below gives exact design overlap and an explicit
limit to its interpretation. No EEG data, decoder or selected
participant sample was used. [Motivating experiment](https://doi.org/10.1016/j.cortex.2024.08.004)

## A cue-by-rule design

Let (P=(F_0,F_1)) denote the two fixed binary probe features and
(R) select the attended feature. A binary response mapping (M)
defines the prescribed key (K=F_Roplus M). The physical rule and
mapping symbols are (A=Roplus U) and (B=Moplus V), where (U,V)
are known context codebooks. At fixed (P), choose one trial at each
((A,B,R,K)) tuple. Its source factors are uniquely determined by
(U=Aoplus R), (M=Koplus F_R), and (V=Boplus M).

All 16 tuples are distinct. The eight strata at fixed (P,R,A,B)
each contain both keys, at equal weight in the design. This is the
minimum full support for these four binary coordinates at fixed
probe, with finite-sample precision still unassessed. Under a null
that the complete score distribution depends only on (P,R,A,B),
the key-specific conditional score distributions coincide, so
tie-aware AUROC is (1/2). Equal stratum weights also preserve
that null across aggregation. The conclusion allows arbitrary
interactions among the current cue forms and selected feature.

The codebook context provides an exact rival. In the same cells,
(K=Boplus Voplus F_R). Conditioning additionally on (V)
eliminates key overlap. A score that represents only this joint
semantic rule can attain AUROC (1) without an action-preparation
component. Thus neither matched physical cue forms nor a rank
advantage alone demonstrate motor preparation. For an anatomical
hand claim, spatial key location and hand use need their own design.

Two independent enumerators found 384 design rows across 24 physical
probe definitions. All 192 strata by current symbols and rule
had both keys. All 384 strata additionally fixing both codebooks had
one key. The explicit synthetic audit checked 12,288 ordinal score
assignments from current cue pairs, plus 48 context-parity oracles.

## Late reveal and eligibility defined before the reveal

Draw (M) by an independent fair draw after sealing the pre-window
score and its eligibility. Conditional on any fixed pre history,
(F_R) is fixed and the future (K) is fair. Under this schedule
any pre-window score has population AUROC (1/2) for the later
key. The finite enumeration verified both future keys across all
64 predefined pre histories. A balancing quota determined by past
assignments can make the last draw predictable. A separate late
control can use unquotaed independent draws and keep the realized
counts.

A 16-case counterexample demonstrates outcome-dependent selection.
Let binary pre score (S), future key (K), and a post-window
variable (W) be mutually independent before selection. (S,K) are
fair and (W) is uniform on four states. Retain three of the four
(W) states whenever (S=K), and one when (S
e K). Four of eight
observations remain for each key and each original score value. The
full-data AUROC is (1/2). The retained right-key scores consist of
three highs and one low, with the reverse for left, giving AUROC
(3/4). This can model selecting by post-window behavior that is
more likely to succeed when a pre-existing bias agrees with the
later assignment. Balanced retention by key does not break the
conditioning path.

## Sharp selection bound

Let (r_R,r_L>0) be the conditional retention probabilities for
right and left. Assume the common pre-score law (Sperp K) before
selection. The sharp upper bound under arbitrary post-window
selection, over continuous common score laws, is
[
  operatorname{AUROC}_{m selected}
  le 1-rac{[(r_R+r_L-1)_+]^2}{2r_Rr_L}.
]

To see this, transform the common pre-score law to uniform ranks
(Uin[0,1]). Independent uniform jitter within tied ranks represents
half-ties. The selected right ranks have CDF at least
(max(0,u-(1-r_R))/r_R). The selected left ranks have CDF at
most (min(1,u/r_L)). These inequalities follow because discarded
mass is at most (1-r_R) and retained mass below (u) is at most
(u), respectively. Comparing independent retained ranks therefore
cannot give higher right-win probability than retaining the upper
(r_R) interval for right and the lower (r_L) interval for left.
The overlap of these intervals is ((r_R+r_L-1)_+). Within the
product of retained intervals, the wrong-order triangle has area
half the squared overlap. Dividing by (r_Rr_L) yields the bound,
which is reached by the extremal intervals. For a fixed discrete
score law, attainable values can be narrower.

Exact verification used all 20,098 nonempty subset pairs for two
finite ordered score grids. The sharp formula matched all 85
retention classes. At equal 90% retention, the upper bound is
(49/81), about 0.605. These figures are sensitivity examples,
not criteria for keeping or rejecting data. The protection for a
future late-key check is to bind all eligible pre-window scores to
a record before each independent draw. Later behavior and dropout
can be reported separately without conditioning the pre-window
analysis on them.

## Reproduction and scope

The frozen protocols are in Protocol.json and Selection-Protocol.json.
To reproduce the primary synthetic audit, run
`python verify_factorial.py PATH_TO_VERIFIED_ARNAU_GEOMETRY_RECEIPTS`
from this directory using the previously sealed geometry receipts.
The independent `python independently_verify.py` re-derives the
design and retention result from the released synthetic readout and
does not reopen participant data. This prospective study is separate
from the two frozen EEG analyses. There was no EEG acquisition,
fitting or scoring.
