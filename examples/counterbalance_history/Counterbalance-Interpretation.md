# Counterbalanced decoding and prior-response carryover

This analysis concerns design and synthetic controls. The frozen primary
comparison remains the Imagine-minus-Retain difference in post-minus-pre
target-hand AUROC, averaged across the four mappings and both levels of
assigned preceding overt hand. It is an intention-to-treat contrast of
the instruction under the implemented acquisition conditions.

## Same AUROC from two different mechanisms

Within each frozen stratum let the right-hand score be
\(S=bY+cU+\sigma Z\). The current designated hand \(Y\) and previous-trial
actual response \(U\) are coded as independent balanced signs. \(Z\)
is standard normal noise independent of both. The term \(bY\) can be a
persistent hand representation present before the final instruction.
For independent score draws from right and left trials the AUROC is
\[
 A(b,c,\sigma)=\tfrac12\Phi(2b/\sqrt2\sigma)
   +\tfrac14\Phi((2b-2c)/\sqrt2\sigma)
   +\tfrac14\Phi((2b+2c)/\sqrt2\sigma).
\]
This expression does not require a difference in previous-response
frequency between the randomized conditions. The conditioning on
the current preceding overt grip does not determine \(U\).

Use identical pre-window distributions for Imagine and Retain.
Keep Retain unchanged after the instruction. The Imagine instruction
can attenuate the previous-response component \(cU\) while leaving
the current-hand coefficient \(b\) fixed. This can raise AUROC.
A second mechanism can hold \(c\) constant and increase \(b\) to
produce exactly the same AUROC, since \(A\) is continuous and strictly
increasing in \(b\). Both mechanisms can occupy the mapping-invariant
component. Cue-mapping reversal alone cannot distinguish them.

A jointly prespecified score-gap diagnostic in the same fixed
score units can distinguish these two specific examples. Their
left/right mean gaps are \(2b\), independent of \(c\).
An AUROC comparison pairing right and left trials only within a
common, genuinely observed prior-response state also removes
the additive \(cU\) term in this example. These are distinct candidate
mechanism diagnostics, not replacements for the primary. The common
history comparison requires both target hands within each relevant
state and a transparent coverage check. Other response interactions,
nonadditivity, or task-dependent noise may still confound mechanistic
interpretation.

## What the physical counterbalance supports

In the frozen design let \(u\) be the visual hand mapping bit and
\(v\) the final instruction tone mapping bit. With comparable
physical response distributions across runs, flipping \(u\) alone
complements hand AUROC and flipping \(v\) alone exchanges the two
task labels for a physical-cue-only model. Its mapping parity is
therefore odd under both flips. Rearranging the existing four
mapping contrasts into their even and odd components can flag
these patterns. The contrast averaged over mappings does not
separate all semantic, physiological and time-dependent effects.

For the four Williams rows the visual trajectories are 0011,
0101, 1100 and 1010, all distinct. Fixing the actual physical visual
symbols and designated hands determines the visual trajectory,
hence the whole row and its tone assignment. Consequently the
specific conditional randomization that also holds physical tone
sequences fixed has no remaining isolated instruction shuffle.
This restriction does not invalidate the randomized primary
instruction comparison. It limits that additional conditional
interpretation. Earlier task history may affect later pre-window
scores. Any concealed-current-instruction diagnostic must respect
sequential randomization and use features fully defined before
that instruction.

## Preserve physical history in the future acquisition

The engineering replay uses only synthetic neutral side codes and
explicit attempt, stream, event and native sample keys. Its 11 cases
include a prior response different from the planned hand, a long hold
into the next trial, a missing release, a duplicate or conflicting
release, a missing or dual-sided current grip, a restarted clock,
an aborted attempt and a missing physical audio onset. It retains
all fixture rows. Planned offsets remain distinct from measured
offsets. The earlier of two measured physical audio onsets defines
the synthetic time anchor. A declared predecessor in a restarted
clock cannot supply elapsed time in the new stream.

For a real acquisition, preserve the preceding physical cue,
mapping, probe, press and release times, feedback offset, current
grip evidence and bilateral physical audio marks. The previous
tone time establishes elapsed time since a recorded cue, not
elapsed time since a cognitive state ended. The synthetic replay
verifies lineage logic and formulae. It does not certify an actual
device, filter state, timing distribution or human response.
