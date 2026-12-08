# Prospective report-hand timing intervention

This is a separate design exercise. Keep the original Imagine–Retain
primary task, cohort and analysis intact. In a future independently
locked comparison, vary knowledge of the eventual report hand.
The current trial's assigned overt hand \(P\), designated target
hand \(Y\), and Imagine/Retain instruction \(T\) are as in the
original factorial. Randomize an Early/Late indicator \(K\) and
the eventual report hand \(R\) independently of these assignments.
Use equal effort, post-window deadline and probe logic in both
conditions. Match and counterbalance the early physical response
cue and Late placeholder. A cue effect on preparation remains
possible and must be checked in the signed mapping contrasts.

In Early trials, reveal \(R\) before the first protected window.
Analyze Imagine minus Retain hand-readout changes within each
fixed \(R\), keeping both values of \(Y\) in the stratum. This
avoids equating target hand and response hand by analyzing only
congruent or incongruent trials. In Late trials generate \(R\)
after the score-window input and its own availability have been
sealed. Record the randomization, physical reveal and deadline
separately. Post-reveal errors or follow-up availability are not
part of the pre-reveal leakage check.

Under fresh independent assignment after sealing, the protected
prefix and its availability are invariant to counterfactual
choices of \(R\). A policy that reads an unissued response token
or selects a prefix using post-reveal data invalidates that
negative control. Earlier trials may affect the current prefix
without affecting this conditional reasoning. In Early trials,
an independently verified response-hand signal can serve as a
positive assay of assigned preparation. A target-hand effect
within fixed assigned \(R\) and before the Late \(R\) exists
would rule out contribution solely from knowledge of the
assigned report effector. Distinguishing intended imagery from
spontaneous preparation of the imagined limb or target-linked
ocular behavior needs further evidence and measurement.

## Exact trial-budget calculation

The full within-mapping Early comparison uses the \(2^4=16\)
cells of \(P,Y,T,R\). The Late primary comparison averages over
unissued \(R\), so its within-mapping support uses the \(2^3=8\)
cells of \(P,Y,T\). Under independent fair assignments for \(K\)
and the other factors, an Early cell has probability \(1/32\)
and a Late cell probability \(1/16\).

For \(n\) independent trials in one mapping, inclusion–exclusion
gives the following exact probability that every required cell
appears at least once.
\[
p_n=\sum_{i=0}^{16}\sum_{j=0}^{8}(-1)^{i+j}
 {16\choose i}{8\choose j}
 \left(\frac{32-i-2j}{32}\right)^n.
\]
For four independently randomized mapping runs the full participant
support probability is \(p_n^4\). The independent checker instead
counts weighted trial sequences by the number of observed Early
and Late cells. A state \((i,j)\) has transition weights
\(i+2j\) for another observation in an occupied cell,
\(16-i\) for a new Early cell and \(2(8-j)\) for a new Late cell.
The exact rational answers from the two calculations agree.

This is a best-case planned support calculation for a possible
new design. It assumes no dropout, missingness or imbalance
beyond the randomization. A single observation in a cell only
establishes mathematical support and can leave an estimate
imprecise. The synthetic chronology fixtures exercise the
information-release sequence. They report no human or hardware
performance.
