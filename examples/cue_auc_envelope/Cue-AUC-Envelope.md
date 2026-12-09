# Sharp nuisance-only AUROC under conditional context imbalance

Suppose a measured cue stratum \(C=c\) has probability \(p_c\) under the right-key label and \(q_c\) under the left-key label. Within each cue stratum, let \(P_c,Q_c\) be the conditional laws of all finer nuisance context \(U\). Assume an externally justified bound \(\operatorname{TV}(P_c,Q_c)\le\epsilon_c\) for every stratum that occurs with both labels. A label-exclusive cue stratum needs no conditional bound. All AUROCs below use independent draws from the two labels and half credit for ties.

Set \(a_c=p_c(1-\epsilon_c)\), \(b_c=q_c(1-\epsilon_c)\), \(A=\sum_c a_c\), \(B=\sum_c b_c\). The sharp maximum AUROC over compatible nuisance distributions and scores based on \(C,U\) is
\[
M=1-\frac{AB}{2}+\frac12\sum_{c<d}|a_cb_d-a_db_c|.
\]
If one coarse class has zero mass in a stratum, the choice of \(\epsilon_c\) there has no effect. No participant data or decoder scores enter the result.

## Proof and attaining law

Within a stratum with both labels, the common submeasure \(P_c\wedge Q_c\) has mass at least \(1-\epsilon_c\). Thin it proportionately to exactly that mass and write \(P_c,Q_c\) as the common submeasure plus one residual per label, each of mass \(\epsilon_c\). If \(\epsilon_c=1\), take the common submeasure to be zero. The two residuals need not be mutually singular for the actual experiment.

A canonical experiment reports \(c\) and a three-valued state. Its right-exclusive, shared, and left-exclusive states have right/left mass pairs
\[
(p_c\epsilon_c,0),\quad (a_c,b_c),\quad (0,q_c\epsilon_c).
\]
A label-independent randomization maps the shared state to a draw from the normalized common submeasure and each exclusive state to a draw from its own normalized residual. States of mass zero require no draw. Hence any admissible finer context is obtainable from the canonical one without access to the label. A one-label coarse stratum already identifies its label and any latent subdivision can be randomized with its observed law. The canonical experiment itself has conditional total variation \(\epsilon_c\) on doubly supported strata.

To compare two labels with a score, randomly order one right draw and one left draw, then infer which is right. Ranking with half-ties gives accuracy equal to AUROC. Simulating a context from the canonical state cannot improve the optimal pairwise classification accuracy. In the canonical experiment the optimal order is likelihood ratio, because comparing observations \(x,y\) reduces to comparing \(P(x)Q(y)\) with \(P(y)Q(x)\).

Whenever at least one draw is from its canonical exclusive state, that comparison is correct. The remaining pairs have total mass \(AB\). The tied-rank baseline contributes \(AB/2\), and each unordered pair of distinct shared strata contributes an extra \(|a_cb_d-a_db_c|/2\) after likelihood-ratio ordering. Adding yields the displayed formula. The same decomposition remains valid when a shared atom has a label-exclusive coarse stratum.

## Design interpretation

For a uniform bound \(\epsilon\), write \(M_0\) for the measured-cue optimum. Then \(M(\epsilon)=1-(1-\epsilon)^2(1-M_0)\). For a hypothetical AUROC \(u\) between \(M_0\) and 1 and \(M_0<1\), the smallest common cap compatible with \(u\) under this envelope is \(1-\sqrt{(1-u)/(1-M_0)}\). This is a sensitivity calculation. Known coarser balance supplies no upper bound on the richer context's conditional TV. When measured cues are perfectly balanced, a conditional cap of 0.10 still permits nuisance-only AUROC 0.595. An unobserved deterministic codebook can instead give a cap of 1 and allow perfect ranking.

Conditional TV is an assumption about the nuisance state, including any mapping or prior context a scorer can exploit. It differs from agreement on the marginal likelihood of a cue and from the retention probability used in a separate post-selection analysis. The result concerns population ranking and is no finite-sample or causal bound. A useful experiment must independently justify a bound on the nuisance variables or randomize the assignment after sealing the pre-window record.

## Verification

The primary integer-mass cross-product enumeration evaluates 40,000 tables and reproduces the sharp formula for all 64 declared cap combinations. A separate sorted-likelihood-ratio implementation uses a different mass grid and checks five cases, including disjoint supports and one-label strata. Run `python run_envelope.py` and `python independent_check.py` in a fresh directory with the matching manifest and protocol. Only Python's standard library is required. This work uses the statistical-experiment ordering and optimal bipartite ranking as mathematical tools. [Blackwell 1953](https://doi.org/10.1214/aoms/1177729032) · [Clémençon, Lugosi, and Vayatis 2008](https://doi.org/10.1214/009052607000000910)
