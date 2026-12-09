# Paired AUROC under shared clock uncertainty

## Scientific scope

Assume one continuous clock segment and an independently calibrated set of possible affine maps from physical event time to native sample coordinate. A common offset \(a\) and drift \(b\) produce normalized native anchors
\[
k_i(a,b)=\left\lceil n_i+a+b u_i\right\rceil.
\]
Here \(n_i\) is the nominal (possibly fractional) onset and \(u_i\) the fixed drift coordinate of trial \(i\). All endpoints of the existing paired windows depend on the same anchor. The oracle in this synthetic audit supplies each planned trial's frozen pre and post score for every allowed anchor. It preserves all planned labels and both windows through every calculation. A missing required score leaves the whole sharp complete-score envelope indeterminate. Do not drop a trial or clock history to improve feasibility or fit. The Counterbalance V2 estimate at its locked physical anchor remains the primary analysis.

## Exact geometry

The closed calibration region is a bounded rectangle intersected with non-strict affine inequalities. A change of native anchor can occur only where \(n_i+a+b u_i=j\) for an integer \(j\). The fixed candidate anchors are finite. For each drift coordinate, the onset lines and calibration boundaries intersect its vertical offset slice. Between consecutive line intersections or vertical bounds in the drift direction, the vertical ordering cannot change inside the enclosing rectangle. Sweep the critical drift points and midpoints of their intervals. At every such slice evaluate all vertical boundary points and all intervening midpoints, retaining points that satisfy the closed calibration domain. This visits every realizable anchor vector, including degenerate regions and vectors only on a boundary. For an exact integer onset the endpoint convention is \(k-1<n_i+a+b u_i\le k\).

Independently, enumerate candidate anchor vectors using enclosing-rectangle bounds. For each vector intersect the region with its lower and upper anchor halfplanes, temporarily replacing strict lower bounds by closed ones. If the resulting compact polytope has no vertices it is infeasible. If it has vertices, all lower constraints have a strict common witness exactly when the mean of its vertices satisfies every lower constraint strictly. This follows because each linear slack is nonnegative at every vertex and any positive slack anywhere on the polytope must be positive at at least one vertex. The test also covers a point or a line segment. It requires no floating-point tolerance.

Calculate the half-tie AUROCs for the four time-by-instruction cells at each admissible anchor vector, then take the extrema of the whole paired interaction. The independent score check instead averages the post-minus-pre pairwise rank changes for identical right/left trial pairs inside each instruction and subtracts the resulting Retain term. Both enumerate the same attainable values when the clock model and fixed score table hold.

## Synthetic checks

One common-offset fixture reverses pre and post ranks together. Its four separate AUROC intervals each span 0 to 1, so subtracting their independent extrema gives an outer interval of [-2,2]. Every jointly possible clock gives the paired interaction exactly 0.

The offset/drift fixture with coupled calibration constraints yields 19 exact anchor vectors. Its joint interval is [-7/4,1], while separate marginal arithmetic yields [-2,2]. An additional fixture contains an anchor vector reachable only at a single boundary point. Coincident break lines, a point domain, a drift constraint that collapses the domain to a line, an empty domain, exact score ties, and an unavailable score were checked. The two implementations agree on all seven geometry or score fixtures.

## Application limits

An affine bracket needs independent calibration. A good software timestamp fit by itself does not bound audio or display onset inside the calibration interval. Segment resets, unbounded within-run nonlinear drift, unknown earliest-ear order, or event-specific residuals outside the bracket invalidate this simple model. A separate feasible region is needed for each documented segment, with no extrapolation over restarts. An optical calibration on one published display cannot set the physical audio clock in a different study.

Within the supported model the interval is sharp for the fixed score table. It is a timing sensitivity result, with no changes to sample inclusion, clock choice, outcome definition, or frozen eligibility. This implementation uses only rational synthetic values and did not read or score participant data. In a fresh directory with the frozen input manifest, run `python run_clock.py` using Python 3.10 or later.
