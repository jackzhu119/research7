# Exact sample-grid compatibility for an optical correction

The technical holdout consists of the first native visual run of each available participant in the RIKEN release. It excludes the earlier discovery run. Each run contributes 200 scheduled onsets whose BIDS and BrainVision codes and sample indices agree. The source manifests were frozen before analog values entered the holdout. The frozen constant from discovery is 74 native samples (7.4 ms). Both original photosensor estimators use the same fixed window and preserve all planned entries. Only the display-corner auxiliary channel is decoded.

Write \(m_i\) for a digital marker at 10 kHz and \(d_i\) for its measured optical delay. A 250 Hz grid of phase \(r\) has native stride 40. The measured anchor is \(k_i=\lceil(m_i+d_i-r)/40\rceil\). A correction \(c\) reproduces it exactly when
\[
r+40(k_i-1)-m_i<c\le r+40k_i-m_i .
\]
A universal correction exists precisely when the maximum strict lower bound is smaller than the minimum inclusive upper bound. If the two edge estimates permit the consecutive anchors \(k_i^{\min},\ldots,k_i^{\max}\), replace the lower endpoint by the one for \(k_i^{\min}\) and the upper endpoint by the one for \(k_i^{\max}\). This deliberately favors compatibility. It has no probabilistic or physical calibration coverage interpretation.

The main phase is zero, referenced to native sample zero. All 40 phases appear in the readout without choosing a favorable phase. Independent verification enumerates integer and half-integer corrections because all interval breakpoints lie at integer native coordinates. An empty intersection among measured events refutes exact correction for those measured anchors. An unmeasured event remains in the planned denominator and prevents any claim of full agreement.

The held-out RIKEN runs use the same documented acquisition configuration, with no verified shared device serial. One run is an additional recording from the discovery participant and seven derive from additional participants. Descriptive event error distributions do not treat all onsets as independent people. The illustrative 250 Hz grid does not define a timing correction or change any frozen EEG endpoint in another study. [Dataset](https://neurodata.riken.jp/id/20251213-001) · [Article](https://doi.org/10.1016/j.dib.2025.112400)
