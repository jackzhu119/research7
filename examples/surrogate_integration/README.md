# How random surrogate draws can change a decoder's AUROC

A decoder can be sensitive to a perturbation even if the original phase supplies no label information beyond the spectrum. This analysis compares two orders of integration for fixed physical trials. It does not retrain or tune the model.

For one person and one frozen fit let I denote intact AUROC. Define T as mean AUROC across R independent randomizations of all trials. Define M as AUROC computed on the trialwise mean probabilities from those same draws. Each comparison counts a tie as half. Write S4 for the earlier published four-draw mean. The following accounting identity refers to finite panels.

    I − S4 = (I − M) + (M − T) + (T − S4)

The first term is the residual against a finite integrated response. The second measures the effect of changing the order of ranking and averaging. The third accounts for replacing the original draws by the new ones. No term is a physiological fraction. A small or uncertain residual alone does not establish sufficiency or equivalence.

## A counterexample and its limits

Take 20 equally spaced points t on one period and x(t) = A cos(t) + 0.4 cos(3t), with A = 1 on the left and 2 on the right. Its power at the fundamental already determines the label perfectly. Both original classes have phase zero. Use the score 0.5 + 0.2(A − 1.5) + 0.2 sin(φ), where φ is the phase of the fundamental. Independently set each trial's fundamental phase to either π/2 or −π/2 with equal probabilities and keep the third harmonic fixed. This preserves the whole periodogram. Neither case is a signed shift, since a signed shift giving phase φ to the fundamental would give phase 3φ modulo 2π to the third harmonic. Multiple proportional channels give the same example with matched complex cross-periodograms.

The original pair is ranked correctly. Three of the four equally likely phase pairs have the right ordering. The two expected scores recover the original ordering. Hence the ordering effect is +0.25 despite zero additional label information given the spectrum. Conversely a left score of 0.5 and right scores 0.51, 0.51, 0.51, 0.05 give an ordering effect of −0.75. There is no general monotonicity. The two-point phase law is an existence proof, distinct from the continuous rotation and rank projections of the human-data protocol.

## What integration estimates

At each nonzero interior frequency, any two vectors with the same rank-one outer product differ by one scalar phase. Uniform independent rotations absorb those phase differences in law. Thus the ideal plain-phase mean response is a function of the global cross-periodogram **and the fixed signed real endpoints**, conditional on fixed input preprocessing and weights. The finite random approximation still depends on the draw bank. In the projected arm the channelwise sorted amplitudes are additional inputs. The spectral projection at a nonzero inner product is invariant to the representative Fourier phase by cancellation. The implementation's exact-zero fallback returns the original representative, which need not be invariant. Projection, rounding and finite integration preclude treating this arm as a function of the spectrum alone.

For a fixed label y, let Z be the random score, μ its mean and σ² its conditional variance. Expanding the square yields E[(Z−y)²] = (μ−y)² + σ². For R independent draws the expected squared loss of the sample mean adds σ²/R. Subtracting sample variance divided by R estimates the limiting squared loss without bias. Equivalently, average (Zr−y)(Zs−y) over distinct r,s. This secondary identity does not give a bias correction for AUROC, a discontinuous functional of pair margins. It makes no assertion about elicited brain activity.

## Running the checks

Run `python test_integration.py` with NumPy and SciPy. The deterministic checks include ties, varying block sizes and a constant-score control. The code checks both signs of the ordering effect and directly compares pair counts with average ranks. `Synthetic.json` contains the expected small test outputs. These are mathematical examples only.

`assay.py` and `run_panels.py` are adapters to the original frozen source modules and experiment manifest. The private inputs, run manifest with file locations, weights and participant results are excluded. `aggregate.py` takes a sealed panel directory, an archived participant CSV and a new output directory. It checks every model and draw block with `direct.py`. A CPU environment with Python 3.12, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3, scikit-learn 1.8.0 and PyTorch 2.7.1 was used for the source preflight.

The multivariate transform follows [Prichard and Theiler](https://doi.org/10.1103/PhysRevLett.73.951). Marginal adjustment follows the iterative surrogate tradition of [Schreiber and Schmitz](https://doi.org/10.1103/PhysRevLett.77.635). The ordering identity and squared-loss decomposition are elementary. The empirical question is how they affect a particular fixed EEG assay.
