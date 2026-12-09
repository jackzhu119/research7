# A two-cue timing check after global gain and delay are removed

Let \(x_f[n]\) be a finite digital cue and \(h[n]\) a published compensated pressure response. Use the full linear output \(y_f=h*x_f\). The energy centroid of a nonzero waveform is
\[
\mu(y)=\frac{\sum_n n|y[n]|^2}{\sum_n |y[n]|^2}.
\]
For any nonzero gain \(g\) and integer translation \(m\) with full support retained, \(\mu(g\,y[n-m])=\mu(y)+m\). Thus the tone contrast
\[
\Delta=\{\mu(y_{660})-\mu(x_{660})\}-\{\mu(y_{440})-\mu(x_{440})\}
\]
is invariant to shared time translation and scalar gain. A model that shifts both full cue envelopes by a common translation and multiplies each by any constant gain predicts \(\Delta=0\). Observing a reliable nonzero contrast rejects that joint shape prediction for this response and these cues. Zero alone is compatible with other waveforms.

The check uses the full cue-response support. Truncation and frequency-dependent correction can change it. A common release-time origin per ear or per insertion is unnecessary for the within-path contrast. Separately removing an arbitrary shift for each insertion would leave the same released contrasts. This gives no bound on device-to-ear absolute latency or its variability across future insertions.

For a second arithmetic implementation let \(Y=\operatorname{DFT}(y)\), \(Z=\operatorname{DFT}(ny)\). Parseval yields \(\mu(y)=\operatorname{Re}\langle Y,Z\rangle/\langle Y,Y\rangle\). The verifier computes \(y\) by direct convolution instead of the primary FFT convolution, then uses this frequency-domain centroid. A pure 43-sample delay plus gain gives identical offsets for the two cues. A two-path impulse response separated by 48 samples gives a nonzero contrast of 41.2843 samples, unchanged after a further common 141-sample shift and negative gain. This is a software fixture independent of KEMAR values.
