# CDet pulse ToT cut study

## Purpose and scope

`scanPulseStudyToT()` in `Plot_CDet_PulseStudy.C` measures relative retention of
the CDet–ECal timing-peak excess and rejection of the background underneath that
peak. Start with LH2 run 6077 and control bar 30. Run 5710 has separate starting
timing ranges and must be inspected independently.

This is a pulse-level measurement conditional on the documented loading and
secondary selections. It is not an absolute detector efficiency, an electron-ID
efficiency, an event probability, or a rate in Hz. Multiple pulses in an event
are counted separately. The bootstrap keeps those pulses together.

The existing `getBarSigma()` behavior is unchanged. Its raw peak-window yield
is a different observable and is not the efficiency reported here.

## Run it

From `scripts/cdet`, with the usual ROOT/analyzer setup and `OUT_DIR`:

```cpp
.L Plot_CDet_PulseStudy.C+
Plot_CDet_PulseStudy("CDet_run6077_pulse_pixel_timing.conf");
scanPulseStudyToT("CDet_run6077_pulse_pixel_timing.conf", "tot_scan_first");
```

The updated run-6077 and run-5710 configs start loading at **ToT > 0 ns** and
**0 < raw LE < 30 ns**, with the ToT upper bound disabled. Positive ToT is still
required to form/calibrate a pulse. Exactly zero and negative ToT do not become
physical pulse candidates. Main-loading LE bounds are strict.

**Rerun the main macro after changing loading cuts.** Editing the config after
loading cannot recover pulses previously removed by the 8 ns (6077) or 4 ns
(5710) threshold. The scan checks recorded loading metadata and refuses a
sample whose loading ToT/LE bounds cannot support the requested scan. It also
refuses a sample loaded with an upper ToT bound.

Default thresholds are 0, 2, 4, ..., 20 ns. Each selection requires positive
ToT and `ToT >= threshold`; the first threshold supplies the common baseline.
The threshold list can be changed in the config or supplied as an argument:

```cpp
scanPulseStudyToT("CDet_run6077_pulse_pixel_timing.conf", "custom",
                 {0, 4, 8, 12, 16, 20});
// Optional arguments after the list: bin width, dt display min/max, bootstrap count.
scanPulseStudyToT("CDet_run6077_pulse_pixel_timing.conf", "preview",
                 {}, 1.0, -60.0, 0.0, 0);
```

Bootstrap count 0 is a preview with unavailable statistical uncertainties.
Otherwise use at least 20 replicas; the default is 200. Do not use preview
plots as a final uncertainty-bearing result.

Empty/omitted output tags use `pulse_study.output_tag`, then
`run<run>_tot_scan` if that is empty. Reusing a tag replaces the same filenames.

## Fixed sample and the two different timing windows

The **raw-LE selection** stays fixed at `cut_study.le_min_ns/max_ns`, initially
0–30 ns, for every threshold. Raw LE means `vPulseLe`, with the 0.01 conversion
to ns and without the replay timing corrections.

The **dt counting window** is separate: `cut_study.count_dt_min_ns/max_ns`.
It counts the coincidence peak in stored `pulse.ecal_residual` (ECal time minus
replay-corrected CDet LE). The agreed first procedure uses both the fixed raw-LE
selection and a fixed dt peak window. The latter is never recomputed from each
threshold's fitted mean or sigma.

| Quantity | Run 6077 starting setting | Run 5710 starting setting |
|---|---:|---:|
| Raw LE selection | 0 < LE < 30 ns | 0 < LE < 30 ns |
| Fixed dt count window | [-36, -20) ns | [-20, 10) ns |
| Primary signal + background fit range | [-45, -12] ns | [-30, 20] ns |
| Sideband diagnostic range | [-43, -10] ns | [-45, 40] ns |
| Fitted sigma bounds | 0.5–8 ns | 0.5–12 ns |

These are **starting ranges, not validated physics results**. Inspect the peak,
tails, and residuals before choosing final ranges. The background diagnostics
exclude the fixed dt counting window. Check for signal leakage into their
sidebands; changing the counting/exclusion window is a separate robustness study.

All fit/count edges must lie on histogram edges. The routine rejects incompatible
binning rather than silently moving a window. Counts use a half-open dt window
`[low, high)` to match histogram bins. The bin width comes from
`pulse_study.dt_bin_width_ns`; display limits come from
`display.ecal_cdet_dt_min/max`, unless explicitly overridden.

The histogram itself includes all finite stored dt values from the selected
pulses. Out-of-range values remain in underflow/overflow and are recorded in the
CSV. Signal retention refers to the fixed dt window; it does not recover signal
outside that window, including possible low-ToT timing tails.

Other selections:

- Uses `pulse_pixel_timing.control_bar` (initially 30).
- Reuses the usual secondary ECal energy/time switches and bounds. Those
  selections are identical at every ToT threshold and also define the reported
  ECal-event denominator, which includes zero-CDet events.
- Does not apply the other secondary pulse ToT, LE, dt, or ellipse switches.
  This prevents the cut being scanned from being imposed twice.
- Optional `cut_study.apply_rx_cut` adds `abs(rx) <= cut_study.rx_max_m`.
  It defaults off. Loading rx/ry cuts always remain.
- Keeps the existing replay eligibility/calibration requirements inherited from
  loading. For 6077, replay ECal eligibility still limits its time range to
  (-10,10) ns even if the analysis config is wider.
- Uses stored dt throughout, without the optional extra y correction.
- Does not apply an ECal–HCal coincidence cut. The new ECal–HCal timing plot is
  an independent diagnostic for a later event-selection study.

Freeze calibration, corrections, input events, and all non-ToT cuts throughout
one scan. Efficiencies for correlated cuts must not be multiplied as if independent.

## Primary extraction: Gaussian plus linear background

For every threshold independently, fit the dt histogram with

\[
 f(t)=A\exp[-(t-\mu)^2/(2\sigma^2)]+b(t),
 \qquad
 b(t)=b_L+(b_R-b_L)\frac{t-t_L}{t_R-t_L}.
\]

The endpoint heights `bL` and `bR` are constrained nonnegative, ensuring the
linear background is nonnegative across the fit range. The peak mean stays
inside the fixed count window, and sigma stays inside its configured bounds.
A mean or width at its constraint is flagged as an unusable fit. Amplitude,
mean, width, and both background heights are refitted at every threshold.

ROOT fits use a binned Poisson likelihood, include empty bins, and integrate the
model over each bin (`L` and `I` options). The function is expressed in expected
counts per bin, so an integrated function must be divided by bin width to obtain
an event/pulse count. See the [ROOT histogram fitting reference](https://root.cern.ch/doc/master/classTH1.html).

For the fixed dt window W=[a,b) and bin width h:

\[
 N=\sum_{\text{bins in }W} n_j,
 \qquad B=\frac{1}{h}\int_a^b b(t)\,dt,
 \qquad S=N-B.
\]

For this straight background line,

\[
 B=\frac{b-a}{h}\left[b_L+
 \frac{b_R-b_L}{t_R-t_L}\left(\frac{a+b}{2}-t_L\right)\right].
\]

The reference values S0 and B0 come from the first ToT threshold. Each row reports:

\[
 \epsilon_S(c)=S(c)/S_0,\qquad
 R_B(c)=1-B(c)/B_0,\qquad
 P(c)=S(c)/N(c).
\]

`signal_per_ecal_event = S / N_ECal` is also recorded as a conditional pulse yield.
It is not a detector efficiency. Its denominator is fixed throughout this ToT-only scan.

No negative signals or out-of-range ratios are clipped to look physical. Failed
fits and invalid denominators produce unavailable estimates (`nan`), not zeros.
Numerical fit acceptance requires successful minimization, a usable covariance
matrix, sufficient entries, and finite physical background predictions. Numerical
success does **not** demonstrate that the model describes the data adequately.

## Sideband background-model comparisons

Each spectrum also receives **four diagnostic fits to the dt sidebands only**:
a straight line, a quadratic, a standard exponential, and a falling sigmoid
over the same `cut_study.background_min_ns/max_ns` range.
The peak window is excluded from the fit; its bins are not set to zero.
Empty bins outside the exclusion remain part of the likelihood.

Both sidebands constrain one common background function, whose interpolation
under the peak gives alternative estimates of B and S. These functions are
drawn across the excluded window for comparison. They are **not additional
background terms to subtract** on top of the primary background.

The new models are

\[
 B_{\rm exp}(t)=\exp[p_0+k(t-t_c)],\qquad
 B_{\rm sigmoid}(t)=\frac{A}{1+\exp[(t-t_0)/w]},\quad A>0,\ w>0,
\]

where `tc` is the fixed counting-window midpoint. Centering the exponential
improves numerical conditioning and does not change the ordinary exponential
family. Its two fitted parameters are log height at `tc` and slope `k`; the
slope can have either sign, allowing the data to reveal a rising or falling
trend. The CSV reports height `exp(p0)` and slope in inverse ns.

The sigmoid has three fitted parameters: plateau height `A`, falloff midpoint
`t0`, and positive width `w`. It approaches a constant at more-negative dt and
an exponential tail at larger dt. This is an empirical candidate for the observed
plateau and falling edge, not an established physical background mechanism.
The CSV records all three parameters.

Choose the common lower fit edge on the flat portion, **after the distant
left-hand rolloff**, and include the visible right-side background. The run-6077
lower bound starts at -43 ns, on the plateau visible in the local 100,000-event
check, excluding the far-left rolloff. This starting choice needs validation
with the analysis sample; 5710 retains its own starting bounds and needs
separate inspection.
The left plateau alone does not determine `t0` and `w`; check that the right-side
data constrain the turnover, especially when it lies inside the excluded peak.

Both new models use the same Poisson likelihood/bin integration as the other
fits. The exponential tries a flat and a sideband-slope seed. The sigmoid tries
three midpoint seeds and two width seeds, retaining the usable solution with
the lowest likelihood objective. Numerical bounds are reported in the cuts TXT:
the sigmoid midpoint lies within the background range, its width is between
0.05 histogram bin widths and 10 background-range spans, and its plateau is
between zero and 100 times the highest sideband bin (upper limit at least 10).
The exponential log height is bounded between -30 and the log of that same
height limit; its slope magnitude is bounded by 50/background-range span.
Fits at those bounds, with failed minimization/covariance, or with insufficient
sideband statistics are flagged unavailable rather than reported as zero yield.

Each spectrum overlays the usable models and labels their **reduced Pearson
chi-square**. For the exponential, ndf is the common fitted-sideband bin count
minus 2; for the sigmoid, it is that count minus 3. Excluded signal bins do not
enter either chi-square. The CSV includes chi-square, ndf, reduced chi-square,
fit status, fitted parameters, and alternative window B/S for both new models.

A line across a wide range may fail on rounded edges. Compare the curves,
Pearson chi-square diagnostics, and alternate yields before deciding which
range/model is defensible. Negative background predictions across the diagnostic
range are flagged. The wider-fit estimates are recorded in the CSV but do not
silently replace the primary efficiency calculation. Their spread is a model
comparison, not automatically a statistical or systematic confidence interval.
Compare the four sideband diagnostics on their shared bins; the primary
Gaussian-plus-line chi-square covers a different range including the signal,
so its numerical value is not a like-for-like model ranking. A smaller reduced
chi-square alone does not validate extrapolation through the excluded window.

A second Gaussian is not assumed. It can be investigated later if justified by
the background shape. No routine automatically selects whichever model gives
the most favorable efficiency.

## Statistical uncertainty and fit quality

N and the fitted B use overlapping data, and each threshold's sample is nested
inside the baseline. Consequently, adding their variances as if independent or
applying a simple binomial interval to S/S0 is inappropriate.

The implemented **event-level Poisson bootstrap** assigns every contributing
event an independent integer weight drawn from Poisson(1). All pulses in that
event receive the same weight, and that weight is reused at every threshold.
Each resampled spectrum is refitted, and S, B, S/S0 and 1-B/B0 are recomputed.
Events with no qualifying control-bar pulse contribute zero to these quantities
and need not be stored in the bootstrap list.

The reported statistical error for quantity q is the sample standard deviation
of successful replica values:

\[
 \delta q=\sqrt{\frac{1}{M-1}\sum_{r=1}^M(q_r-\bar q)^2}.
\]

Require at least max(20, ceil(0.8 * requested replicas)) successful replicas for
an error estimate. The CSV records success counts. Central estimates remain in
the CSV if errors are unavailable; error-bar graphs omit those points. Relative
baseline values are exactly retention=1 and rejection=0 with zero ratio error
when their denominators are valid. The baseline S and B themselves have errors.

The same-seed bootstrap is reproducible. It includes event clustering, the
statistical fit uncertainty, and overlap between cut samples. It does **not**
include background-model, fit-range, calibration, drift, or detector systematics.
Sideband alternatives, including the exponential and sigmoid, are not bootstrapped
in this initial implementation. Their yields/parameters are diagnostic central
estimates; the reported retention/rejection errors still refer to the primary fit.

The displayed chi-square is Pearson's sum `(observed-expected)^2/expected` over
the bins actually fitted, with ndf = number of fitted bins minus parameters.
The model expectation is integrated over each bin. Reduced chi-square is a
diagnostic, particularly approximate at low counts; it is not the minimized
Poisson objective or an automatic model-validation criterion.

## Outputs and validation

Files are saved under `PusleStudy/<tag>/`:

- One dt PDF for each ToT threshold, with the primary and usable diagnostic fits.
- `signal_retention_vs_tot.pdf`.
- `background_rejection_vs_tot.pdf`.
- `background_rejection_vs_signal_retention.pdf`.
- `tot_scan.csv`: observed counts, fitted/subtracted yields, bootstrap errors,
  efficiency/rejection/purity, fit parameters/status, flow counts, and alternative
  sideband results. Unavailable values are `nan`.
- `scanPulseStudyToT_cuts.txt`: resolved selections, actual loading cuts,
  model/range/bootstrap definitions, processed count and input ROOT-file list.
- `scan_config_snapshot.conf`: the configuration read for that scan; explicit
  display/threshold/bootstrap argument overrides are recorded in the cut report.

The baseline spectrum and three summary canvases remain interactive. The other
per-threshold spectra are saved without opening a window for each point.
Calling the routine again replaces its histograms/canvases, avoiding accumulation.

Before adopting cuts, inspect the fits, vary fit/background/counting ranges,
check the rejected-pulse population and additional control bars, then validate
chosen cuts on held-out segments or an independent comparable run. This initial
routine does not automatically optimize cuts or construct a development/validation
split. Keep 6077 and 5710 normalized to their own baselines.

## Initial implementation checks (December 3, 2026)

A generated mixture with known signal/background populations recovered the
window signal and retention within statistical uncertainty. Two deliberately
correlated signal pulses per event produced larger errors than an independent-
pulse assumption. Thresholds selecting identical pulses gave matching estimates
and bootstrap errors; empty high-threshold samples were reported unavailable.
Repeated calls and refusal of an already-truncated 8 ns loading sample were checked.
The 5710 configuration was also exercised using generated data with its own peak.

A smoke test on the first 100,000 local run-6077 events completed all eleven
thresholds, using 20 bootstrap replicas for the check. With the original
[-55,-10] ns diagnostic range,
the baseline primary fit had Pearson chi2/ndf approximately **2.57**, and the
wider sideband-only line had approximately **58.0**. The wide quadratic was
flagged for a negative background prediction. These are evidence that the broad
straight-line description is inadequate on this sample and that the primary
model also needs further scrutiny. They are not a validated efficiency result.

Next physics step: inspect the baseline spectrum and local sidebands, establish
a defensible background range/shape, and quantify extraction sensitivity before
adopting cut thresholds. The scan's statistical errors do not cover this model
dependence.

## Exponential and falling-sigmoid checks (December 3, 2026)

Generated spectra with a known falling sigmoid and a known exponential exercised
both fits. The matching models recovered the background integral within 5% in
these samples, with reduced Pearson chi-square near one. Increasing only the
excluded peak population by a factor of ten left both sideband fits and their
chi-square values unchanged. Empty high-threshold samples were flagged
`insufficient_sidebands`, and repeated calls replaced the previous canvases.

The original 6077 diagnostic range included the far-left rolloff, which neither
of the proposed single falling-edge models describes. The updated starting range
is [-43,-10] ns, with the same excluded [-36,-20) ns peak window. At the baseline
ToT threshold, the first 100,000 local 6077 events gave:

| Diagnostic model | Sideband bins | Parameters | ndf | Reduced Pearson chi-square |
|---|---:|---:|---:|---:|
| Standard exponential | 17 | 2 | 15 | 15.92 |
| Falling sigmoid | 17 | 3 | 14 | 0.65 |

Both new models completed numerically at all eleven thresholds. These results
favor the sigmoid's description of the **selected sidebands in this sample**.
They do not validate its interpolation beneath the excluded peak or establish
a final signal efficiency. The primary Gaussian-plus-line extraction and its
bootstrap errors remain unchanged. Vary the sideband/exclusion boundaries and
check signal-tail contamination before promoting a diagnostic model to the
primary extraction.
