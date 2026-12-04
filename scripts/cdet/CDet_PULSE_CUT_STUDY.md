# CDet individual pulse-cut studies

## Purpose and scope

`scanPulseStudyToT()`, `scanPulseStudyRx()`, and `scanPulseStudyRawLE()` in
`Plot_CDet_PulseStudy.C` measure relative retention of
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
scanPulseStudyToT("CDet_run6077_pulse_pixel_timing.conf", "individual_cuts");
scanPulseStudyRx("CDet_run6077_pulse_pixel_timing.conf", "individual_cuts");
scanPulseStudyRawLE("CDet_run6077_pulse_pixel_timing.conf", "individual_cuts");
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
`run<run>_cut_scan` if that is empty. Reusing a tag replaces the same filenames.

## Individual x-residual and raw-LE scans

The three routines have the same arguments: config, output tag, optional threshold
vector, optional dt bin width/display bounds, and optional bootstrap count.

| Scan | Config list | Default thresholds | Passing condition |
|---|---|---|---|
| ToT | `cut_study.tot_thresholds_ns` | 0, 2, ..., 20 ns | ToT > 0 and ToT >= threshold |
| x residual | `cut_study.rx_thresholds_m` | 1, 0.5, 0.25, 0.15, 0.10, 0.08, 0.06, 0.04 m | finite abs(stored rx) <= threshold |
| raw LE | `cut_study.le_upper_thresholds_ns` | 30, 29, ..., 15 ns | le_min_ns < raw LE < threshold |

Each scan tightens only its named cut. ToT thresholds increase; rx and LE upper
limits decrease. With the shipped configs the common loose baseline is ToT > 0,
abs(rx) <= 1 m, and 0 < raw LE < 30 ns, with identical ECal/replay/loading cuts.
The raw-LE scan starts at `cut_study.le_max_ns`; the rx scan starts at the
recorded loading rx bound, or `cut_study.rx_max_m` when `apply_rx_cut` is enabled.
Both hold ToT at the first configured ToT threshold. Explicit ToT argument lists
use their own first threshold as baseline; match the config if comparing scans.
The routines reject incompatible ordering, mismatched starting rx/LE limits, or
loading cuts that already removed the requested sample. Reload before widening
loading cuts. Raw LE is `vPulseLe` in ns; rx is the stored `vPulseXResiduals`.

Every selected pulse fills both its dt histogram and its raw-LE histogram.
Raw-LE plots include all finite dt values, including dt underflow/overflow;
they are observed distributions, without a signal-window requirement or
background subtraction. Each non-baseline raw-LE plot overlays the loose
baseline in gray and the selected pulses in blue. Dashed vertical lines show
raw-LE bounds. Binning comes from `pulse_study.le_bin_width_ns` and
`display.le_min/max`; the final display edge extends to a whole bin when needed.
Raw-LE flow counts are retained and exported.

Each family reports background-subtracted **relative pulse-signal retention**
S/S0, background rejection 1-B/B0, purity, yields, fit status, and statistical
errors. These are not absolute detector efficiencies. The event bootstrap uses
shared weights across nested thresholds. The same baseline, seed, and event
order give correlated resampling across these scans as well.

Keep the dt signal and sideband bounds fixed while comparing cuts. Raw LE and
corrected dt share timing information, and spatial cuts may select a different
background population. A restrictive cut can therefore reshape dt and invalidate
the sigmoid model even if minimization converges. Inspect chi-square, the spectra,
and fit statuses; failed fits are unavailable rather than zero efficiency.

Combined cuts are deliberately deferred until the individual scans have been
reviewed and working points chosen. Their joint efficiency must later be measured
by applying those cuts together; do not multiply these individual efficiencies.

## Fixed sample and the two different timing windows

The **baseline raw-LE selection** is `cut_study.le_min_ns/max_ns`, initially
0–30 ns. It stays fixed throughout the ToT and rx scans; the raw-LE scan tightens
only its upper limit. Raw LE means `vPulseLe`, with the 0.01 conversion
to ns and without the replay timing corrections.

The **dt counting window** is separate: `cut_study.count_dt_min_ns/max_ns`.
It counts the coincidence peak in stored `pulse.ecal_residual` (ECal time minus
replay-corrected CDet LE). The agreed first procedure uses both the fixed raw-LE
selection and a fixed dt peak window. The latter is never recomputed from each
threshold's fitted mean or sigma.

| Quantity | Run 6077 starting setting | Run 5710 starting setting |
|---|---:|---:|
| Raw LE selection | 0 < LE < 30 ns | 0 < LE < 30 ns |
| Fixed dt count window | [-32, -22) ns | [-20, 10) ns |
| Gaussian + line fit (signal window only) | [-32, -22) ns | [-20, 10) ns |
| Outer sigmoid background range | [-43, -10) ns | [-45, 40) ns |
| Fitted sigma bounds | 0.5–8 ns | 0.5–12 ns |

These are **starting ranges, not validated physics results**. Inspect the peak,
tails, and residuals before choosing final ranges. The sigmoid background fit and its chi-square
exclude the fixed dt counting window, which is also the Gaussian-plus-line fit region. Check for signal leakage into their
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
  selections are identical at every threshold and also define the reported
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

Freeze calibration, corrections, input events, and all cuts other than the
named scan axis throughout each scan. Efficiencies for correlated cuts must not be multiplied as if independent.

## Separate background and signal-region fits

At every threshold of each scan, perform two independent fits to disjoint dt bins:

- **Falling sigmoid background:** use `cut_study.background_min_ns/max_ns` as
  the outer range, excluding the entire `cut_study.count_dt_min_ns/max_ns`
  signal window. These sidebands alone determine the background estimate.
- **Gaussian plus nonnegative linear term:** fit only inside that signal
  window. This provides peak mean, width, and a local fit-quality diagnostic.
  Its linear term is not used in the background subtraction.

For example, set:

```text
cut_study.background_min_ns: -43.0
cut_study.background_max_ns: -15.0
cut_study.count_dt_min_ns: -32.0
cut_study.count_dt_max_ns: -22.0
```

The sigmoid fits `[-43,-32)` and `[-22,-15)` ns; Gaussian+line fits
`[-32,-22)` ns. Both reduced chi-square labels appear on each
`pulse.ecal_residual` spectrum. The sigmoid is drawn **solid across the whole
outer range**, including its interpolation through the excluded signal window.
Drawing that interpolation does not include those data in the background fit.

The old `cut_study.fit_min_ns/max_ns` keys are ignored with a console notice
if present in an older config. Set the outer bounds with `background_*` and
set the signal/count/exclusion window with `count_dt_*`. The shipped configs
retain their prior background and counting bounds; the example above is not
imposed on either run. All edges must align with histogram bin edges. Require
both sidebands, more than three sideband bins total, and more than five signal
bins, so both reduced chi-square calculations have positive degrees of freedom.

### Falling sigmoid and the reported yields

The only background model used by the scan is

\[
 b(t)=\frac{A}{1+\exp[(t-t_0)/w]},\qquad A>0,\quad w>0.
\]

Its three parameters are plateau height A, turnover midpoint t0, and positive
width w. Fit the two sidebands together with a binned Poisson likelihood and
bin-integrated predictions (`L` and `I` options). Retain empty sideband bins;
reject signal bins rather than setting their contents to zero. Neither seeds,
parameter bounds, likelihood, nor background chi-square use signal-window data.

Try three midpoint seeds and two width seeds, retaining the usable solution
with the lowest likelihood objective. The midpoint is bounded by the outer
background range; width lies between 0.05 histogram bin widths and ten outer
range spans. The plateau's upper bound is 100 times the highest sideband bin
(at least 10). Flag solutions at bounds, failed minimization, unusable covariance,
nonfinite predictions, or insufficient sideband statistics. Numerical success
alone does not establish a defensible background under the peak.

For the fixed signal window W=[a,b) and histogram bin width h:

\[
 N=\sum_{j\in W}n_j,\qquad
 B=\frac{1}{h}\int_a^b b(t)\,dt,\qquad S=N-B.
\]

The first ToT threshold supplies S0 and B0. Report

\[
 \epsilon_S(c)=S(c)/S_0,\qquad R_B(c)=1-B(c)/B_0,
 \qquad P(c)=S(c)/N(c).
\]

`signal_per_ecal_event = S / N_ECal` is a conditional pulse yield, not detector
efficiency. The ECal denominator remains fixed for each individual scan. Never
subtract the Gaussian-plus-line fit's local line in addition to the sigmoid.
Negative signals and unusual ratios remain unclipped; invalid fits/denominators
produce unavailable estimates (`nan`). A failed peak-shape fit does not invalidate
an otherwise usable sigmoid estimate, and vice versa.

The line, quadratic, and exponential sideband comparison fits have been removed
from this routine. Choose the lower background edge on the plateau after any
far-left rolloff; retain right-side data to constrain the falling edge. A plateau
alone cannot locate a turnover hidden under the excluded peak. Check signal-tail
leakage and range sensitivity before interpreting retention or rejection.

### Gaussian plus line in the signal window

Fit only the signal-window bins with

\[
 f(t)=H\exp[-(t-\mu)^2/(2\sigma^2)]
       +\ell_L+(\ell_R-\ell_L)\frac{t-a}{b-a}.
\]

Both local-line endpoint heights are constrained nonnegative. Mean stays within
[a,b); sigma stays within the configured bounds. All five parameters are free
within their limits and refitted independently at each threshold. Seeds use only
signal-window data; several width and baseline starts reduce sensitivity to
initialization. Fits use the same bin-integrated Poisson likelihood. Failed fits,
unusable covariance, or mean/width at bounds are flagged unavailable. A narrow
window can leave width and baseline weakly constrained; shrinking it does not
guarantee an improved or reliable fit.

### Fit-quality labels and CSV meanings

Each plot labels two separate reduced Pearson chi-square values:

- Sigmoid: sum over the fitted sideband bins only, ndf = sideband bins minus 3.
- Gaussian+line: sum over signal-window bins only, ndf = signal bins minus 5.

They use different data and are not a like-for-like model ranking. There is no
single combined reduced chi-square. Failed fits display their status instead of
a fabricated chi-square value. A smaller background reduced chi-square does not
validate interpolation through the excluded window.

The CSV's `background`, `signal`, retention/rejection, errors, `fit_status`,
`pearson_chi2`, `ndf`, and `reduced_chi2` now describe the sigmoid-based extraction.
`background_model=falling_sigmoid` identifies this change in estimator. Outer
bounds and sigmoid parameters are also recorded. `mean_ns`, `sigma_ns`, and
`signal_fit_*` describe the independent Gaussian-plus-line fit. The former
alternative-model columns are removed; consumers of those columns must be updated.

## Statistical uncertainty and fit quality

N and the fitted B now use disjoint histogram bins, but pulses from one event
can populate both regions, and each threshold's sample is nested inside the
baseline. Consequently, treating all yields as independent or applying a simple
binomial interval to S/S0 is inappropriate.

The implemented **event-level Poisson bootstrap** assigns every contributing
event an independent integer weight drawn from Poisson(1). All pulses in that
event receive the same weight, and that weight is reused at every threshold.
Each resampled spectrum receives a new sideband-only sigmoid fit, and S, B,
S/S0 and 1-B/B0 are recomputed using its interpolated background. The signal-only
Gaussian-plus-line diagnostic is not needed for these yield errors.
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
The sigmoid is refitted in every replica using the same exclusion, multiple
starts, bounds, and acceptance rules as the central fit. The reported errors
therefore correspond to the sigmoid-based extraction.

The displayed chi-square is Pearson's sum `(observed-expected)^2/expected` over
the bins actually fitted, with ndf = number of fitted bins minus parameters.
The model expectation is integrated over each bin. Reduced chi-square is a
diagnostic, particularly approximate at low counts; it is not the minimized
Poisson objective or an automatic model-validation criterion.

## Outputs and validation

The ToT scan saves under `PusleStudy/<tag>/`; rx and raw-LE scans use
`PusleStudy/<tag>/rx_scan/` and `PusleStudy/<tag>/raw_le_scan/`. Sharing a tag
therefore keeps all three studies together without replacing their outputs.
Each scan saves:

- One dt PDF per threshold, with the sigmoid and signal-window fits, plus a
  corresponding `*_raw_le.pdf` for exactly the same selected pulses.
- `signal_retention_vs_<axis>.pdf`.
- `background_rejection_vs_<axis>.pdf`.
- `background_rejection_vs_signal_retention.pdf`.
- `<axis>_scan.csv` (`tot`, `rx`, or `raw_le`): observed counts, fitted/subtracted yields, bootstrap errors,
  retention/rejection/purity, both fit-quality diagnostics and statuses,
  sigmoid parameters, peak mean/width, and flow counts. Each row records
  `scan_axis`, `scan_threshold`, and actual `tot_min_ns`, `rx_max_m`,
  `le_min_ns`, `le_max_ns`. `raw_pulse_retention` is the all-dt observed pulse
  count divided by the baseline count, without background subtraction. It is
  distinct from the signal `retention` column. Unavailable values are `nan`.
- `scanPulseStudyToT_cuts.txt`, `scanPulseStudyRx_cuts.txt`, or
  `scanPulseStudyRawLE_cuts.txt`: resolved selections, actual loading cuts,
  model/range/bootstrap definitions, processed count and input ROOT-file list.
- `scan_config_snapshot.conf`: the configuration read for that scan; explicit
  display/threshold/bootstrap argument overrides are recorded in the cut report.

Every threshold has separate dt and raw-LE canvases and saved PDFs. The dt
canvas shows both fit-quality labels. All spectra and three summary canvases per
scan remain open in interactive ROOT: 25 for ToT, 19 for rx, and 35 for raw LE
with the default grids. The families have separate names and storage, so running
one does not close another. Repeating a family replaces only its own canvases,
including stale thresholds if its list changes. Batch ROOT remains batch.

Before adopting cuts, inspect the fits, vary background/counting ranges,
check the rejected-pulse population and additional control bars, then validate
chosen cuts on held-out segments or an independent comparable run. This initial
routine does not automatically optimize cuts or construct a development/validation
split. Keep 6077 and 5710 normalized to their own baselines.

## Historical checks before the split-fit update (December 3, 2026)

The results below describe the previous implementation and estimator, not the
current sigmoid-based extraction. They are retained as analysis history.

### Initial implementation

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

### Exponential and falling-sigmoid comparison checks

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

## Split-fit implementation checks (December 4, 2026)

ROOT ACLiC compilation and generated-spectrum checks used outer bounds
[-43,-15) ns, signal bounds [-32,-22) ns, and 1 ns bins. Multiplying only the
signal-window counts by ten, or removing those counts, left the sigmoid
parameters, background integral, and sideband chi-square identical. Multiplying
only counts outside the signal window left the Gaussian-plus-line mean, width,
and chi-square identical. Ndf was 15 for the sigmoid and 5 for Gaussian+line.

A fluctuated known-sigmoid sample gave B=2839.7 with bootstrap standard deviation
206.0 against a true integral of 3000. Forty event-bootstrap replicas retained
paired pulses together; thresholds selecting identical pulses had identical
estimates and errors. Empty high-threshold samples were unavailable. An empty
signal window did not suppress a valid background estimate or clip negative S.
Repeated-call canvas cleanup, the loading-cut guard, signal-only curve bounds,
and a solid sigmoid over the full outer range were also checked.

On the first 100,000 local run-6077 events, using the shipped background
[-43,-10) and signal [-36,-20) ns bounds, all eleven ToT thresholds had usable
sigmoid and signal-window fits, and all 20 check-bootstrap replicas succeeded
at each threshold. Baseline reduced Pearson chi-square was approximately 0.653
for the sigmoid (14 ndf) and 1.011 for Gaussian+line (11 ndf). These are software
and subset checks, not validation of the background beneath the peak or final
cut choices. The default production bootstrap remains 200 replicas.

## Individual-scan checks (December 4, 2026)

Generated samples exercised all three axes with paired pulses per event. The
loose-baseline yields, fits, and bootstrap errors agreed across the three scans;
thresholds selecting identical pulses also agreed, including their errors.
Independent direct counts checked inclusive ToT/rx boundaries, strict raw-LE
upper bounds, and retained dt flow bins. Every dt spectrum had the same pulse
population as its raw-LE spectrum. Invalid threshold ordering and incompatible
loading cuts were rejected. Each scan retained its own canvases, and rerunning
one family cleaned up only that family, including manually closed windows.

A check on the first 100,000 local run-6077 events exercised all 35 default
selections (11 ToT, 8 rx, 16 raw LE), with 20 bootstrap replicas per scan and
79 scan canvases/PDFs. The existing ToT central estimates and bootstrap errors
were unchanged. Both numerical fits succeeded at every selection, and the three
loose baselines agreed. This does not establish physical fit adequacy.

In particular, tightening raw LE strongly reshaped the dt background in this
subset: the fitted retention exceeded one and the sigmoid reduced chi-square
rose from about 0.65 at LE < 30 ns to about 37 at LE < 15 ns. This is a concrete
model-dependence problem, not evidence for increased physical efficiency. Those
values remain unclipped in the CSV for diagnosis. Four tight LE thresholds had
19/20 successful bootstrap replicas, below the minimum of 20 required for an
error estimate in this small check; their central values remain recorded, while
error-bar graphs omit them. The default requested bootstrap is still 200.
Review the individual spectra/model adequacy before selecting working points
or attempting a combined-cut study.

The subsequently integrated farm config update sets the run-6077 signal/count
window to [-32,-22) ns. Its background range remains [-43,-10) ns. The earlier
subset validation numbers above used the explicitly stated pre-update windows;
they should not be substituted for results with the updated config.
