# CDet individual pulse-cut studies

## Purpose and scope

`scanPulseStudyToT()`, `scanPulseStudyRx()`, and `scanPulseStudyRawLE()` in
`Plot_CDet_PulseStudy.C` compare the pulses and bar events retained or rejected
by each cut. They also estimate relative retention of the CDet–ECal timing-peak
excess and rejection of its fitted background. Start with LH2 run 6077 and
control bar 30. Run 5710 has separate starting
timing ranges and must be inspected independently.

All results are conditional on the documented loading and secondary selections.
Fitted yields count pulses, including multiple pulses in one event; the bootstrap
keeps those pulses together. Direct event counts count each event once. Neither
measurement is an absolute detector efficiency, an electron-ID efficiency, or
a rate in Hz. Signal-window candidates include background.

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

Run 6077 loads **−5 < ECal ADC time < 5 ns** and **0 < raw LE < 60 ns**.
Run 5710 keeps its separate timing settings and 0 < raw LE < 30 ns. Both
configs start at **ToT > 0 ns**, with the ToT upper bound disabled. Positive ToT is still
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

Set `cut_study.batch_mode: 1` to run any of the three scans without opening
plot windows (enabled in the run-6077 config). Each canvas is saved and deleted
immediately; scan histograms, fits and graphs are released after the outputs
are complete. PDFs, CSV results and bootstrap calculations are unchanged.
ROOT's previous batch/interactive mode is restored on return, and the loaded
event vectors remain available. Set the switch to `0` to retain canvases again;
no event reload is needed. This reduces graphics-resource pressure but does not
diagnose other possible causes of a ROOT crash.

To compare scans with and without calorimeter coincidence, keep the bounds at
−10 and +10 ns and change only `pulse_study.apply_hcal_ecal_time_cut` (`1` on,
`0` off). This is a secondary selection, so toggling it needs no reload. After
loading the wider ECal/LE settings once, use distinct output tags such as
`coincidence_on` and `coincidence_off` to preserve both sets. Each set uses its
own matching loose baseline; `S/S0` is conditional on that set's selection.

Empty/omitted output tags use `pulse_study.output_tag`, then
`run<run>_cut_scan` if that is empty. Reusing a tag replaces the same filenames.

## Individual x-residual and raw-LE scans

The three routines have the same arguments: config, output tag, optional threshold
vector, optional dt bin width/display bounds, and optional bootstrap count.

| Scan | Config list | Run-6077 thresholds | Passing condition |
|---|---|---|---|
| ToT | `cut_study.tot_thresholds_ns` | 0, 2, ..., 20 ns | ToT > 0 and ToT >= threshold |
| x residual | `cut_study.rx_thresholds_m` | 1, 0.5, 0.25, 0.15, 0.10, 0.08, 0.06, 0.04 m | finite abs(stored rx) <= threshold |
| raw LE | `cut_study.le_upper_thresholds_ns` | 60, 55, ..., 15 ns | le_min_ns < raw LE < threshold |

Each scan tightens only its named cut. ToT thresholds increase; rx and LE upper
limits decrease. For run 6077 the common loose baseline is ToT > 0,
abs(rx) <= 1 m, and 0 < raw LE < 60 ns, with identical ECal/replay/loading cuts.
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
0–60 ns for run 6077 (0–30 ns for run 5710). It stays fixed throughout the ToT and rx scans; the raw-LE scan tightens
only its upper limit. Raw LE means `vPulseLe`, with the 0.01 conversion
to ns and without the replay timing corrections.

The **dt counting window** is separate: `cut_study.count_dt_min_ns/max_ns`.
It counts the coincidence peak in stored `pulse.ecal_residual` (ECal time minus
replay-corrected CDet LE). The agreed first procedure uses both the fixed raw-LE
selection and a fixed dt peak window. The latter is never recomputed from each
threshold's fitted mean or sigma.

| Quantity | Run 6077 starting setting | Run 5710 starting setting |
|---|---:|---:|
| Raw LE selection | 0 < LE < 60 ns | 0 < LE < 30 ns |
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
- Applies the common secondary HCal-minus-ECal coincidence cut to pulse events
  and the ECal denominator. It is fixed throughout a scan; the overall timing
  diagnostic remains before this cut.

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

## Inspecting what a cut throws away

Start with `observed_cut_survival.pdf`. It overlays observed bar-event,
window-event, and window-pulse retention, observed sideband rejection, and
fitted pulse-signal retention `S/S0`. The former two-panel
`combined_cut_summary.pdf` is no longer produced; an old copy in an existing
output directory is a historical result.

Each observed ratio uses its **own loose-baseline count**, not the total number
of ECal events. A window event has at least one qualifying pulse inside the
fixed dt window; window-pulse counts count every such pulse, including multiple
pulses in an event. Both include background. For example, retaining 60 of 100
baseline window events gives 0.60 event retention, while retaining 80 of 150
window pulses gives 0.53 pulse retention. The fitted `S/S0` instead subtracts the
estimated window background from the pulse counts. These quantities are not
averaged into a score or interpreted as absolute efficiency.

Fitted error bars reuse the correlated event bootstrap. With bootstrap enabled,
points lacking a usable uncertainty are omitted from the overlaid fitted graph, just
as in the existing fitted graphs; their central values and statuses remain in
the CSV and per-cut annotations. With bootstrap disabled, fitted central values
are shown as a preview without uncertainties. Fitted ratios and their errors
are not clipped to [0,1]. Inspect the corresponding spectra and reduced
chi-square before interpreting them, and vary fit ranges to assess model bias.

Current layout preview: the first 100,000 local run-6077 events, ECal time
(−5,+5) ns, raw LE (0,60) ns, HCal−ECal coincidence enabled at ±10 ns.
These are central-value previews without bootstrap errors, not final cut rankings.

![Observed ratios with fitted signal retention, all labels below the data panel](PusleStudy/scan_layout_preview/run6077_rx_observed_and_fitted.png)

![ECal residual at the 10 cm rx cut, with fit statistics below the histogram](PusleStudy/scan_layout_preview/run6077_rx10cm_dt.png)

Use `*_retained_rejected_dt.pdf` to compare the loose baseline (gray), retained
pulses (blue), and rejected pulses (orange). Retained plus rejected equals the
baseline bin by bin, including underflow and overflow. The fixed signal window
is marked. Raw-LE plots also show all three populations for non-baseline cuts.

Calorimeter timing comparisons are produced separately by
`plotPulseStudyECalHCalTime`, as described below. Cut-study spectra and yields
use the ECal residual only.

The original background fit remains visible, solid across the excluded signal
window, with reduced chi-square. The rejected dt spectrum also receives its own
sideband-only falling-sigmoid fit with the same exclusion and its own reduced
chi-square. This is an independent fit to rejected data, not subtraction of two
fitted curves. A peak among the rejected pulses is a useful warning that a cut
may be discarding signal candidates.

Each comparison also prints `S/S0`, `1-B/B0` with available statistical errors,
and the rejected-window excess estimate next to the observed loss counts.

![Run 6077 bar 30 retained and rejected dt spectra at the 6 cm x-residual cut](cut_study_assets/run6077_bar030_rx_6cm_retained_rejected.png)

Original retained/rejected preview, before the combined fitted annotations were
added, from the first 100,000 local run-6077 events, using the configured
[-32,-22) ns signal window and [-43,-10) ns background range. The orange
histogram contains baseline-qualified pulses with 0.06 < |rx| <= 1 m. Its
background-like appearance and the low retained-event fraction answer different
questions: the latter includes removal of accidental background events. This
subset is an illustration, not a full-run efficiency measurement.

![Observed and fitted cut-study summary for the run 6077 x-residual scan](cut_study_assets/run6077_bar030_rx_combined_summary.png)

This historical combined preview (no longer generated) uses the same events and 20 bootstrap replicas for a smoke
test (production default: 200). At 6 cm, observed bar-event retention is 669/3922
(17.1%), while fitted pulse-signal retention is 0.858 ± 0.128, statistical only.
The difference illustrates the background contribution to observed counts;
it does not validate the model or measure absolute bar efficiency.

The CSV records exact sample counts and fractions:

| Quantity | Definition |
| --- | --- |
| `baseline_pulses_all_dt`, `rejected_pulses_all_dt` | All baseline/rejected pulses, including dt flow bins; retained count is `pulses_all_dt`. |
| `baseline_window_pulses`, `rejected_window_pulses`, `window_pulse_retention` | Counts in the fixed signal window and retained/baseline fraction; retained count is `observed`. |
| `baseline_bar_events`, `retained_bar_events`, `lost_bar_events`, `bar_event_retention` | Events with any qualifying bar pulse; an event is lost only when every baseline pulse is rejected. |
| `baseline_window_events`, `retained_window_events`, `lost_window_events`, `window_event_retention` | Events with any pulse in the fixed window; an event is lost from this sample when its last window pulse is rejected, even if another bar pulse survives. |
| `events_with_rejected_pulses` | Events losing at least one pulse, including partially retained events; distinct from lost bar events. |
| `baseline_sideband_pulses`, `retained_sideband_pulses`, `rejected_sideband_pulses`, `observed_sideband_rejection` | Observed counts inside the background-fit range but outside the signal window, and rejected/baseline fraction. |

`observed_cut_survival.pdf` compares the event and window-pulse retention
fractions with observed sideband rejection and fitted `S/S0`. The observed
fractions describe this sample without fitting or bootstrapping and have no
uncertainty bars; the fitted overlay carries the existing bootstrap errors. A zero denominator
produces an unavailable fraction, not zero efficiency. Sideband rejection is a
proxy for background removal; window retention includes background. Prefer cuts
that remove substantial sideband population while preserving window events and
avoiding a visible rejected peak, then validate on independent data. There is
no automatic best-cut score.

`rejected_background` is the rejected-spectrum sigmoid integral in the window;
`rejected_window_excess` is the rejected window count minus that integral. These
are model-dependent pulse diagnostics, not counts of genuine lost events.
Their central estimates have no bootstrap uncertainty. Inspect
`rejected_reduced_chi2`, `rejected_fit_status`, and the spectrum before using
them; numerical fit success does not establish a valid background shape. An
empty rejected sample has zero counts/excess and no fit; failed or insufficient
fits give unavailable estimates. The existing fitted retention and bootstrap
results remain available separately and in the observed-ratio overlay.

### Future detector and bar efficiency measurement

The current scans start with events already contributing a baseline bar pulse,
so they cannot measure failures to produce that pulse. A detector-wide fraction
of selected ECal events with at least one accepted CDet hit would be a conditional
coincidence fraction. Interpreting it as detection efficiency additionally needs
a denominator expected to traverse active CDet acceptance and an assessment of
accidental matches and upstream selection bias.

For a bar, a useful prospective denominator is independently selected events
whose reconstructed trajectory is predicted to cross that bar, including events
with zero CDet hits. The numerator requires an accepted, matched response in the
bar. The spatial matching tolerance should follow bar geometry, alignment, and
projection resolution, with edge/tolerance variations studied. An ECal-position
projection could be investigated as a proxy if no independent track is available;
its reliability would need validation. Also define whether one readout end or a
two-ended coincidence constitutes a detected bar hit. No absolute-efficiency
measurement or detector-wide cut combination is implemented by this update.

## Common secondary HCal-minus-ECal coincidence cut

The run-6077 and run-5710 configs enable the provisional window:

```ini
pulse_study.apply_hcal_ecal_time_cut: 1
pulse_study.hcal_ecal_time_min_ns: -10.0
pulse_study.hcal_ecal_time_max_ns: 10.0
```

The event must satisfy **-10 <= HCal ADC time - ECal ADC time <= 10 ns**.
Bounds are inclusive and use unshifted ADC times. The -26 ns overlay display
shift and CDet timing do not enter this selection. A missing HCal cluster or
nonfinite HCal/ECal time fails the enabled cut; a valid zero HCal time is allowed.
Turning the switch off restores the preceding sample without this selection.
Configs omitting the switch default to off. Enabled invalid bounds or misaligned
saved HCal/ECal vectors stop the routine with an error.

The shared cut applies to `plotPulseStudy`, all three cut scans, `getBarSigma`,
`plotPulseStudyBars`, `plotPulseStudyPositions`, `plotPulseStudyPositionCorrelations`,
`plotPulseStudyBackground`, `plotPulseStudyEventMaps` (including event navigation),
`extractBarOffsets`, and the three-way bar timing overlay. Their plot footers
and cut reports record the active window. ECal denominators and maps use the
same cut while continuing to include qualifying events with zero CDet pulses.
Thus reported yields are conditional on this coincidence selection.

The main loading routine does not impose the cut: it saves the times, allowing
secondary bounds to be adjusted without reloading. The **overall HCal-minus-ECal
plot in `plotPulseStudyECalHCalTime` is the explicit exception**: it uses all good
ECal events before coincidence selection, requires no CDet hit, and displays the
full available timing distribution and proposed cut bounds. Missing HCal times
are counted separately because they cannot populate a timing histogram.

The window is a starting selection, not a validated optimum. Historical results
and previews below predate this cut unless explicitly identified otherwise;
rerun the scans before comparing working points under the new selection.

![Run 6077 overall HCal-minus-ECal timing before the coincidence cut](PusleStudy/hcal_ecal_coincidence_preview/run6077_hcal_minus_ecal_all_good_ecal.png)

Using all 354,656 locally available run-6077 events gives 61,054 good ECal
events with HCal timing, of which 48,832 lie within [-10,10] ns. This is an
event-selection fraction, not detector efficiency; the plot has no CDet-hit
requirement and no display shift.

## Three-way calorimeter timing overlay

`plotPulseStudyECalHCalTime` now produces a separate bar timing comparison in
addition to the overall, pre-cut **HCal-minus-ECal** event plot:

```cpp
// Load the sample first; the last two arguments select bar and |rx| limit.
plotPulseStudyECalHCalTime("CDet_run6077_pulse_pixel_timing.conf",
                         "bar30_timing", NAN, NAN, NAN, 30, 0.10);
```

The three overlaid quantities are:

- ECal ADC time minus corrected CDet LE.
- HCal ADC time minus corrected CDet LE.
- HCal ADC time minus ECal ADC time **plus**
  `good_pulse.single_timing_center_ns` (currently -26 ns for run 6077).

The shift moves a zero-centered HCal-minus-ECal distribution to the expected
CDet residual peak for visual comparison; it does not recalibrate any time.
All three use identical bins from `pulse_study.dt_bin_width_ns` and
`display.ecal_cdet_dt_min/max`. The existing `BinWidth`, `DiffMin`, and `DiffMax`
arguments control only the overall HCal-minus-ECal event histogram (legacy
config names `pulse_study.ecal_hcal_dt_bin_width_ns` and
`display.ecal_hcal_dt_min/max` remain supported).

The overlay defaults to `pulse_pixel_timing.control_bar` and
`analysis.x_difference_max`; optional trailing `bar` and `RxMax` arguments
allow another selection. It uses secondary ECal cuts, the raw-LE range, and
standard secondary ToT switches/thresholds, and the common HCal-minus-ECal
coincidence cut. Loading cuts remain in force.
No dt window or ellipse cut is imposed. A valid HCal cluster, finite ADC times,
and finite corrected LE are required for a qualifying pulse. Times are in ns,
with no additional propagation correction.

ECal-minus-CDet and HCal-minus-CDet each count every selected pulse. The shifted
HCal-minus-ECal curve counts **each event once** if it contains at least one
qualifying pulse in the selected bar. Three qualifying bar-30 pulses therefore
give three entries in each CDet curve and one HCal-minus-ECal entry. Pulses
outside the displayed dt range still qualify; display bounds do not impose a
cut. Events without a qualifying selected-bar pulse are excluded. The legend
identifies pulse versus event counts and the shared y-axis says counts/bin.
Counts are not area-normalized, and no fit is applied. The separate overall HCal-minus-ECal
plot is once per ECal-selected event, including zero-CDet events, BEFORE the
coincidence cut. Its sign changed from ECal-minus-HCal on December 9; its output
is now `run<run>_hcal_minus_ecal_adc_time.pdf`. The unshifted distribution shows
the configured coincidence bounds as dashed lines without discarding its tails.

The routine also saves `run<run>_bar<bar>_timing_overlay_signal.pdf` on canvas
`cPulseTimingOverlaySignal`. This duplicate keeps **both CDet curves unchanged**
and gates only HCal-minus-ECal: an event contributes once if at least one
qualifying pulse in the selected bar has stored `pulse.ecal_residual` in
`[cut_study.count_dt_min_ns, cut_study.count_dt_max_ns)` (currently [-32,-22) ns
for run 6077). The gate uses the stored residual, not the HCal-minus-CDet
difference, fitted mean, or shifted HCal-minus-ECal value. A second qualifying
pulse outside the window does not veto the event; multiple in-window pulses
still give one HCal-minus-ECal entry. No background subtraction is applied.

Terminal output and both overlay cut reports list the selected timed-ECal event
population, events with any qualifying bar hit, events with a signal-window hit,
bar-hit events with none in the window, events with no qualifying bar hit, and
the total without a qualifying bar hit in the window. With coincidence enabled,
all categories require that HCal-minus-ECal cut. With it disabled, output
explicitly labels the population as all selected events with valid HCal timing.
The all-ECal denominator includes zero-CDet events. "Qualifying" means the
existing loading, LE, ToT, rx and finite-timing requirements; these are not
counts of all raw hardware hits or an absolute detector-efficiency measurement.
The gated report is `plotPulseStudyTimingOverlay_signal_cuts.txt`.

Earlier saved overlay previews and validation counts below used the old
pulse-multiplicity weighting for HCal-minus-ECal. Regenerate the overlay with
the current macro to obtain the once-per-event curve.

Outputs are `run<run>_bar<bar>_timing_overlay.pdf`, canvas
`cPulseTimingOverlay`, and `plotPulseStudyTimingOverlay_cuts.txt` with selections,
shift, matched events/pulses, excluded timing entries, and flow counts. Histograms
`hPulseTimingOverlay_0`, `_1`, and `_2` follow the order above. Reloading the main
macro or repeating this routine cleans up its previous overlay.

This supersedes the initial per-cut HCal overlay: HCal histograms and their CSV
columns have been removed from the cut scans. ECal fits, solid background
interpolation, reduced chi-square, and cut efficiencies remain in those scans.

## Outputs and validation

The ToT scan saves under `PusleStudy/<tag>/`; rx and raw-LE scans use
`PusleStudy/<tag>/rx_scan/` and `PusleStudy/<tag>/raw_le_scan/`. Sharing a tag
therefore keeps all three studies together without replacing their outputs.
Each scan saves:

- One dt PDF per threshold, with the sigmoid and signal-window fits, plus a
  corresponding `*_raw_le.pdf` and `*_retained_rejected_dt.pdf`.
- `observed_cut_survival.pdf` with direct sample fractions and fitted `S/S0`.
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

Every threshold has separate retained dt, retained/rejected dt, and raw-LE
canvases and saved PDFs. The retained dt canvas shows both fit-quality labels.
Titles, legends, fit-quality labels, counts, and cut information sit below the
data panel in every scan canvas. Pad 1 contains axes, data, fits and cut markers;
pad 2 contains annotations, with the common selection footer beneath it. This
allows cropping the data panel without annotations. The sigmoid remains solid
through the excluded signal window, and both reduced chi-square labels remain.

With `cut_study.batch_mode: 0`, all spectra and four summary canvases per scan remain open in interactive ROOT:
37 for ToT, 28 for rx, and 34 for raw LE with the run-6077 grids. The families have separate names and storage, so running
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

## Retained/rejected accounting checks (December 7, 2026)

Synthetic multi-pulse events checked partial rejection, complete bar-event loss,
and loss of the last signal-window pulse while a sideband pulse survived.
Independent event counting agreed for all three scan axes, including exact cut
and signal-window boundaries. Retained and rejected dt histograms summed to the
baseline in every bin, including flow bins; rejected counting errors used the
rejected count rather than independent-baseline subtraction errors. Repeated
calls and user-closed canvases were also exercised.

The first 100,000 local run-6077 events exercised all 35 default selections and
117 scan canvases with 20 bootstrap replicas. Existing retained fitted yields,
fit quality, and bootstrap errors agreed with the preceding implementation.
All defined observed fractions remained between zero and one. Representative
6 cm rx and 15 ns raw-LE plots were inspected. This is implementation validation,
not validation of a background model or a recommended physics cut.

## Combined-summary checks (December 7, 2026)

The subsequent combined-summary update was checked on all 35 default cuts
with 20 bootstrap replicas and 120 open scan canvases. Combined fitted points
and error bars exactly matched their existing standalone graphs; all CSV fields
matched the preceding retained/rejected implementation. Synthetic mixed-pulse,
boundary, empty-selection, and repeat-cleanup checks passed. Both rx and raw-LE
combined summaries and the revised per-cut annotation layout were inspected.
The raw-LE summary deliberately exposes fitted retention above one rather than
clipping model failures into a physical-looking range.

## Initial HCal overlay checks (December 8, 2026; before relocation)

ROOT ACLiC compilation and synthetic histogram checks passed for all three scan
axes, including valid zero HCal times, unavailable HCal/corrected LE values,
correct subtraction direction, identical bin edges, flow bins, and repeat-call
cleanup. All 35 default selections ran on the first 100,000 local run-6077
events with 20 bootstrap replicas. Every pre-existing CSV field was unchanged;
HCal filled plus unavailable pulse counts equalled the ECal selected count.
The baseline had 5,170 HCal entries, including 424 underflows and 57 overflows
in the shared [-50,0) ns display. The ToT 8 ns and rx 10 cm overlays were
visually inspected. These checks validate implementation, not HCal timing quality.

## Three-way timing checks (December 8, 2026)

Synthetic checks verified the three subtraction signs, -26 ns shift and a
changed configured shift, identical bins/populations, repeated event values for
multiple pulses, missing times, valid zero HCal time, the inclusive rx boundary,
flow bins, and repeat/reload cleanup. The original ECal-minus-HCal event plot
still included the zero-CDet event in the test.

The new routine processed all 354,656 locally available run-6077 events. With
bar 30, |rx| <= 0.10 m, ToT > 0 ns and 0 < raw LE < 30 ns, each overlay contained
4,684 pulses from 3,550 events. The explicit ECal ADC minus corrected LE equalled
the stored ECal residual exactly throughout the loaded sample. The three-way
plot was visually inspected, and a cut-scan call confirmed that its HCal overlay
was removed.

## Secondary coincidence checks (December 9, 2026)

ROOT ACLiC compilation and synthetic tests passed for inclusive endpoints,
out-of-window and missing times, valid zero HCal time, an asymmetric window
checking the HCal-minus-ECal sign, and enabled/disabled behavior. All three
scan denominators retained the eligible zero-CDet test event. Changing the
window changed the bar overlay but left the overall pre-cut histogram intact.

All secondary entry points were exercised on 354,656 local run-6077 events,
including offset extraction in view-only mode and event-map navigation. The
event-map denominator matched independent coincidence counting. All 35 scan
selections reported the common 48,832-event denominator. Disabling the cut
exactly reproduced the preceding real-data rx scan's ECal counts, central fits,
and retained/lost event accounting. The overall timing plot was inspected.

## User observations (December 4, 2026)

- With the x-residual cut `|rx| <= 0.06 m` (6 cm), the raw-LE peak appears
  near **10.5 ns**. This is the user's approximate visual estimate, not a
  fitted peak position.

### Scan layout and widened run-6077 baseline check (December 9, 2026)

Compiled with ROOT 6.40 and exercised the 11 ToT, 8 rx and 10 raw-LE
selections on 100,000 local events. Checked that every scan canvas has separate
data/annotation pads, four summary canvases per family, and no legend or text
inside the data pad. The fitted overlay preserved all source graph values and
errors; a three-point rx scan with 20 bootstrap replicas also passed. Repeating
a scan after closing a canvas safely replaced the family. Exported observed
ratios matched their respective baseline counts, and raw-LE thresholds were
60 through 15 ns in 5 ns steps. Rendered dt, retained/rejected, raw-LE and ratio
plots were inspected. Synthetic coincidence checks covered inclusive ±10 ns
bounds, missing times, valid zero time, sign, disabling the cut and zero-CDet
events in the denominator. Earlier validation results above used their stated
older selections and should not be compared as if the baseline were unchanged.

The scan batch toggle was checked on the same 100,000-event sample across all
29 default selections in both modes. All 99 batch PDFs were written and CSVs
were byte-identical between modes. Batch scans left no canvases from their own
family; repeating LE after a retained-canvas run also passed. The caller's ROOT
batch flag, unrelated canvases, other scan families and loaded events were
preserved. This tests resource handling, not the cause of the reported crash.

### HCal-minus-ECal event counting correction

A compiled synthetic regression check supplied six qualifying bar-30 pulses
across three events. The CDet curves retained six entries each; shifted
HCal-minus-ECal had exactly three, one per event at the expected time. The
check also covered wrong-bar and failed-cut pulses, invalid timing, events with
only out-of-display CDet pulses, zero-CDet events and repeated calls. The
standalone all-ECal timing histogram retained its original event counts.

### Signal-window event overlay checks (December 10, 2026)

Compiled synthetic checks covered multiple pulses per event, mixed in/out-window
pulses, inclusive −32 ns and exclusive −22 ns boundaries, configured window
changes, stored-residual versus plotted-time differences, wrong bars, failed
pulse cuts, missing times, flow bins, zero-CDet events, coincidence disabled,
repeated calls and reload cleanup. Ten qualifying pulses across seven events
gave 10/10/7 entries in the original overlay and 10/10/4 in the duplicate.
Both CDet histograms were identical bin by bin, including flow bins.

A 100,000-event run-6077 check used ECal (−5,5) ns, LE (0,60) ns, ToT > 0,
|rx| <= 0.15 m, and HCal-minus-ECal [-10,10] ns. Of 16,654 selected coincidence
events, 2,151 had a qualifying bar-30 pulse: 804 had a signal-window pulse and
1,347 had none in that window. Another 14,503 had no qualifying bar-30 pulse.
These are conditional sample counts, not a bar-efficiency result. The rendered
signal-gated overlay was inspected.

![Bar-30 timing overlay with only HCal-minus-ECal gated on a CDet signal-window hit](PusleStudy/signal_window_overlay_preview/run6077_bar30_signal_overlay.png)
