# Reproduction target

Purpose: define the version 1.0 reproduction target, coverage and checks.
Read when: porting or restructuring a method, comparing results or converting a prototype project.
Update when: the target, port procedure, coverage, references or accepted differences change.

## The requirement

Version 1.0 reproduces every per-observation measurement in the prototype's
feature table under the prototype's own settings, except the groups the user
deferred: the sensitivity spectrum, settings sweeps and waveform recurrence.
It also reproduces the event, cycle, state and spectrum records behind them.
Reproduction comes first. The redesign judges its structure, names and
defaults against that reproduction.

- A redesign may change structure, names, units and defaults.
- A changed value needs an
  [intended difference](methods.md#intended-differences-from-the-prototype)
  with a manufactured case that shows the reason.
- OscarKit's defaults can differ from the prototype's settings. The settings
  must still express the prototype's choices exactly.
- The prototype's settings serve as reference inputs. Reproducing a value
  alone cannot justify recommending a preset.

## Where the reference lives

The untracked `.local/reference.md` locates the prototype, maps modules
to port modes and destinations, and lists the comparison commands.
Follow the [private material rules](../../AGENTS.md#protected-inputs-and-private-material)
when adapting code or settings. Keep the original project files and
comparison scripts in the prototype.

## How a port is done

Keep verified OscarKit code. Adapt the prototype's source for the rest.
Redesign only where OscarKit's design differs.

| Mode | When | What it means |
| --- | --- | --- |
| Keep | OscarKit's code already matches the prototype on its private comparison set | Readers, window membership, the sampling interval, baselines, the Hann spectrum and band power, segments and bridges, the fixed detector filter, the project save engine |
| Adapt | The prototype has working code that OscarKit needs | Adapt the module in one reviewed commit. Use seconds and hertz, `None` with a `Status`, keyword-only records and OscarKit's terms. Remove study vocabulary, identities, paths, results and import-time configuration. Port only tests with analytical or hand-derived answers. |
| Rewrite | OscarKit's design deliberately differs | Settings and project files, the glue that builds observations, the desktop frame and the settings editor |
| Leave | The feature serves the study only | Review records and concerns, spatial surveys, noise references, cycle models, recovery estimation, freshness enforcement, cohort reports |

The prototype can contain errors. Reduce any discrepancy to a manufactured
case and resolve it against the [method contract](methods.md). If the
prototype is wrong, keep the correct value as an intended difference with
that case. Flag the potential effect on the study for the user.

For each implementation step of a numerical port, follow the
[roadmap's review and commit sequence](../roadmap.md#how-a-slice-is-run).

1. Port the code with [known-answer tests](../../CONTRIBUTING.md#tests).
   Include the method contract and [coverage](#coverage) updates in the same commit.
2. Before committing, run the full suite. Preserve known answers and
   captured values except for documented intended differences.
3. For a shared quantity, run the comparison harness against an installed
   wheel built from that commit. Use the [comparison rules](methods.md#comparison-normalization-and-tolerances)
   for exact and floating-point fields. Run the capture script in check mode.

### The harness and the capture script

Both are written once, in the prototype, because they read its recordings or
run its code. The prototype's handoff plan specifies them, and
`.local/reference.md` points to it. The capture supplies manufactured records.
The harness compares installed revisions on the prototype's recordings.

| Tool | What it does | What it reports |
| --- | --- | --- |
| Comparison harness | Runs the prototype's calculation and the installed OscarKit build on the same samples and settings for every saved observation, converts units, and compares every mapped column and record | Every difference, with its size, for each column, and the columns not yet covered. Differences already explained carry their reason. An unexplained difference in a covered column stops the slice until it is settled. |
| Capture script | Defines manufactured cases from formulas, each with a structure that can be counted by hand, and runs the prototype on them with explicit settings | One fixture per case, holding its inputs, its settings and every record and feature, in the prototype's field names converted to seconds and hertz. Fixtures land in OscarKit's ignored `.scratch/reference-capture/`. The slice that uses them moves them into `tests/reference/` after the private-pattern check, and its tests map the names. A check mode compares existing fixtures. |

The harness replaces the earlier comparisons of peaks, baselines and spectra.
The window, workbook and inspector comparisons keep their own checks.

### Leaving the cross-checks

The harness checks compatibility. OscarKit's own tests check each rule
against its definition.

1. Retire a method's fixtures once analytical tests cover each rule and
   the harness reports no unexplained differences for its columns.
   Follow the [protected input rule](../../AGENTS.md#start-here)
   for removal as well as replacement.
2. After the [reproduction check](#done-when), the harness no longer runs with
   each slice. It stays in the prototype for the study's adoption.
3. At most one end-to-end fixture of the starter project remains, generated by
   OscarKit itself. It guards against unintended changes, and is regenerated
   on purpose when an intended change alters a value.

## Checking a numerical port

| Question | How to answer it |
| --- | --- |
| Does the code implement the definition? | State the input, units, eligible samples and the expected output or the reason it is unavailable. Calculate a small answer by hand, from an identity or with an independent reference. A known polynomial checks a fit. For a Hann power spectrum, the density bins times their frequency spacing must sum to the input's mean square weighted by the squared taper. Include an edge case where plausible implementations differ. [SciPy spectral analysis](https://docs.scipy.org/doc/scipy/tutorial/signal.html#spectral-analysis) |
| Does the port preserve the intended behavior? | Run the [harness](#the-harness-and-the-capture-script) for shared quantities. Resolve discrepancies against the definition before updating a reference. Record an [intended difference](methods.md#intended-differences-from-the-prototype) with a manufactured case so an earlier result can still be explained. |
| Is the measurement accurate enough for its proposed use? | Set the acceptable error from the intended use when possible. For a pulse detector, measure missed and extra events and the timing error in seconds across relevant sampling intervals, drift and noise levels. Include a no-pulse control. Report the tested range and its limits. |

Verification checks a calculation against its definition. Validation for a
scientific use needs evidence about the signals and conditions the method will
meet. [NASA overview of verification and validation](https://www.grc.nasa.gov/www/wind/valid/tutorial/overview.html)

## Captured references

**First peak reference.** The
[manufactured reference](../../tests/reference/peak_reference.json) stores the
full time axis in seconds, two signals in arbitrary intensity units and one
set of settings. The baseline subtracts a fitted constant from each window.
The detector uses the unsmoothed result and the same absolute range floor in
every case.

| Case | What the port must reproduce |
| --- | --- |
| Full periodic trace | Three complete trough-to-trough cycles and two successive rising half-amplitude intervals give a period of 120 s. The maximum on the final sample is censored, because the recording ends before a reversal confirms it. |
| Short window on that trace | Moving both bounds just past their samples leaves one complete pulse of amplitude 7. Its span is measurable. No interval joins successive rising crossings, so the period is unavailable. |
| Drift and noise | The signal stays below the range floor. The event count is zero. Amplitude and timing each carry their own reason for a missing value. |

Each event keeps its zero-based sample index in the full recording. An
interpolated crossing also keeps its time and the time of the sample that
confirmed it. The [reference tests](../../tests/reference/test_peak_reference.py) check
the analytic waveform and compare every saved event with the calculation.

**Two pulses separated by a gap.** Two segments of equal duration are
separated by a 90 s acquisition gap. Each holds a confirmed trough, peak and
trough. The pulses peak at native indices 2 and 7, at 30 s and 180 s. Each has
amplitude 4 and lasts 30 s from trough to trough. Each supplies one rising
crossing, so no interval within a segment exists.

- The default policy measures the earlier pulse.
- With `support.policy = "all_segments"`, one call returns both pulses, and
  the crossing interval stays unavailable.
- Each segment holds its half-open native index range, events, cycles and
  timing. Cycle numbers start at zero within each segment. The earlier segment
  wins the duration tie for the reference.

The [timing tests](../../tests/numerics/test_compute.py) also exercise segments whose
timing directions differ from the pooled choice.

**Prototype capture.** The capture script recorded nine manufactured cases,
each with its inputs, settings, records, summaries and spectra:

- the three peak reference cases;
- a square wave;
- a constant high trace;
- a censored first state;
- an acquisition gap;
- an excluded run, with and without a bridge.

The [record comparison](../../tests/reference/test_detector_records.py)
matches the nine captures in `tests/reference/` within the
[contract tolerances and intended differences](methods.md#intended-differences-from-the-prototype).
It checks native indices, resolved thresholds, events, cycles, states and
supplementary extrema. Each detector uses its own captured floor on the same
prepared samples. The same captures check reference support, spectra, cycle statistics, crossing timing, plateau occupancy and event–spectrum agreement.
Add a case only when a slice needs a reference these lack, such as alternating pulses
for the timing summaries, and pair a new periodic case with a drift-and-noise
control under the same settings. Generated cases are test fixtures, not
biological validation.

## Using the earlier implementations

The prototype supplies units, sample membership, numerical values and
unavailable results. The archived MATLAB redesign supplies failure cases and
the reasons they matter. These decisions are already carried into this
checkout:

| Decision | Evidence |
| --- | --- |
| Exact closed bounds. Two included windows cannot share a sample, and the editor reports that conflict. | [On-sample, off-sample and final bounds](../../tests/numerics/test_sampling.py) |
| The first sample of a tied extremum is kept, and a reversal must strictly exceed the threshold. A complete pulse is counted separately from the intervals that timing needs. | [Ties and threshold equality](../../tests/numerics/test_compute.py) and the [three reference cases](../../tests/reference/test_peak_reference.py) |
| Source samples, clocks and ambiguous mark rows are preserved. A named ROI and its [box](architecture.md#bringing-in-roi-geometry) follow the original heading when columns move. A changed sheet can require a fresh mapping. | [Reader cases](../../tests/contracts/test_readers.py) and the [saved-session exercise](workflow.md#saving-decisions) |
| A saved project protects the imported bytes through replacement, recovery and export. The inspector lists net changes and keeps a failed draft. | [Archive and re-import](../../tests/contracts/test_archive.py) and [desktop save](../../tests/desktop/test_save.py) |
| Optional recorded outlines match by source ROI and inclusive pixel extents. They add no observations. | [Independent cases](../../tests/contracts/test_roi_outlines.py) and [map selection](../../tests/desktop/test_folders.py). The prototype supplies only boxes. |
| A failed recalculation clears its old markers. An export carries the settings and coordinates of the stored result. | [Inspector failure case](../../tests/integration/test_inspector_export.py) and the [script export](../../tests/integration/test_starter.py) |

Keep cycle amplitude, same-direction crossing intervals, time above a
plateau threshold and spectral power distinct. Use the
reference segment's own timing for the event–spectrum comparison. A fitted or
spectral peak can be a harmonic of a longer repeating pattern. No port needs a
fitted rhythm classification or generic biological presets.

## Coverage

Status words: **Done**, **Partial**, **Missing**, **Deferred** (the user
accepted a reason) and **Adopter** (project metadata that an adopter joins by
observation key). A partial or missing status names the
[roadmap](../roadmap.md) slice that closes the gap.

| Measurement group | What the prototype reports for each observation | Status |
| --- | --- | --- |
| Import and membership | Source samples and marks, sampling interval, exact closed window membership | Done |
| Sample accounting | Sample, missing, excluded and observed counts; duration; excluded spans; sampling irregularities (count, largest deviation, largest step) | Done |
| Raw level | Start, end, mean and median of retained native samples | Done |
| Baseline correction | Fit status, support count, parameters and fit error; mean, minimum and maximum of the fitted curve; subtraction or fractional change; split fits when samples are excluded | Done |
| Size of the corrected signal | Spreads P99–P1, P95–P5 and interquartile; range (maximum − minimum); centered RMS variation on the reference segment | Done |
| Support | Policy, status, reference segment bounds, duration and sample count; usable samples; segment count; gap limit | Done. The [inspector comparison](../../tests/integration/test_inspector_export.py) checks displayed runs and excluded spans against native times and the export. |
| Spectrum | Regular-grid counts and coverage; total power; resolution; power in named fixed bands; relative primary power and its status; cycles at each band's lower edge and support tier; adaptive peak frequency, period, power, status and edge flag | Done |
| Sensitivity spectrum | The same primary band, relative power and peak from a DPSS multitaper estimate | Deferred: live settings preview serves inspection; revisit after 1.0 |
| Detector input | No smoothing; a fixed low-pass cutoff; a spectrum-guided cutoff (a multiple of the adaptive peak, capped at a fraction of the Nyquist frequency) | Done |
| Peak detector summary | Event and cycle counts; analyzed duration; `trough_to_trough` mean, SD and CV; amplitude mean and median; mean `up_to_down_s` and `outside_span_s`; mean `up_to_down_fraction`; slope means; rejected cycles | Done |
| Plateau detector summary | The peak summary fields, plus high-state occupancy and its bounds, known and unknown duration, complete high and low states with their mean widths, and the duration-weighted cycle fraction | Done |
| Timing | For each detector: mean, SD and CV of same-direction crossing intervals; interval count; longest adjacent run; rising and falling means separately; selected landmark; whether enough adjacent intervals occur; whether the frequency lies inside the adaptive search range | Done |
| Event–spectrum agreement | Reference-segment timing against the adaptive spectral peak, per harmonic, in resolution cells; matched harmonic; agreement flag | Done |
| Settings sweeps | Ranges of timing, amplitude, `up_to_down_fraction` and occupancy across threshold grids; the share of settings with a value | Deferred, as above. The step functions let an adopter compute them. |
| Waveform recurrence | Recurrence score and pair count | Deferred, as above |
| Records | Segments, both detectors' events and cycles, plateau states, supplementary extrema, timing intervals and reference spectrum bins | Done. The [capture comparison](#captured-references) checks returned records. The [export tests](../../tests/integration/test_project_export.py) check keys and dictionary coverage. The [inspector comparison](../../tests/integration/test_inspector_export.py) checks displayed state intervals and censoring against the script export. |
| Source mapping | Requested and resolved columns, source rows, declared sampling interval and normalized array input | Done |
| Settings | Shared project sections and per-readout processing, including distinct baseline corrections; normalized file round trips and identities | Done |
| Curation | Window bounds and notes; inclusion at each scope with reasons; readout-specific sample exclusions; after-gap rules | Done. Includes the full-clock after-gap rule, all four inclusion scopes and the [manufactured project](../../tests/contracts/test_project.py). The inspector [records mark crossings](../../docs/peaks.md#edit-a-window) when setting bounds. |
| Labels and metadata | Window condition and its neighbours; biological unit; dates; ROI role | Done for the window condition and declared recording metadata in every observation table. Other labels are adopter fields. The [cohort matrix](../../docs/import.md#compare-groups) derives protocol order and groups existing labels for inspection. |
| Review checklist | A project-specific working rule built on these measurements | Adopter |

## Converting a prototype project

The project tables mirror the prototype's
([architecture](architecture.md#projects-and-curation)), so the conversion is
a mapping. The prototype's adoption converts a copy of its project. Write the
mapping in the prototype. The conversion must pass these checks.

- It never modifies the source, refuses an existing destination and gives
  identical output on repeated runs.
- **Exact membership.** For each window, compute the prototype's index range
  with its own comparison on minute values. Convert times and bounds exactly
  from their decimal text: multiply by 60 and round once. The converted range
  must be identical. If rounding moves a boundary sample, move the bound to
  the adjacent float (`math.nextafter`) only if every sample index is
  preserved. Otherwise report the window and stop.
- **Sampling interval.** Compute it with the prototype's rule on the minute
  values, convert it exactly and store it as declared for the recording.
- **Decisions.** Inclusion and notes at each scope copy across with their
  reasons. Historical inspection records stay in the prototype's archive.
  Recovery exclusion counts become after-gap rules with reasons.
- **Settings.** Map every prototype key or report it as dropped, with a reason.
  Duplicated detector fields must agree. `split = "when_excluded"` reproduces
  the prototype's baseline pieces.
- **Report.** List files and digests, rows mapped, values dropped, warnings,
  bound adjustments, and a comparison of inclusion and window sample indices
  before and after.

## Done when

1. Every coverage row is Done, Deferred or Adopter.
2. The prototype converts a copy of its project and runs a pinned OscarKit
   build with its own settings. The harness reports every covered column as
   matched.

Both conditions hold. On 2026-12-23 the prototype reopened a converted
project with a pinned OscarKit build. The original sample membership,
curation and every covered comparison passed under the
[comparison rules](methods.md#comparison-normalization-and-tolerances).
The prototype keeps the conversion and the per-column record.
This checks compatibility with its saved settings. The deferred groups
and adopter fields in [coverage](#coverage) remain outside that comparison.
