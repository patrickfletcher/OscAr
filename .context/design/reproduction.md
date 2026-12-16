# Reproduction target

Purpose: state what version 1.0 must reproduce from the prototype, how a port is checked, what is captured and covered now, and how a prototype project is converted.
Read when: choosing the next method, porting or checking one, or judging whether a redesign may change a value.
Update when: a measurement group's status changes, a reference is captured, or the user accepts a deferral or an intended difference.

## The requirement

Version 1.0 reproduces every per-observation measurement in the prototype's
feature table, under the prototype's own settings. It also reproduces the
event, cycle, state and spectrum records behind them. Reproduction comes
first. The redesign judges its structure, names and defaults against that
reproduction.

- A redesign may change structure, names, units and defaults.
- A changed value needs an
  [intended difference](methods.md#intended-differences-from-the-prototype)
  with a manufactured case that shows the reason.
- OscarKit's defaults can differ from the prototype's settings. The settings
  must still express the prototype's choices exactly.
- The prototype's settings values stay with the prototype during the port.
  They are reference inputs, not recommended presets.

## Where the reference lives

The prototype is a private research project. On the development workstation,
the untracked `.local/reference.md` gives its location, the files to read for
each method and the comparison commands. Read its code, tests and method notes
before porting a method. Port the behavior and write new code here. Never copy
its recordings, results, scripts or identities into this repository.
[AGENTS.md](../../AGENTS.md) states the rule.

## How a method port is completed

| Step | Where | Evidence |
| --- | --- | --- |
| 1. Definition, units, support rule and known failure cases | Read in the prototype; write here | A rule entry in the [method contract](methods.md#rules) and a public guide under `docs/` |
| 2. Known-answer tests | Here | Expected values derived by hand, from an identity or with an independent reference |
| 3. Manufactured reference | Captured from the pinned prototype and stored here | A fixture in `tests/fixtures/` and a test that compares every field |
| 4. Comparison on real recordings | In the prototype, against an installed wheel | A pass, or a manufactured counterexample brought back here |
| 5. Status | Here | The [coverage table](#coverage) |

Exact fields must match exactly: statuses, counts, sample indices, segment and
cycle membership, landmarks and flags. Floating-point fields use the
[comparison tolerances](methods.md#comparison-normalization-and-tolerances).

## Checking a numerical port

Start with one quantity that a script should return. Keep its definition and
boundary rules in the method contract, and put the examples that distinguish
those rules in executable tests.

| Question | How to answer it |
| --- | --- |
| Does the code implement the definition? | State the input, units, eligible samples and the expected output or the reason it is unavailable. Calculate a small answer by hand, from an identity or with an independent reference. A known polynomial checks a fit. For a Hann power spectrum, the density bins times their frequency spacing must sum to the input's mean square weighted by the squared taper. Include an edge case where plausible implementations differ. [SciPy spectral analysis](https://docs.scipy.org/doc/scipy/tutorial/signal.html#spectral-analysis) |
| Does the port preserve the intended behavior? | Where the prototype measures the same quantity, run its pinned version and the installed package on identical observations with explicit settings. Check indices, counts and statuses exactly, and floating-point values within the tolerances. Reduce a discrepancy to a small case and resolve it against the definition before updating a reference. Version an intentional change, so an earlier result can still be explained. |
| Is the measurement accurate enough for its proposed use? | Set the acceptable error from the intended use when possible. For a pulse detector, measure missed and extra events and the timing error in seconds across relevant sampling intervals, drift and noise levels. Include a no-pulse control. Report the tested range and its limits. A downstream study can compare representative recordings before relying on a preset. |

Verification checks a calculation against its definition. Validation for a
scientific use needs evidence about the signals and conditions the method will
meet. [NASA overview of verification and validation](https://www.grc.nasa.gov/www/wind/valid/tutorial/overview.html)

Run each port through `analyze`. Return the effective settings, units, native
sample membership, values and reasons for unavailable outputs. For several
segments, expose each measured span and identify the reference segment
separately; a single start and end could imply measurements inside a gap.
Record the method version and the input provenance with each export.

## Captured references

**First peak reference.** The
[manufactured reference](../../tests/fixtures/peak_reference.json) stores the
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
confirmed it. Missed and extra maxima compare the uncensored maxima with the
peaks of the manufactured periodic component inside the window. The
[reference tests](../../tests/test_peak_reference.py) check the analytic
waveform and compare every saved event with the calculation.

**Two pulses separated by a gap.** Two segments of equal duration are
separated by a 90 s acquisition gap. Each contains a confirmed trough, peak and
trough. The complete pulses peak at native indices 2 and 7, at 30 s and 180 s.
Each has amplitude 4 and lasts 30 s from trough to trough. Each supplies one
rising crossing, so no interval within a segment exists and the mean is
unavailable.

- The default policy measures the earlier pulse.
- With `support.policy = "all_segments"`, one call returns both pulses, and
  the crossing interval stays unavailable.
- Each entry in `peak.segments` holds its half-open native index range,
  events, cycles and timing. Cycle numbers start at zero within each segment.
- `peak.reference_segment` selects the reference. The earlier segment wins the
  duration tie.
- The export manifest records each measured range and the rules used.

The [timing tests](../../tests/test_compute.py) also exercise segments whose
timing directions differ from the pooled choice.

**Planned cases.** Deterministic manufactured recordings with known
components serve the starter and the method tests: oscillation, drift, decay,
offsets, noise, transients, gaps, mark rows and ROI families. Generated files
state that they are test fixtures, not biological validation. Pair each known
periodic trace with a drift-and-noise control under the same saved settings,
including the detector floor. Record missed and extra events beside the
recovered periods. As methods move, add a sine, a trapezoid with missing
samples, a flat trace, a short window, drift, alternating pulses, a spike
artifact, a damped transient, a square wave, irregular timing, a long gap,
excluded runs with and without a bridge, and each plateau mode.

**Contract tests.** Importing `oscarkit` reads no data and loads none of
PySide6, pyqtgraph, matplotlib or pandas. Changing a caller's array leaves an
observation intact. Rule versions and preset identities match their pinned
values.

## Using the earlier implementations

Use the prototype for units, sample membership, numerical values and
unavailable results. The archived MATLAB redesign supplies failure cases and
the reasons they matter. A deliberate numerical change needs a named example
and an intended difference.

| Prototype responsibility | Destination |
| --- | --- |
| Recording, windows, ROIs and observation identity | `model`: stable keys, units and exact sample selection |
| Configuration | `settings`: explicit choices, serialized when resolved |
| Baseline, filtering, spectra, detectors, support, timing and agreement | `compute` and one private module per method, each checked against the [rules](methods.md#rules) |
| Workbook import, tables, event records and provenance | `io` and `export`, keeping row grain, units and reasons for unavailable values |
| Bounds, inclusion, drafts, saves and export membership | `project` |
| Navigation, plotting and background requests | `desktop` |
| Sweeps, recurrence, optional models and spatial comparisons | After the core, or with the adopter |

| Decision already carried into this checkout | Evidence |
| --- | --- |
| Exact closed bounds. Two included windows cannot share a sample, and the editor reports that conflict. | [On-sample, off-sample and final bounds](../../tests/test_model.py) |
| The first sample of a tied extremum is kept, and a reversal must strictly exceed the threshold. A complete pulse is counted separately from the intervals that timing needs. | [Ties and threshold equality](../../tests/test_compute.py) and the [three reference cases](../../tests/test_peak_reference.py) |
| Source samples, clocks and ambiguous mark rows are preserved. A named ROI is matched after its column moves. A changed sheet can require a fresh mapping. | [Reader cases](../../tests/test_readers.py) and the [saved-session exercise](workflow.md#saving-decisions) |
| A failed recalculation clears its old markers. An export carries the settings and coordinates of the stored result. | [Inspector failure case](../../tests/test_inspector.py) and the [script export](../../tests/test_starter.py) |

For the remaining ports, keep cycle amplitude, same-direction crossing
intervals, time above a plateau threshold and spectral power distinct. Use the
reference segment's own timing for the event–spectrum comparison. When the
after-gap rule arrives, check a clean cycle on each side and reject one that
crosses the excluded span. A fitted or spectral peak can be a harmonic of a
longer repeating pattern. No port needs a fitted rhythm classification or
generic biological presets.

## Coverage

Status words: **Done** (all five steps), **Partial**, **Missing**, **After
the core** (the user chose to finish the core first; whether 1.0 needs it is
decided then), **Deferred** (the user accepted a reason) and **Adopter**
(project metadata that an adopter joins by observation key).

| Measurement group | What the prototype reports for each observation | Status |
| --- | --- | --- |
| Import and membership | Source samples and marks, sampling interval, exact closed window membership | Done |
| Sample accounting | Sample, missing, excluded and observed counts; duration; excluded spans; sampling irregularities (count, largest deviation, largest step) | Partial: membership and excluded spans only |
| Raw level | Start, end, mean and median of retained native samples | Missing |
| Baseline correction | Fit status, support count, parameters and fit error; mean, minimum and maximum of the fitted curve; subtraction or fractional change; split fits when samples are excluded | Partial: curve summaries missing |
| Size of the corrected signal | Spreads P99–P1, P95–P5 and interquartile; range (maximum − minimum); centered RMS variation on the reference segment | Missing |
| Support | Policy, status, reference segment bounds, duration and sample count; usable samples; segment count; gap limit | Partial: no single support record |
| Spectrum | Regular-grid counts and coverage; total power; resolution; power in named fixed bands; relative primary power and its status; cycles at each band's lower edge and support tier; adaptive peak frequency, period, power, status and edge flag | Partial: grid, total power, resolution and single-band power done |
| Sensitivity spectrum | The same primary band, relative power and peak from a DPSS multitaper estimate | After the core |
| Detector input | No smoothing; a fixed low-pass cutoff; a spectrum-guided cutoff (a multiple of the spectral peak, capped at a fraction of the Nyquist frequency) | Partial: guided cutoff missing (R6, explicit option) |
| Peak detector summary | Event and cycle counts; analyzed duration; cycle duration mean, SD and CV; amplitude mean and median; mean span duration and mean duration outside the span; span fraction; slope means; rejected cycles | Partial: median, dispersion, durations and slopes missing |
| Plateau detector summary | The peak summary fields, plus high-state occupancy and its bounds, known and unknown duration, complete high and low states with their mean widths, and the duration-weighted cycle fraction | Missing; R3 |
| Timing | For each detector: mean, SD and CV of same-direction crossing intervals; interval count; longest adjacent run; rising and falling means separately; selected landmark; period support; whether the frequency lies inside the adaptive search range | Partial: dispersion, separate directions and frequency flag missing |
| Event–spectrum agreement | Reference-segment timing against the adaptive spectral peak, per harmonic, in resolution cells; matched harmonic; agreement flag | Missing; R6 |
| Settings sweeps | Ranges of timing, amplitude, span fraction and occupancy across threshold grids; the share of settings with a value | After the core |
| Waveform recurrence | Recurrence score and pair count | After the core |
| Records | Segment, event, cycle, plateau state and supplementary point records; long spectrum table | Partial: events only |
| Curation | Window bounds and notes; exclusions at each scope with reasons; readout-specific sample exclusions; after-gap rules | Partial: ROI-in-window exclusions only |
| Labels and metadata | Window condition and its neighbours; biological unit; dates; ROI role | Adopter, except the window condition and declared recording metadata here |
| Review checklist | A project-specific working rule built on these measurements | Adopter |

## Converting a prototype project

The prototype's adoption (V2) converts a copy of its project. Write the
mapping in the prototype first. A shared converter can follow when another
project needs one. The conversion must pass these checks.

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
- **Decisions.** Recording, window, ROI and local exclusions become exclusion
  records with their reasons. Local "include" rows with text become notes.
  Historical inspection records stay in the prototype's archive with their
  original meaning. Generated protocol marks become marks.
- **Settings.** Map every prototype key or report it as dropped, with a reason.
  Duplicated detector fields must agree. Display-only filters move to display
  preferences. Exclusion counts held in the prototype's settings become
  after-gap rules with reasons. `split = "when_excluded"` reproduces the
  prototype's baseline pieces.
- **Report.** List files and digests, rows mapped, values dropped, warnings,
  bound adjustments, and a comparison of inclusion and window sample indices
  before and after.

## Done when

1. Every row is Done, Deferred or Adopter.
2. The prototype converts a copy of its project and runs a pinned OscarKit
   build with its own settings. Every covered column matches within the
   tolerances. That comparison runs in the prototype.
