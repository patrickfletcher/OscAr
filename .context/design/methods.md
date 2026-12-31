# Method contract

Purpose: define the calculations, when each result is available and how to check it.
Read when: implementing or checking a measurement, interpreting its status or assessing a change in a result.
Update when: a numerical rule, setting, availability condition or comparison tolerance changes.

Use the rule names below to connect a calculation to its tests and the
[glossary](../../docs/glossary.md). Each export identifies the package
version and source revision. Versions for individual rules are [parked](decisions.md#measurement).

The [tolerance module](../../src/oscarkit/_rules.py) defines the tolerances
used during calculation. The [comparison tolerances](#comparison-normalization-and-tolerances)
apply when checking results. Every rule below is implemented unless its row says so.

## Rules

| Rule | Current convention |
| --- | --- |
| `window.membership` | `start_s <= t <= end_s`, compared exactly |
| `sampling_interval.grouped` | Mean of the largest group of similar steps in seconds on the [full clock](#sampling-interval-windows-and-segments). A declared interval takes precedence. |
| `support.gap` | A step ends a segment when it exceeds the gap limit times the sampling interval plus a tolerance. The tolerance is 1e-9 min (6e-8 s) for exclusion runs and after-gap rule expansion, and `max(1e-9 min, 1e-6 × interval)` in detector preparation and regularization. |
| `support.reference` | The longest segment by native duration; the earlier wins a tie |
| `excluded_span` | [Excluded spans and bridges](#excluded-spans-and-bridges). Bridge width is compared with a 6e-8 s tolerance. |
| `baseline.polynomial` | Least squares on centered, scaled time, degree 0 to 2. Degree 0 is the mean of the retained samples. |
| `baseline.anchored_butterworth` | A quadratic anchor. Its residual goes on a regular grid with bounded linear interpolation and through a zero-phase Butterworth filter with Gustafsson edges. The order applies per pass. |
| `baseline.fractional` | `(F - B) / B` with unit `1`. A divisor with `abs(B) <= 1e-12` leaves that sample unavailable. |
| `spectrum.grid` | Starts at the segment's first retained sample. Use the [aligned samples](#sampling-interval-windows-and-segments) directly. Otherwise interpolate linearly at `floor(span / interval + 1e-9) + 1` points. Require at least 10 points and report the unused tail. |
| `spectrum.detrend` | None, the mean, or a least-squares line on the centered, scaled sample index |
| `spectrum.periodogram` | Periodic Hann taper; `scipy.signal.periodogram` with `detrend=False`, one-sided, density scaling; `nfft = max(2048, 2**ceil(log2(n)))` |
| `spectrum.support` | Support duration `(n - 1) × interval`; resolution is its reciprocal |
| `spectrum.bands` | Integrate the piecewise-constant density over the cell around each bin centre, by exact overlap with the band. End cells are extrapolated. |
| `spectrum.peak` | Bins with `low <= f <= high`. Zero power when their sum is at most 1e-30. Flat when every bin is close to the first. Tied when several bins are close to the maximum. Closeness uses `rtol = 1e-12` and `atol = 1e-30`. |
| `spectrum.adaptive` | [Spectrum availability](#spectrum-availability) gives the search range. A peak is near an edge when closer than `half_cells / D`. |
| `spectrum.dpss` | Deferred, with no implementation. `dpss(n, NW, Kmax=K, sym=False, norm=2)`, then the equal-weight mean of the single-taper density periodograms at the same `nfft` |
| `detect.prepare` | [Detector input](#detector-input). The filter order is 2. |
| `detect.guide` | Cutoff `min(multiplier × the segment's adaptive peak, nyquist_fraction × 0.5 / interval)`. A segment without a peak is detected unfiltered and flagged. |
| `detect.percentiles` | `numpy.percentile`, linear method, on the segment's detector input |
| `detect.peak`, `detect.plateau` | [Detectors](#detectors) |
| `cycles.values` | Extrema, levels and slopes come from the signal interpolated at the cycle ends plus the interior samples. Slopes are adjacent differences. Crossing interpolation is optional. |
| `timing.edges` | Slope at the adjacent native sample pair ending at `searchsorted(t, crossing, "left")`. Both crossings need finite, nonzero slopes, so a pair that includes an excluded sample supplies none, also beside a bridge. The higher median slope magnitude selects the direction. Rising wins a tie. |
| `samples.summary` | Raw levels and corrected percentiles use all retained native samples. Centered RMS variation and a separate P95–P5 spread use the reference segment. Clock irregularities count steps whose absolute deviation from the window median exceeds the configured tolerance in seconds. |
| `detector.summaries` | [Availability by group](#availability-and-statuses). Only accepted cycles contribute. Censored high and low states contribute to occupancy. |
| `agreement` | [Timing and agreement](#timing-and-agreement) |

## Sampling interval, windows and segments

**Sampling interval.** Count the steps within 15% of each observed step
on the full recording. Average the largest group in seconds. For tied groups
with a common member, average their union, counting each step once. Separate
winners or no steps require a declared interval. A single step counts, even
at 0.1 ms. Two steps of 15.0007 s and 14.9988 s give 14.99975 s.

The tolerance keeps 2 s steps separate from 4 s gaps. On 100 manufactured
2 s clocks with 100 ms timestamp jitter, the worst error was 10.24 ms at
15% and 60.25 ms at 5%. Use 600 ticks plus independent normal errors with
NumPy `default_rng` seeds 0 through 99. For odd seeds remove 60 indices
drawn without replacement from the same generator. Rates this close together
can merge, so declare the interval when the recording switches rates.

**Rounded times.** Allow eight floating-point spacings at the largest absolute
source time for subtraction and reconstruction. Two recurring adjacent
multiples of a common time unit can also indicate export rounding. Require
each step length at least twice and a unit at most 15% of the interval.
Try a whole sampling frequency in hertz, then short decimal intervals in
seconds. Accept a candidate only if all times fit its ticks within one
rounding unit, allowing an offset and missing ticks. Otherwise keep the mean.
Very coarse rounding can look exactly like missed ticks.

**Aligned samples.** The spectrum and both filters use native values directly
when each elapsed time matches its successive tick within
`max(6e-8 s, 1e-6 × interval)`, or the spread of tick errors fits the
recording's verified rounding unit. A short window inherits that precision.
Use the grid span for frequency calculations and the recorded span for
coverage. A partial tail or a skipped tick still needs regularization.

On 30 December 2026 the [600-sample noise check](../../tests/numerics/test_spectrum.py)
at 1 s gave the expected Hann-weighted mean square of 1.053725 in squared
signal units with zero fills. The old 1.002 s grid gave 0.677573 with 596
fills. All [nine captures](../../tests/reference/test_detector_records.py)
recovered their recorded 15 s interval and matched the reference checks.

**Windows and segments.**

- Window membership is exact and closed. Two windows of one recording cannot
  share a sample.
- On first import, start a window at the first sample and at each distinct
  interior mark. Include the last sample. Keep a sample exactly on an
  interior mark in the following window. End the preceding window at its
  last sample. If that leaves zero duration, end halfway to the transition
  so the window can contain its single sample. A mark between samples can
  serve as both bounds. Skip intervals with no samples. Keep every mark.
  A project needs at least two distinct times per recording.
  [Hand-partitioned clocks](../../tests/contracts/test_project.py)
- A segment ends at a missing sample, at a step above the gap limit, or at an
  excluded run that cannot be bridged. Segments never extend past a window.

| Situation | Representation | Effect |
| --- | --- | --- |
| Missing value at a recorded time | `NaN` | Ends a segment. Never filled outside regular-grid steps. |
| Step above the gap limit | No samples | Ends a segment |
| Shorter delay | Samples at their recorded times | Same segment. Regular-grid steps interpolate across it and count the filled values. |
| Excluded sample | Value kept and masked | Not an observation. Bridged or segment-ending, as below. |
| Mark row in a source file | Protocol mark | None |
| Invalid readout value | `NaN` | Same as a missing value |

## Excluded spans and bridges

For one observation with native samples `t[0..n-1]`, take each maximal run of
excluded samples at native indices `i..j`.

- **Excluded span:** the closed span `[t[max(i-1, 0)], t[min(j+1, n-1)]]`,
  from the sample before the run to the sample after it.
- **Bridgeable** when `0 < i` and `j < n-1`, samples `i-1` and `j+1` are
  retained, every step from `i-1` to `j+1` passes the gap rule, and
  `t[j+1] - t[i-1]` is at most the bridge limit.
- A missing sample that is not excluded never joins a run. It ends a segment.

| Use | Rule |
| --- | --- |
| Segments | A bridgeable run joins the segments on both sides. Any other run ends the segment. |
| Regular-grid steps | Interpolate linearly across a bridged run between its retained neighbours. Count the filled values and never report them as samples. |
| Cycles | A cycle with `start < span_end` and `end > span_start` gets status `CROSSES_EXCLUSION` and leaves the summaries |
| Timing intervals | Never join cycles across an excluded span or a rejected cycle |
| Plateau states | A state that overlaps a span is split. The earlier part ends at the span start and is right-censored. The later part starts at the span end and is left-censored. |
| Durations | A segment's analyzed duration subtracts its overlap with excluded spans |

## Baseline

- The fit uses retained samples, which are finite and not excluded.
- With `split = "never"`, one fit spans the window. It can cross a gap that the
  method's own interpolation limit allows.
- `"at_breaks"` fits separate pieces on the segments that the gap and bridge
  rules define on the uncorrected signal.
- `"when_excluded"` splits only when the observation has excluded samples.
- A piece with too few samples for its method has no baseline. The other
  pieces still give measurements.
- The anchored Butterworth fit needs at least `max(5, 2 × order + 1)`
  retained samples and as many grid points. Its filter must have stable
  poles. Its single-pass gains at zero frequency and at the cutoff must match 1
  and $1/\sqrt{2}$ within a relative error of $10^{-6}$. Otherwise the fit is
  unavailable. The result reports the grid interval, the point count and the
  unused tail.
- The anchored fit applies `filtfilt` to transfer-function coefficients,
  because SciPy offers Gustafsson edges there and not in `sosfiltfilt`. SciPy
  [prefers second-order sections](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.filtfilt.html)
  for fewer numerical problems, and the detector input uses them. A high order
  at a very low cutoff fails the gain check above. At 0.001 of the Nyquist
  frequency, order 4 failed and order 3 passed. See the
  [known limit](../known-issues.md#limits-with-a-workaround).
- Corrected values are `NaN` at missing, excluded, unfitted and zero-divisor
  samples. The result counts the unfitted and zero-divisor samples.

## Spectrum

Spectra use the reference segment's corrected signal before any detector
smoothing.

### Spectrum availability

| Branch | Available when | Unavailable statuses | Qualifications |
| --- | --- | --- | --- |
| Regular grid | The reference segment has at least 10 retained samples, a positive span and at least 10 grid points. A gap above the limit has already ended the segment. | `TOO_FEW_SAMPLES`, `NUMERICAL_LIMIT`, or the status of the support or baseline step. The anchored fit can report `GAP_EXCEEDS_LIMIT`. | Filled count and unused tail |
| Fixed band power, per band | The spectrum is available. The upper edge is at most the Nyquist frequency and at most the target's upper edge. The support duration times the lower edge reaches `minimum_cycles`. | `BAND_EXCEEDS_NYQUIST`, `INSUFFICIENT_DURATION` | Support tier: cycles at the lower edge. Samples per cycle at the upper edge are reported only. |
| Fixed-band peak | The band power is available, the band holds bins, and its maximum is nonzero, not flat and unique | `NO_FREQUENCIES_IN_BAND`, `ZERO_POWER`, `FLAT_SPECTRUM`, `TIED_MAXIMUM` | |
| Adaptive peak | The search range `[max(target.low, minimum_cycles / D), min(target.high, 1 / (minimum_samples_per_cycle × interval))]` is not empty, holds bins, and its maximum is nonzero, not flat and unique | `EMPTY_SEARCH_RANGE`, `NO_FREQUENCIES_IN_BAND`, `ZERO_POWER`, `FLAT_SPECTRUM`, `TIED_MAXIMUM` | Near an edge |
| Relative primary power | The primary band is available, and the denominator `[primary.low, target.high]` is supported and positive | `INSUFFICIENT_DURATION`, `BAND_EXCEEDS_NYQUIST`, `ZERO_DENOMINATOR`, `NOT_APPLICABLE` | |

`D` is the spectral support duration. A rounded endpoint can otherwise
move the two-cycle boundary past an exact bin. A missing target falls back to
zero and the Nyquist frequency. The samples-per-cycle limit applies only to
the adaptive search, never to fixed-band power.

The absolute peak tolerance is in density per cycle/min. Its equivalent in density per hertz is 6e-29. A scaled-down sine can fall below it. The [seeded noise control](../../tests/numerics/test_spectrum.py) yields a unique peak and changes the complete-cycle count under guided smoothing.
Fixed bands report unsupported, bare, limited or strong duration support. The default lower boundaries are 2, 3 and 5 cycles.
An adaptive peak without a frequency has no edge flag. A fixed-band peak inherits the reason its band power is unavailable.

**Check the power scale.** With detrending off, sum the density bins and
multiply by the frequency spacing. The result should equal the mean square
of the input weighted by the squared Hann taper. The [power check](../../tests/numerics/test_spectrum.py)
includes the zero and Nyquist frequencies.

**Padding is part of the contract.** Take a 300-sample sine at 0.26667
cycles/min, sampled every 0.1 min. The padded estimate peaks at 0.2685546875
cycles/min, and an unpadded periodogram peaks at 0.2666666667 cycles/min.
Version 1 reports the padded value.

**Named bands.** Set the target range and each named fixed band explicitly
in hertz. For example, a primary band inside the target leaves room for a
slower band from `target.low` to `primary.low` and a faster band from
`primary.high` to `target.high`. The [spectrum settings](../../src/oscarkit/settings.py)
let each project choose its own bands.

## Detector input

- Smoothing acts only on the detector input. Spectra always use the
  unsmoothed corrected signal.
- **Fixed** (`detect.prepare`). Use aligned samples directly. Otherwise each measured segment gets a grid
  `linspace(t0, tN, round((tN - t0) / interval) + 1)`. The filter is
  `butter(order, cutoff, fs=1/step, output="sos")`. It runs through
  `sosfiltfilt` on `x - x[0]` with SciPy's default pad length, and `x[0]` is
  added back. Linear interpolation maps the result to native times. The
  segment has no detector input, and its counts are unavailable, if any of
  these holds:
  - its grid has at most pad length + 1 points, or is too large to represent;
  - the cutoff is at or above the Nyquist frequency of the recording or of the grid;
  - the filter fails the stability and gain check;
  - the output is not finite.

  Other segments still give measurements.
- **Spectrum-guided** is an explicit option and never a default. Each
  measured segment's own adaptive spectral peak sets its cutoff
  (`detect.guide`). Under `longest_segment`, that segment is the reference
  segment. A segment without a supported peak is detected unfiltered and
  flagged.
- Both detectors share the range percentiles, minimum range and choice of
  crossing interpolation for a readout.

## Detectors

**Range.** For each segment, `lower` and `upper` are the range percentiles of
the detector input, and `range = upper - lower`. A segment whose range is at
most `minimum_range` reports `BELOW_MINIMUM_RANGE` with zero events, and its
counts stay available. The exception is plateau `absolute` mode with
`minimum_range = 0`. It analyzes flat segments, so a constant level can be
fully high or fully low, with censored states.

**Peak detector** (`detect.peak`). The reversal threshold is
`max(minimum_reversal, reversal_fraction × range)`. An extremum is confirmed
when the signal moves strictly beyond that threshold from it. Equal extrema
keep the first sample. Terminal candidates are censored. A cycle runs between
consecutive confirmed minima with exactly one confirmed maximum between them.
Its amplitude is the maximum minus the mean of the two minima, which is the
trough level. The span runs between the first and last samples at or above
`trough level + span_level × amplitude`. Its rising and falling times are
crossing times, interpolated unless interpolation is off, in which case the
fall is the first sample below the level. It is unavailable when it reaches
either end of the cycle.

**Plateau detector** (`detect.plateau`). Thresholds are resolved for each
segment.

| Mode | Up threshold | Down threshold | Valid settings | Availability |
| --- | --- | --- | --- | --- |
| `relative_range` | `lower + up × range` | `lower + down × range` | `0 <= down <= up <= 1` | Working |
| `absolute` | `up` | `down` | finite, `up >= down` | Working |
| `mean_offset` | `mean + up × range` | `mean - down × range` | `up >= 0`, `down >= 0` | On request |
| `median_offset` | `median + up × range` | `median - down × range` | as `mean_offset` | On request |
| `median_absolute` | `median + up` | `median - down` | as `mean_offset` | On request |

- The initial state is high when the first value is at or above the up
  threshold, low when it is at or below the down threshold, and otherwise
  unknown.
- An upward crossing occurs at sample `k` when the state is not high and
  `x[k] > up`, or `x[k] == up` and `x[k-1] < up`. A downward crossing is
  symmetric. The upward test comes first.
- Repeated values at a threshold do not alternate the state. A crossing out of
  the unknown state is censored.
- A cycle runs between consecutive uncensored upward crossings with exactly
  one uncensored downward crossing between them.
- Each accepted plateau cycle supplies its first maximum and minimum, including
  the interpolated endpoints. These are supplementary points. Only transitions
  contribute to the event count.

For a plateau cycle, `down_to_up_s` ends at the cycle's closing rise. For
a peak cycle it ends at the next adjacent accepted cycle's rise. Its own
status explains a missing crossing, break, exclusion or final cycle.

**Invariance is limited.** A map `x -> a x + b` with `a > 0` leaves events,
cycle bounds, crossing times and statuses unchanged, up to rounding at exact
ties, in these cases:

- the peak detector, when `minimum_reversal = 0` and `minimum_range = 0`;
- the `relative_range`, `mean_offset` and `median_offset` plateau modes, when
  `minimum_range = 0`.

Values, levels and amplitudes follow the map. A plateau cycle's levels include
values interpolated at its crossings, so they follow it within rounding. A
plateau cycle whose maximum lies only at its two crossings has an exact tie,
and rounding can move its peak time from one crossing to the other.
`median_absolute` is invariant to offsets only, and `absolute` to neither.
Positive floors break scale invariance.

## Timing and agreement

- Each segment chooses its timing direction from the median absolute slope at
  the crossing sample pairs of cycles with both crossings. Rising wins a tie
  (`timing.edges`).
- An interval joins the same crossing in two adjacent complete cycles of one
  segment. Intervals never join segments, excluded spans or rejected cycles.
  Consecutive cycles that a segment break, an excluded span or a rejected
  cycle separates still get a timing record, with no duration and a status
  that gives the reason. The break stays visible in the timing table.
- Pooled timing combines slopes and intervals over the measured segments.
  Each segment also reports its own timing. Under `longest_segment`,
  pooled timing and reference timing use the same single segment.
- `n_intervals` counts all usable intervals. `longest_run` counts the
  longest uninterrupted sequence of adjacent intervals. The support flag
  `enough_adjacent_intervals` is true when that run reaches `minimum_intervals`.
  [Three intervals in two segments](../../tests/numerics/test_compute.py)
  can give a longest run of two. White noise can also meet the minimum.
  A separate flag says whether the reciprocal of the mean interval lies
  inside the adaptive search range.
- **Agreement** is descriptive and never a gate. It compares the
  reference segment's own timing, with its own direction, with the reference
  spectrum's adaptive peak. For each harmonic `h`, the error in resolution
  cells is `|h / period - peak| × duration`, using the reference segment's
  native duration. The smallest error within `half_cells` gives the matched
  harmonic. Guided smoothing uses the same spectrum, so agreement under guided
  smoothing is dependent evidence.

A plateau cycle runs between two rises. Its `cycle_up_to_up` summary includes the last complete cycle. The separate `timing.up_to_up` group uses pairs of adjacent complete cycles. Three complete cycles give three cycle durations and two timing intervals. For peak cycles, the time outside the span and the time to the next rise also have separate means.

Every landmark measure is reported under its own name, with no single
headline period. The [glossary](../../docs/glossary.md#landmark-measures)
gives the names.

## Availability and statuses

Detector groups pool the measured segments. Cycles never span segments.

| Group | Values | Available when | Otherwise |
| --- | --- | --- | --- |
| Counts | Analyzed and unanalyzed segments, events of each kind, cycles, rejected cycles, analyzed duration | At least one segment analyzed. `BELOW_MINIMUM_RANGE` segments contribute zeros. | The failure's status |
| `trough_to_trough` (peak), `cycle_up_to_up` (plateau) | Mean | 1 complete cycle | `NO_COMPLETE_CYCLES` |
| Their spread | Standard deviation (SD), coefficient of variation (CV) | 2 complete cycles | `TOO_FEW_CYCLES` |
| Amplitude | Mean, median | 1 complete cycle | `NO_COMPLETE_CYCLES` |
| `up_to_down_fraction` (peak) | Mean, count | 1 cycle with both crossings | `NO_CROSSINGS` |
| `up_to_down_fraction` (plateau) | Mean, count | 1 complete cycle | `NO_COMPLETE_CYCLES` |
| Weighted `up_to_down_fraction` | Sum of `up_to_down_s` over the sum of cycle durations | 1 cycle with that duration | `NO_CROSSINGS` (peak), `NO_COMPLETE_CYCLES` (plateau) |
| Slopes | Means of the maximum and minimum slopes | 1 complete cycle | `NO_COMPLETE_CYCLES` |
| Occupancy (plateau) | High-state occupancy, known duration | Known high plus low time above zero | `NO_STATE_SUPPORT` |
| Occupancy bounds (plateau) | Lower, upper, unknown duration | Analyzed duration above zero | `NO_SAMPLES` |
| High and low widths (plateau) | Mean and count, each separately | 1 complete state of that kind | `NO_COMPLETE_STATES` |
| Timing | Interval count, longest run, mean interval | 1 interval | `NO_CROSSINGS`, `TOO_FEW_INTERVALS` |
| Timing spread | SD, CV | 2 intervals | `TOO_FEW_INTERVALS` |

Peak results report the plateau-only groups as `NOT_APPLICABLE`. Use the
sample standard deviation. The coefficient of variation is the sample
standard deviation divided by the mean when the mean is nonzero.

| Status | Category | Meaning |
| --- | --- | --- |
| `OK` | ok | Value available |
| `NO_SAMPLES`, `TOO_FEW_SAMPLES`, `MISSING_INPUT`, `ALL_EXCLUDED` | input | Too few usable samples, or a channel absent for the ROI |
| `GAP_EXCEEDS_LIMIT` | input | A gap that a regular grid may not fill |
| `INSUFFICIENT_DURATION`, `BAND_EXCEEDS_NYQUIST`, `EMPTY_SEARCH_RANGE`, `NO_FREQUENCIES_IN_BAND` | support | Duration or sampling cannot support this band or search |
| `FLAT_SPECTRUM`, `ZERO_POWER`, `TIED_MAXIMUM` | signal | No unique spectral maximum |
| `BELOW_MINIMUM_RANGE` | signal | Segment range at or below the minimum range. Counts stay available. |
| `NO_COMPLETE_CYCLES`, `TOO_FEW_CYCLES`, `NO_CROSSINGS`, `TOO_FEW_INTERVALS` | signal | Too few cycles, crossings or intervals for this group |
| `NO_STATE_SUPPORT`, `NO_COMPLETE_STATES` | signal | No known high or low time, or no complete state of a kind |
| `ZERO_DENOMINATOR` | signal | A zero relative-power denominator, or fractional change with no usable divisor |
| `CROSSES_EXCLUSION`, `SEPARATE_CYCLE_RUNS` | signal | A cycle or interval overlaps an excluded span, or a break separates its landmarks. |
| `FILTER_UNSUPPORTED`, `FIT_FAILED`, `NUMERICAL_LIMIT` | method | The filter or baseline cannot run on this observation, or a grid or result exceeds what the method can represent |
| `NOT_APPLICABLE`, `NOT_REQUESTED`, `UPSTREAM_UNAVAILABLE` | method | Not meaningful here, not requested, or an earlier step unavailable |
| `EXCLUDED` | curation | Excluded by a curated decision; the inventory holds the reasons |
| `ERROR` | execution | Unexpected exception during a batch |

[Status](../../src/oscarkit/results.py) gives each code a stable snake_case
value and a description. Filter and grid failures can add detail about the
specific calculation. A successful measurement can coexist with a failed
segment. Check `n_unanalyzed_segments` for omitted segments and the
baseline counts for unfitted samples and near-zero divisors. A missing
spectral guide leaves the segment unfiltered and records the reason.

## Cases that distinguish the rules

Use a manufactured case to explain each change that affects reported
results. Check the original samples, settings and units before comparing
values. A disagreement can start well before the step that reports it.

### Import, windows and curation

| Case | Expected result |
| --- | --- |
| Time and marks | Preserve an odd final sample and a mark at time zero. A text mark and a blank measurement at 1 s occupy [distinct source rows](../../tests/contracts/test_readers.py). Preserve an ambiguous row with only its first signal cell populated until its role is resolved. |
| Clock reset | A note saying “No clock reset” stays a mark. A time decrease to within 1.5 median steps of zero starts a new clock. A restart row without values records the reset. Any other decrease is an error. [Reader checks](../../tests/contracts/test_readers.py) |
| Declared sampling interval | [Steps of 2 and 4 s](../../tests/contracts/test_readers.py) have no unique most common step. Import needs a declared interval. A declared 2.5 s survives reopening and re-import. |
| Initial windows | A mark at 70 s on a 10, 40, 70, 100, 130 s clock gives [windows of 10–40 s and 70–130 s](../../tests/contracts/test_project.py). Distinct marks stay separate. |
| Edited windows | The inspector [records mark crossings](architecture.md#data-model). In the [marked workbook](../../tests/desktop/test_inspector.py), extending W2 through 216 s moves the start of W3 to 222 s in the same edit. |
| After-gap rules | The recording stores the count, readout and ROI scope, gap threshold and reason. On a [2-to-7 s gap](../../tests/contracts/test_project.py), a two-sample rule still excludes the sample at 8 s after moving the window start. |
| ROI assignment | A small ROI outside all larger boxes can still need [parent review](../../docs/rois.md#release-an-roi-that-waits-for-review). The [export check](../../tests/integration/test_project_export.py) holds back its feature rows across readouts and windows. An included ROI missing a readout column blocks export before computation. |
| Readout settings | [Two readouts](../../tests/contracts/test_settings.py) share sampling and support. One uses subtraction and the other fractional change. Notes and labels do not change the settings identity. |

### Detector input, cycles and timing

| Case | Expected result |
| --- | --- |
| Constant input | Subtracting the arithmetic mean of the [constant 4-unit trace](../../tests/reference/test_detector_records.py) gives exactly zero. The captured polynomial fit left one floating-point spacing at 4. Both yield the same high state with the recorded absolute thresholds. |
| Baseline failure | A near-zero fractional divisor gives `NaN` at that sample and a count. The status stays `OK` unless no sample has a usable divisor, which gives `ZERO_DENOMINATOR`. A divisor below zero is usable and reverses the sign of the change. If the fit cannot run, report `FIT_FAILED` or `GAP_EXCEEDS_LIMIT`. Steps that need it report `UPSTREAM_UNAVAILABLE`. |
| Unsupported filter | A fixed cutoff at or above the Nyquist frequency gives `FILTER_UNSUPPORTED` on the detector branch only. A [64 s high segment](../../tests/numerics/test_summaries.py) and a separate unsupported 3 s segment give occupancy bounds of one because only analyzed time contributes. |
| Partial support | A flat segment and an isolated sample give zero events and [one unanalyzed segment](../../tests/integration/test_starter.py). On [one sample](../../tests/numerics/test_summaries.py), the irregular-step count is unavailable because there is no median step. |
| Segment selection | For [25 samples with one central exclusion](../../tests/numerics/test_spectrum.py), count both available segments even when only the earlier one is measured. Keep cycles crossing exclusions with `CROSSES_EXCLUSION` and omit them from summaries. |
| Event coordinates | The [record check](../../tests/reference/test_detector_records.py) uses native recording indices. Only plateau segments have an initial state. A censored extremum still has a sample index. |
| Unequal peak cycles | `outside_span_s` is cycle duration minus span. `down_to_up_s` measures to the next rise. [Unequal pulses](../../tests/numerics/test_detectors.py) give 1 s and 3 s respectively. |
| Unequal plateau cycles | [Rises at 1, 5, 11 and 19 s](../../tests/numerics/test_summaries.py) give three cycles of 4, 6 and 8 s. Only the first two intervals join adjacent complete cycles. Their mean is 5 s. The cycle mean is 6 s. |
| Equal crossing slopes | On an alternating 0-to-4 signal at seconds 1 through 8, converting times to minutes first can break a tie. Both slope magnitudes are 4 signal units/s on the native clock. [Both detectors](../../tests/numerics/test_detectors.py) choose rising and measure a 2 s interval. |

### Spectra and agreement

| Case | Expected result |
| --- | --- |
| Exact two-cycle limit | On [65 samples at 6 s intervals](../../tests/numerics/test_spectrum.py), the 384 s span admits bin 64 at 1/192 Hz. Subtracting times in minutes can shorten the span enough to select bin 65, changing a guided cutoff and the events that follow. |
| Empty band search | A [0.09998–0.1 Hz range](../../tests/numerics/test_spectrum.py) around a 0.1 Hz sine holds power but no bin center. Report `NO_FREQUENCIES_IN_BAND`. An unrepresentable grid gives `NUMERICAL_LIMIT`. |
| Unavailable peak | Its edge flag is unavailable. A fixed peak carries its band's reason. |
| Harmonic outside tolerance | Keep the error of every tested harmonic. A [peak one resolution cell away](../../tests/numerics/test_summaries.py) exceeds the default half-cell tolerance. The matched harmonic is unavailable. |
| Frequency qualification | The frequency and adaptive range must both exist to decide whether the frequency lies inside the range. One pulse alone supplies no crossing interval. |

### Exports

[Observation tables](../../tests/integration/test_project_export.py) carry
the observation key, declared metadata and settings identity. An unavailable
scalar is `None` in Python and blank in the table. Excluded observations
keep their reasons. The cycle table retains rejected cycles. Plateau states
and supplementary extrema have their own tables. The dictionary and
manifest identify the denominator band for relative primary power.

Exported crossing intervals identify their scope. Each segment chooses its own
direction. Pooled timing chooses a direction from all contributing slopes and
records the reason when a pair spans separated runs. The
[manufactured two-segment export](../../tests/integration/test_project_export.py)
contains three measured pooled intervals and a gap with an unavailable duration.
The manifest gives explicit sample exclusions as half-open native index ranges,
including for a curated-out observation with recorded samples.

## Conventions without a measured basis

No document records a measurement behind these. Test a result that depends
on one with known signals.

- A spectrum needs a grid of at least 10 points, and the transform pads to at
  least 2048 bins.
- Spectrum-guided smoothing, an explicit option, sets its cutoff at 4 times
  the adaptive peak, capped at 0.8 of the Nyquist frequency.

## Comparison normalization and tolerances

| Input quantity | Conversion to OscarKit units |
| --- | --- |
| Times, durations, periods and widths in minutes | × 60 |
| Frequencies, resolutions and cutoffs in cycles per minute | ÷ 60 |
| Power density per cycle per minute | × 60 for density per hertz |
| Slopes per minute | ÷ 60 |
| Integrated band power, amplitudes, levels, spreads, fractions, CV, counts | Unchanged |

| Field type | Tolerance, absolute + relative |
| --- | --- |
| Statuses, counts, sample indices, segment and cycle membership, landmarks, booleans, matched harmonics | Exact |
| Times, durations and periods in seconds | 1e-9 s + 1e-12 × value |
| Frequencies in hertz | 1e-15 Hz + 1e-12 × value |
| Power density and band power | 1e-12 × the case's largest value + 1e-9 × value |
| Amplitudes, levels, spreads, slopes | 1e-12 × the signal's range + 1e-9 × value |
| Fractions, CV, error cells | 1e-12 + 1e-9 × value |

Treat an exact mismatch as a failed check. For an intentional change,
explain the rule with a [worked case](#cases-that-distinguish-the-rules)
and test the expected answer independently.

## Invariants for property tests

These properties verify the implementation against its definitions.
The first four run as property tests on
signals that Hypothesis generates, in
[test_invariants.py](../../tests/numerics/test_invariants.py). The tests of
invariants 1 and 2 compare the code with independent implementations of the
window, segment, excluded-span and summary definitions. The tests of
invariants 3 and 4 compare the code with itself after a change that must not
matter. Each test fails on a deliberate defect in the rule it checks. Add
another only when a bug shows that it is needed.

1. Window membership equals `start_s <= t <= end_s`, and no sample belongs to
   two validated windows.
2. Segments partition the retained samples. A cycle that crosses an excluded
   span carries `CROSSES_EXCLUSION` and contributes to no summary. Timing
   intervals and clipped states stay on their own side. Bridge width is
   measured between retained neighbours.
3. Changing the values of excluded samples changes no measurement.
4. Affine invariance holds in the [listed cases](#detectors), with exactly
   representable maps: power-of-two scales and integer offsets on
   integer-valued signals, and dyadic plateau thresholds. Peak-cycle values
   map exactly, and plateau-cycle levels within rounding.
5. Shifting sample times and window bounds together by a whole number of
   steps on an integer time grid shifts landmark and confirmation times by the
   same amount. Sample indices, amplitudes, durations and intervals within a
   segment keep their values.
6. Each group's availability follows its own rule. A count can be zero under
   `BELOW_MINIMUM_RANGE`. An observation that cannot be analyzed has
   unavailable counts.
7. Loading the written settings gives the same settings identity, and the
   identities of shipped presets match pinned values on every platform.
8. Undoing an edit returns an equal state. Saving and reopening returns an
   equal state. Adding an exclusion never adds an included observation.
9. A band above the Nyquist frequency is unavailable, and the other bands are
   unchanged.
10. Spectrum-guided smoothing without a guide gives the same detector results
    as smoothing turned off on that segment.
