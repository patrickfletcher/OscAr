# Method contract

Purpose: state the numerical rules, availability conditions, statuses, intended differences and comparison tolerances that each calculation follows.
Read when: implementing, porting or checking a calculation, or judging whether a change alters a reproduced value.
Update when: a rule, threshold, status or tolerance changes; record an intended difference when a reproduced value changes.

Version 1 follows the prototype except for the
[intended differences](#intended-differences-from-the-prototype). Each rule
has a name in the table below, such as `support.gap`, so code, tests and
discussion can cite it. Exports identify the code that produced them by its
package version and source-control revision. Rules carry no versions of their
own until results are published or another tool depends on an export
([deferred](architecture.md#deferred-with-the-need-that-would-justify-each)).
The [tolerance module](../../src/oscarkit/_rules.py) defines the calculation
tolerances. A rule marked *Deferred* describes a method not yet ported.
Read the prototype before implementing it
([reproduction target](reproduction.md)). This contract uses the
[glossary's terms](../../docs/glossary.md).

## Rules

| Rule | Current convention | Status |
| --- | --- | --- |
| `window.membership` | `start_s <= t <= end_s`, compared exactly | Working |
| `sampling_interval.modal` | The unique most frequent positive step on the full recording, after rounding each step in minutes to four decimals. None when no unique mode exists. | Working |
| `support.gap` | A step ends a segment when it exceeds the gap limit times the sampling interval plus a tolerance. The tolerance is 1e-9 min (6e-8 s) for exclusion runs and after-gap rule expansion, and `max(1e-9 min, 1e-6 × interval)` in detector preparation and regularization. | Working |
| `support.reference` | The longest segment by native duration; the earlier wins a tie | Working |
| `excluded_span` | [Excluded spans and bridges](#excluded-spans-and-bridges). Bridge width is compared with a 6e-8 s tolerance. | Working |
| `baseline.polynomial` | Least squares on centered, scaled time, degree 0 to 2. Degree 0 is the mean of the retained samples. | Working |
| `baseline.anchored_butterworth` | A quadratic anchor. Its residual goes on a regular grid with bounded linear interpolation and through a zero-phase Butterworth filter with Gustafsson edges. The order applies per pass. | Working |
| `baseline.fractional` | `(F - B) / B` with unit `1`. A divisor with `abs(B) <= 1e-12` leaves that sample unavailable. | Working |
| `spectrum.grid` | Starts at the segment's first retained sample. Uses `floor(span / interval + 1e-9) + 1` points at the sampling interval with linear interpolation, and at least 10 points. The unused tail is reported. | Working |
| `spectrum.detrend` | None, the mean, or a least-squares line on the centered, scaled sample index | Working |
| `spectrum.periodogram` | Periodic Hann taper; `scipy.signal.periodogram` with `detrend=False`, one-sided, density scaling; `nfft = max(2048, 2**ceil(log2(n)))` | Working |
| `spectrum.support` | Support duration `(n - 1) × interval`; resolution is its reciprocal | Working |
| `spectrum.bands` | Integrate the piecewise-constant density over the cell around each bin centre, by exact overlap with the band. End cells are extrapolated. | Working |
| `spectrum.peak` | Bins with `low <= f <= high`. Zero power when their sum is at most 1e-30. Flat when every bin is close to the first. Tied when several bins are close to the maximum. Closeness uses `rtol = 1e-12` and `atol = 1e-30`. | Working |
| `spectrum.adaptive` | [Spectrum availability](#spectrum-availability) gives the search range. A peak is near an edge when closer than `half_cells / D`. | Working |
| `spectrum.dpss` | `dpss(n, NW, Kmax=K, sym=False, norm=2)`, then the equal-weight mean of the single-taper density periodograms at the same `nfft` | Deferred |
| `detect.prepare` | [Detector input](#detector-input) | Working for off, fixed and spectrum-guided smoothing of order 2 |
| `detect.guide` | Cutoff `min(multiplier × the segment's adaptive peak, nyquist_fraction × 0.5 / interval)`. A segment without a peak is detected unfiltered and flagged. | Working |
| `detect.percentiles` | `numpy.percentile`, linear method, on the segment's detector input | Working |
| `detect.peak`, `detect.plateau` | [Detectors](#detectors) | Working for peaks and two plateau modes |
| `cycles.values` | Extrema, levels and slopes come from the signal interpolated at the cycle ends plus the interior samples. Slopes are adjacent differences. Crossing interpolation is optional. | Working |
| `timing.edges` | Slope at the adjacent native sample pair ending at `searchsorted(t, crossing, "left")`. Both crossings need finite, nonzero slopes, so a pair that includes an excluded sample supplies none, also beside a bridge. The higher median slope magnitude selects the direction. Rising wins a tie. | Working |
| `samples.summary` | Raw levels and corrected percentiles use all retained native samples. Centered RMS variation and a separate P95–P5 spread use the reference segment. Clock irregularities count steps whose absolute deviation from the window median exceeds the configured tolerance in seconds. | Working |
| `detector.summaries` | [Availability by group](#availability-and-statuses). Only accepted cycles contribute. Censored high and low states contribute to occupancy. | Working |
| `agreement` | [Timing and agreement](#timing-and-agreement) | Working |

## Sampling interval, windows and segments

- The sampling interval is inferred on the full recording, never on a window.
  A declared value overrides it. A recording without a single most common
  step needs a declared interval, so every observation has one.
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
- `"when_excluded"` splits only when the observation has excluded samples, as
  the prototype does.
- A piece with too few samples for its method has no baseline. The other
  pieces still give measurements.
- The anchored Butterworth fit needs at least `max(5, 2 × order + 1)`
  retained samples and as many grid points. Its filter must have stable
  poles. Its single-pass gains at zero frequency and at the cutoff must match 1
  and $1/\sqrt{2}$ within a relative error of $10^{-6}$. Otherwise the fit is
  unavailable. The result reports the grid interval, the point count and the
  unused tail.
- Corrected values are `NaN` at missing, excluded, unfitted and zero-divisor
  samples. The result counts the unfitted and zero-divisor samples.

## Spectrum

Spectra use the reference segment's corrected signal before any detector
smoothing.

### Spectrum availability

| Branch | Available when | Unavailable statuses | Qualifications |
| --- | --- | --- | --- |
| Regular grid | At least 10 retained samples, a positive span, no gap above the limit and at least 10 grid points | `TOO_FEW_SAMPLES`, `GAP_EXCEEDS_LIMIT` | Filled count and unused tail |
| Fixed band power, per band | The spectrum is available. The upper edge is at most the Nyquist frequency and at most the target's upper edge. The support duration times the lower edge reaches `minimum_cycles`. | `BAND_EXCEEDS_NYQUIST`, `INSUFFICIENT_DURATION` | Support tier: cycles at the lower edge. Samples per cycle at the upper edge are reported only. |
| Fixed-band peak | The band power is available, the band holds bins, and its maximum is nonzero, not flat and unique | `NO_FREQUENCIES_IN_BAND`, `ZERO_POWER`, `FLAT_SPECTRUM`, `TIED_MAXIMUM` | |
| Adaptive peak | The search range `[max(target.low, minimum_cycles / D), min(target.high, 1 / (minimum_samples_per_cycle × interval))]` is not empty, holds bins, and its maximum is nonzero, not flat and unique | `EMPTY_SEARCH_RANGE`, `NO_FREQUENCIES_IN_BAND`, `ZERO_POWER`, `FLAT_SPECTRUM`, `TIED_MAXIMUM` | Near an edge |
| Relative primary power | The primary band is available, and the denominator `[primary.low, target.high]` is supported and positive | `INSUFFICIENT_DURATION`, `BAND_EXCEEDS_NYQUIST`, `ZERO_DENOMINATOR`, `NOT_APPLICABLE` | |

`D` is the smallest of the reference segment's native duration, the spectral
support duration and the regularized duration. A missing target falls back to
zero and the Nyquist frequency. The samples-per-cycle limit applies only to
the adaptive search, never to fixed-band power.

The absolute peak tolerance is in density per cycle/min. Its equivalent in density per hertz is 6e-29. A scaled-down sine can fall below it. The [seeded noise control](../../tests/numerics/test_spectrum.py) yields a unique peak and changes the complete-cycle count under guided smoothing.
Fixed bands report unsupported, bare, limited or strong duration support. The default lower boundaries are 2, 3 and 5 cycles.
An adaptive peak without a frequency has no edge flag. A fixed-band peak inherits the reason its band power is unavailable.

**Padding is part of the contract.** Take a 300-sample sine at 0.26667
cycles/min, sampled every 0.1 min. The padded estimate peaks at 0.2685546875
cycles/min, and an unpadded periodogram peaks at 0.2666666667 cycles/min.
Version 1 reports the padded value.

**Named bands**. The prototype derives its four fixed bands from a target
range and a primary range, with `target.low < primary.low < primary.high <
target.high`. The slow band is `[target.low, primary.low]` and the fast band
is `[primary.high, target.high]`. OscarKit settings hold a target range and a
list of named fixed bands, so another project can name its own. A preset can
express the prototype's four bands exactly.

## Detector input

- Smoothing acts only on the detector input. Spectra always use the
  unsmoothed corrected signal.
- **Fixed** (`detect.prepare`). Each measured segment gets a grid
  `linspace(t0, tN, round((tN - t0) / interval) + 1)`. The filter is
  `butter(order, cutoff, fs=1/step, output="sos")`. It runs through
  `sosfiltfilt` on `x - x[0]` with SciPy's default pad length, and `x[0]` is
  added back. Linear interpolation maps the result to native times. The
  segment has no detector input, and its counts are unavailable, if any of
  these holds:
  - its grid has at most pad length + 1 points;
  - the cutoff is at or above the grid's Nyquist frequency;
  - the output is not finite.

  Other segments still give measurements.
- **Spectrum-guided** is an explicit option and never a default. Each
  measured segment's own adaptive spectral peak sets its cutoff
  (`detect.guide`). Under `longest_segment`, that segment is the reference
  segment. A segment without a supported peak is detected unfiltered and
  flagged.
- Range percentiles, the minimum range and crossing interpolation are one
  setting read by both detectors. The prototype stored them for each
  detector. Converting its settings requires the two copies to agree.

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
`trough level + span_level × amplitude`. It is unavailable when it reaches
either end of the cycle.

**Plateau detector** (`detect.plateau`). Thresholds are resolved for each
segment.

| Mode | Up threshold | Down threshold | Valid settings | Port |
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
  that gives the reason, as in the prototype. The break then stays visible in
  the timing table.
- Pooled timing combines slopes and intervals over the measured segments, as
  the prototype's primary timing does. Under `longest_segment`, the pooled
  result, the only segment and the reference segment coincide. Timing for
  segments other than the reference is new in OscarKit.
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
| Weighted `up_to_down_fraction` | Sum of `up_to_down_s` over the sum of cycle durations | 1 cycle with that duration | `NO_CROSSINGS` |
| Slopes | Means of the maximum and minimum slopes | 1 complete cycle | `NO_COMPLETE_CYCLES` |
| Occupancy (plateau) | High-state occupancy, known duration | Known high plus low time above zero | `NO_STATE_SUPPORT` |
| Occupancy bounds (plateau) | Lower, upper, unknown duration | Analyzed duration above zero | `NO_SAMPLES` |
| High and low widths (plateau) | Mean and count, each separately | 1 complete state of that kind | `NO_COMPLETE_STATES` |
| Timing | Interval count, longest run, mean interval | 1 interval | `NO_CROSSINGS`, `TOO_FEW_INTERVALS` |
| Timing spread | SD, CV | 2 intervals | `TOO_FEW_INTERVALS` |

Peak results report the plateau-only groups as `NOT_APPLICABLE`. The SD is
the sample standard deviation.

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
| `ZERO_DENOMINATOR` | signal | A zero relative-power denominator, or a near-zero divisor in fractional change |
| `CROSSES_EXCLUSION`, `SEPARATE_CYCLE_RUNS` | signal | A cycle or interval overlaps an excluded span, or a break separates its landmarks. |
| `FILTER_UNSUPPORTED`, `FIT_FAILED`, `NUMERICAL_LIMIT` | method | The filter or baseline cannot run on this observation, or a grid or result exceeds what the method can represent |
| `NOT_APPLICABLE`, `NOT_REQUESTED`, `UPSTREAM_UNAVAILABLE` | method | Not meaningful here, not requested, or an earlier step unavailable |
| `EXCLUDED` | curation | Excluded by a curated decision; the inventory holds the reasons |
| `ERROR` | execution | Unexpected exception during a batch |

[Status](../../src/oscarkit/results.py) gives each code a stable snake_case
value and a description. Filter and grid failures can add detail about the
specific calculation. The following mapping also applies to comparisons
with the prototype and MATLAB.

| Earlier status | New status |
| --- | --- |
| Prototype `no_finite_samples`, `no_finite_segment`; MATLAB `emptySegment`; OscarKit `no_samples` | `NO_SAMPLES` |
| `insufficient_samples`, `insufficient_finite_points`, `insufficient_regularized_points`; MATLAB `tooFewSamples`; OscarKit `too_few_samples`, `too_few_grid_samples` | `TOO_FEW_SAMPLES` |
| `unknown_sampling_interval`, `invalid_or_nonunique_recording_modal_interval` | None. The recording needs a declared interval before it imports. |
| `observed_gap_exceeds_interpolation_limit`; OscarKit `gap_exceeds_limit` | `GAP_EXCEEDS_LIMIT` |
| `fewer_than_exploratory_minimum_cycles_at_fixed_lower_edge`, `insufficient_finite_duration`; OscarKit `insufficient_duration` | `INSUFFICIENT_DURATION` |
| `band_exceeds_quantitative_or_nyquist_limit`; OscarKit `band_exceeds_nyquist` | `BAND_EXCEEDS_NYQUIST` |
| `unsupported_band` (adaptive search) | `EMPTY_SEARCH_RANGE` |
| `no_bin_centers_in_fixed_search_band`; MATLAB `noFrequenciesInBand` | `NO_FREQUENCIES_IN_BAND` |
| `flat_search_band_spectrum`, `flat_spectrum`; MATLAB `flatSignal` | `FLAT_SPECTRUM` |
| `zero_or_near_zero_search_band_power`, `zero_or_unavailable_power` | `ZERO_POWER`, or `NO_FREQUENCIES_IN_BAND` for an adaptive range that holds no bin |
| `tied_search_band_maximum`, `tied_peak` | `TIED_MAXIMUM` |
| `below_minimum_amplitude`; MATLAB `lowAmplitude`; OscarKit `below_minimum_range` | `BELOW_MINIMUM_RANGE` |
| `no_complete_cycles`; MATLAB `tooFewPeriods`, `thresholdNotCrossed` | `NO_COMPLETE_CYCLES` |
| `insufficient_landmark_intervals`, `no_supported_crossing_slopes`; OscarKit `too_few_intervals`, `no_crossings` | `TOO_FEW_INTERVALS`, `NO_CROSSINGS` |
| `active_duration_unavailable` | `NO_CROSSINGS` |
| Timing row `available`, `separate_cycle_runs`, `unavailable_landmark` | `OK`, `SEPARATE_CYCLE_RUNS` (or `CROSSES_EXCLUSION` for an excluded span), `NO_CROSSINGS` |
| Detector segment `ok` | `OK` with accepted cycles, otherwise `NO_COMPLETE_CYCLES`. Events, states and counts remain available. |
| `no_state_support` | `NO_STATE_SUPPORT` |
| `zero_relative_power_denominator`; OscarKit `zero_denominator` | `ZERO_DENOMINATOR` |
| `filter_cutoff_above_nyquist`, `insufficient_filter_support`, `nonfinite_filter_output`; OscarKit `cutoff_at_or_above_nyquist`, `filter_unsupported` | `FILTER_UNSUPPORTED` |
| OscarKit `fit_failed` | `FIT_FAILED` |
| OscarKit `grid_unsupported`, `numerical_overflow`, or `filter_unsupported` for an unrepresentable grid | `NUMERICAL_LIMIT` |
| OscarKit `excluded`, `all_excluded` | `EXCLUDED` for a curated decision; `ALL_EXCLUDED` when sample exclusions cover the window |
| OscarKit `upstream_unavailable` | `UPSTREAM_UNAVAILABLE` |
| `no_spectral_guide` | Detector-input flag: unfiltered, no guide |
| Prototype support labels `selected_longest_continuous`, `observed_segments_with_explicit_exclusions` | `OK` for the support, with the policy and the excluded-sample count in their own fields |
| Prototype preparation labels `unfiltered`, `fixed_lowpass`, `spectrum_guided`, `per_segment_spectral_guides` | The smoothing applied to each segment: `off`, `fixed` or `spectrum_guided`, the values of the setting |
| `partial` | The peak status describes the measured segments. `n_unanalyzed_segments` counts selected segments omitted when a measurement is available. A usable baseline reports `OK` with counts of unfitted and zero-divisor samples. |
| `ok`, `success`, `eligible_*`, `measured_*`, `unique_peak` | `OK` |

## Intended differences from the prototype

Each row has a manufactured case that shows the reason. A row can also
correct an error found in the prototype; the study is then told, because its
results may change.

| Behavior | Prototype | Version 1 |
| --- | --- | --- |
| Units | Minutes and cycles per minute | Seconds and hertz, normalized in comparisons |
| Unavailable scalars | `NaN`, sometimes `False` for agreement | `None`; empty table cells as before |
| Degree-zero subtraction on a constant trace | The constant polynomial fit can leave roundoff. The captured 4-unit trace has a residual of one floating-point spacing at 4. | Subtracting the arithmetic mean gives exactly zero on this trace. Both absolute thresholds still give the same high state. [Constant capture](../../tests/reference/test_detector_records.py) |
| Peak duration outside the span | The cycle duration minus its span is labelled silent duration. | `outside_span_s` reproduces that value. `down_to_up_s` measures to the next rise. [Unequal pulses](../../tests/numerics/test_detectors.py) give 1 s and 3 s respectively. |
| Detector record coordinates and states | Sample indices within the window, active and silent states, and an initial unknown state on the peak segment | Native recording indices, high and low states, and an initial state only on plateau segments. [Record comparison](../../tests/reference/test_detector_records.py) |
| Near-zero fractional divisor | An exception for the observation | `NaN` samples, `ZERO_DENOMINATOR` and a count |
| Baseline fit cannot run because of a gap or too little support | An exception | `FIT_FAILED` or `GAP_EXCEEDS_LIMIT`; later steps report `UPSTREAM_UNAVAILABLE` |
| Fixed detector cutoff at or above the Nyquist frequency | An exception | `FILTER_UNSUPPORTED` on the detector branch only |
| Cycles crossing an excluded span | Dropped and counted | Kept with `CROSSES_EXCLUSION` and left out of summaries, which stay identical |
| Missing readout column for an included ROI | Export fails part-way | Reported before computing; export still blocked |
| Odd trailing sample; mark at time zero | Sample removed; mark dropped | Both kept and reported |
| Initial windows | Inclusive bounds can share a sample at a transition. Nearby marks can be grouped. | A mark at 70 s on a 10, 40, 70, 100, 130 s clock gives windows of 10–40 s and 70–130 s. Distinct marks stay separate. [Window checks](../../tests/contracts/test_project.py) |
| Edited windows | Ordinary boundary edits stop at a commanded mark. | The inspector [records a crossing](architecture.md#data-model) when the user moves an edge across a mark. In the [marked workbook](../../tests/desktop/test_inspector.py), extending W2 through 216 s moves the start of W3 to 222 s in the same edit. |
| Ambiguous workbook row with only its first signal cell populated | A numeric value in the mark position can be read as a label | The row is kept and its role resolved when both readings fit the layout |
| Small ROI without a resolved parent | An overlap rule can leave it beside larger ROIs | Hold [flagged ROIs](../../docs/import.md#check-roi-parents) out of project feature tables. A [manufactured case](../../tests/integration/test_project_export.py) checks both readouts and windows of a small box outside all larger boxes. |
| A text mark and a time-only row on the same clock tick | The row convention can depend on the acquisition layout. | Only a sample establishes coincidence. With a text mark and a single blank measurement at 1 s, [both source rows survive](../../tests/contracts/test_readers.py). |
| Declared sampling interval | The prototype infers an interval from the full time axis. | A declared interval overrides inference. [Steps of 2 and 4 s](../../tests/contracts/test_readers.py) have no most common step, so that recording imports only with a declared interval. A declared 2.5 s survives reopening and re-import. |
| Clock reset | A mark whose text contains "clock reset" resets the clock, and the rows before it are dropped. A note such as "No clock reset" also drops them. | The time column decides. A fall to within 1.5 median steps of zero restarts the clock, and a restart row without values records the reset. A note stays a mark, and any other fall is an error. [Reader check](../../tests/contracts/test_readers.py). The original files of the prototype's private comparison set give the same samples, marks and resets. |
| Adaptive range without bin centers | Zero or unavailable power | `NO_FREQUENCIES_IN_BAND`, as for a fixed band. A [0.09998–0.1 Hz range](../../tests/numerics/test_spectrum.py) around a 0.1 Hz sine holds power but no bin. |
| Project exports | The prototype uses a study feature table and combined detector record tables. | Version-one tables use seconds, hertz and landmark names. They retain rejected cycles with their status, keep plateau states and supplementary extrema in separate tables, and carry the observation key, declared metadata and settings identity. Excluded observations keep their reasons and have empty measurements. [Export checks](../../tests/integration/test_project_export.py) |
| Project decisions and after-gap rules | The prototype stores recovery counts in its analysis configuration and curates recording folders. | OscarKit saves counts, readout and ROI scope, gap threshold and reason with each recording. On a [2-to-7 s gap](../../tests/contracts/test_project.py), a two-sample rule still excludes the sample at 8 s after moving the window start. Curation stays outside the numerical observation. |
| Saved settings | The prototype reads its own project configuration. | TOML resolves each readout with shared sampling and support. Notes and labels do not change the settings identity. The [two-readout check](../../tests/contracts/test_settings.py) gives subtraction and fractional change from the same trace. |
| Detector-input fields | Stored per detector | One shared field; conversion requires the two copies to agree |
| Timing for segments other than the reference | Not reported | Reported |
| Tied crossing slopes on different time units | Rounding the second marks 1 through 8 to minutes gives the falling edges of an alternating 0-to-4 signal a slightly larger median slope magnitude. | The native second clock gives exactly 4 signal units/s in both directions. Both detectors choose rising and measure a 2 s interval. [Clock and slope test](../../tests/numerics/test_detectors.py) |
| Status names and partial results | Mixed vocabularies | The `Status` enum above. A flat segment and an isolated sample give zero events and [one unanalyzed segment](../../tests/integration/test_starter.py). An [unrepresentable grid](../../tests/numerics/test_spectrum.py) reports `NUMERICAL_LIMIT`. |
| Plateau bounds when a segment cannot be filtered | Time in an omitted segment can enter the occupancy bounds as unknown. | Bounds describe analyzed duration. A [64 s high segment](../../tests/numerics/test_summaries.py) with a separate unsupported 3 s segment has both bounds equal to one. |
| Clock diagnostics on one sample | Zero irregular steps and an insufficient-time status. | The count is unavailable because there is no median step. [Single-sample check](../../tests/numerics/test_summaries.py) |
| Harmonic outside the agreement tolerance | Reports the nearest harmonic even when agreement is false. | Keep the error of every tested harmonic. The matched harmonic is available only within tolerance. A [manufactured peak one resolution cell away](../../tests/numerics/test_summaries.py) exceeds the default half-cell tolerance. |
| Frequency inside the adaptive range | A missing period or search range gives false. | The qualification is unavailable until both exist. A single pulse supplies no such frequency. |
| Adaptive lower edge at a frequency bin | Subtraction on the minute clock can shorten an exact two-cycle span and exclude its first eligible bin. | On [65 samples at 6 s intervals](../../tests/numerics/test_spectrum.py), the 384 s span admits bin 64 at 1/192 Hz. The minute clock selects bin 65. A guided filter then changes its cutoff and the event records computed from its input. |
| Segment count under longest-segment support with exclusions | The exclusion path counts segments after selection. | Count all available segments in the window. For [25 samples with one central exclusion](../../tests/numerics/test_spectrum.py), the window has two segments and the detector measures the earlier one. |
| Spectral availability details | A missing peak has a false edge flag. A fixed peak can have a generic unsupported-band status. | The edge flag is unavailable with its peak. A fixed peak carries its band’s specific reason. [Manufactured captures](../../tests/reference/test_detector_records.py) |
| Support label | `observed_segments_with_explicit_exclusions` for any support with several segments, even with no excluded sample | The support status, with the policy and the excluded-sample count as separate fields |
| Preparation label | `per_segment_spectral_guides` for any preparation with several segments, even with smoothing off | The smoothing applied to each segment |
| Relative primary power column | `primary_fraction_of_0p2_2_cpm`, named for 0.2–2 cycles/min whatever the configured bands | Relative primary power, with its denominator band in the data dictionary and the manifest. Values are unchanged. |

Exported crossing intervals identify their scope. Each segment chooses its own
direction. Pooled timing chooses a direction from all contributing slopes and
records the reason when a pair spans separated runs. The
[manufactured two-segment export](../../tests/integration/test_project_export.py)
contains three measured pooled intervals and a gap with an unavailable duration.
The manifest gives explicit sample exclusions as half-open native index ranges,
including for a curated-out observation with recorded samples.

## Comparison normalization and tolerances

| Prototype quantity | Normalization to version 1 units |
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

A mismatch in an exact field fails unless an expected-difference test
documents it.

## Invariants for property tests

These properties verify the implementation against its definitions,
independently of the prototype. The first four run as property tests on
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
