# Vocabulary proposal

Purpose: propose one term for each concept in code, exports, settings and guides, with alternatives and a recommendation for the user to resolve.
Read when: naming a type, field, export column, setting or control, or resolving one of its decisions.
Update when: the user resolves a decision; then apply it everywhere in one change and move the result into the glossary.

OscAr inherits terms from three sources: the frozen MATLAB toolbox, the
archived MATLAB redesign (`new-gui`) and the Python prototype. They use some
words for different things. This proposal gives the best options for each
concept and recommends one. The user decides.

Until a decision is resolved, keep the current names and add no new
synonyms. Apply resolved names to code, export columns, settings files,
guides and the [glossary](../../docs/glossary.md) in one change, before the
next method lands. The [delivery order](../project.md#delivery-order) places
that change.

## Conflicts found

| Word | Meanings in use |
| --- | --- |
| segment | `new-gui`: a curated protocol interval. Prototype and OscAr code: an uninterrupted run of usable samples inside a window. |
| window | OscAr and prototype: a curated interval. Spectral analysis: the taper function, as in "Hann window". |
| cadence | OscAr code: the sampling interval (`cadence_s`). OscAr guides and prototype: the spacing of cycle landmarks ("supported cadence"). |
| period | Frozen MATLAB: one cycle's trough-to-trough length. Prototype and OscAr: also the mean interval between same-direction crossings. OscAr exports both (`cycle_period_mean_s`, `timing_period_mean_s`). |
| amplitude | Frozen MATLAB and prototype columns: peak minus mean of the bounding troughs (`amp`, `amplitude_mean`). Prototype: also percentile spread (`amplitude_p95_p5`). Signal convention: half the peak-to-peak range of a sine. |
| height | OscAr: peak minus mean of the bounding troughs, so twice a sine's amplitude. |
| baseline | Frozen MATLAB: a cycle's mean trough level. `new-gui` and OscAr settings: the slow reference curve. |
| trend | OscAr code and prototype notes: the same slow reference curve. |
| stretch, block | OscAr guides and private support code: the uninterrupted run that code and exports call a segment. |
| active fraction | Prototype: the half-height span of a peak cycle. Frozen MATLAB `pf`: plateau fraction. |

## Decisions

### 1. The curated interval selected for measurement

| Option | Consequence |
| --- | --- |
| **window** | Matches current OscAr code, saved `windows.csv`, export key `window_id`, the **Add window…** control and the prototype. Needs "taper" for the spectral function (decision 13). |
| segment | Matches `new-gui`. Forces a new word for the uninterrupted run and renames saved files and exports. |
| epoch | Common in electrophysiology, where it often implies fixed-length pieces. |

**Recommendation: window.** It already identifies saved decisions and
exported observations, and it describes a view selected on a time axis.

### 2. An uninterrupted run of usable samples inside a window

Each detector and the spectrum analyze one at a time. A missing sample or
a step longer than the gap limit ends it. A bridged sample exclusion does not.

| Option | Consequence |
| --- | --- |
| **segment** | Matches current code (`PeakSegment`, `support_segments`), exports and the prototype. Clashes with `new-gui` only. |
| run | Short and unambiguous. Needed anyway for decision 3. |
| piece | Plain, but unusual in signal processing. |

**Recommendation: segment**, if decision 1 is "window". Retire "stretch"
and "block". If decision 1 is "segment", use "run" here.

### 3. Contiguous native samples inside a bridged segment

**Recommendation: run** (internal and in exports). It replaces
`observed_slices`. A segment without a bridge has one run.

### 4. Time between consecutive samples

**Recommendation:** `sampling_interval_s` for the inferred or declared
interval. `sampling_frequency_hz` is its reciprocal, and the Nyquist
frequency is half of that. Retire "cadence" everywhere. Alternative:
`sampling_rate_hz`, which is equally standard; choose one.

### 5. The slow reference curve and the step that uses it

| Option | Curve | Step | Outputs |
| --- | --- | --- | --- |
| **baseline** | baseline (scalar or slowly varying) | baseline correction | baseline-subtracted signal; fractional change |
| trend | trend | detrending | detrended signal; fractional change |

**Recommendation: baseline.** Researchers already write F0 and ΔF/F0 for
it. One word replaces two. Define it as a scalar or slowly varying curve
fitted to retained samples. Use "trough level" for a cycle's mean bounding
minimum (decision 7). Code renames would include `fit_trend` →
`fit_baseline`, `PolynomialTrend` → `PolynomialBaseline` and
`BaselineResult.trend` → `BaselineResult.baseline`.

### 6. The fractional output

| Option | Consequence |
| --- | --- |
| **fractional change** | (signal − baseline) / baseline, unit 1. Plain and familiar. |
| fractional residual | `new-gui` term. "Residual" suggests model error. |
| ΔF/F0 | Familiar for intensities, but wrong for a ratio readout. |

**Recommendation: fractional change**, with setting value `fractional`.

### 7. The size of one detected cycle

The value is the cycle's maximum minus the mean of its two bounding minima.
For a sine of amplitude A it equals 2A.

| Option | Consequence |
| --- | --- |
| **peak-to-trough amplitude** (`peak_to_trough`) | States what is subtracted. Agrees with the signal convention "peak-to-peak amplitude" = 2A. Same values as the prototype. |
| height | Current OscAr word. It does not say what the reference level is. |
| amplitude, as half the peak-to-trough value | Agrees with a sine's amplitude. Every value differs by a factor of 2 from the prototype and the frozen toolbox. |

**Recommendation: peak-to-trough amplitude.** Reserve bare "amplitude"
for a sinusoid's amplitude, if a fitted or spectral amplitude is ever
reported. Call the reference level the "trough level".

### 8. The size of the corrected signal over a window or segment

**Recommendation:** "spread" for a percentile range, always with its
percentiles (`spread_p95_p5`). "Range" for maximum minus minimum.
"Root-mean-square (RMS) variation" for the centered RMS. Never "amplitude".

### 9. Timing — needs discussion

Three timing quantities exist now:

| Quantity | Definition | Current names |
| --- | --- | --- |
| Cycle duration | One cycle's length: trough to trough (peak), up to up (plateau) | OscAr `period_s`, `cycle_period_mean_s`; frozen MATLAB `period` |
| Landmark interval | The time between the same landmark, a rising or falling crossing, in adjacent cycles | OscAr `TimingInterval`, `timing_period_mean_s`; prototype "cadence" |
| Spectral peak | The frequency of the spectral maximum in the search range, and its reciprocal | prototype `psd_peak_frequency`, `spectral_period` |

A detector sees one timescale. Its detector input and thresholds set that
timescale. A waveform with fast events on a slow plateau has two
timescales. Measuring both needs two detector settings, each producing its
own timing. Names such as "burst" and "spike" are interpretations, not
measurements.

| Option | Consequence |
| --- | --- |
| **A. "period" for any repeat-time estimate, always qualified by its source** | "Event period" is the mean landmark interval. "Spectral period" is the reciprocal of the spectral peak frequency. "Cycle duration" and "landmark interval" name the single values. "Period support" replaces "supported cadence". |
| B. "interval" for detector timing; "period" only for the spectrum | Avoids implying periodicity from detected events. Unusual for researchers who think in periods. |
| C. "period" for cycle duration, as in the frozen toolbox | Matches MATLAB. Leaves the crossing-based estimate, which the prototype uses for timing, without a natural name. |

**Recommendation: A**, pending discussion. Questions for that discussion:

1. Should cycle duration and event period both be exported? The prototype
   reports both, and they differ when cycles are irregular.
2. Should "frequency" columns accompany each period, or only the spectrum's?
3. When a second timescale is requested, should it be a named settings set
   (for example "slow" and "fast", chosen by the researcher) measured
   separately, or a nested detector?

### 10. How much of a cycle is spent high

| Option | Peak cycle | Plateau |
| --- | --- | --- |
| **A. descriptive names** | span fraction: first rising to last falling crossing at the span level, divided by cycle duration | high-state occupancy: high time / known high-plus-low time; cycle high fraction for complete cycles |
| B. active fraction, qualified by detector | active fraction (peak) | active fraction (plateau) |
| C. duty cycle | duty cycle | duty cycle |

**Recommendation: A.** "Active" suggests electrical activity, and "duty
cycle" suggests a square wave. Rename the setting `active_level` to
`span_level`. Report "span duration" for peaks and "high duration" and
"low duration" for plateaus.

### 11. Detector outputs

**Recommendation:**

- **event**: any point a detector reports. Kinds are `maximum`, `minimum`,
  `up` and `down`, keeping the MATLAB lineage for crossings and plateau
  transitions.
- **landmark**: the event kind that times cycles, the selected crossing
  direction. This narrows the current glossary, which uses it for any event.
- **peak** and **trough**: a cycle's maximum and its bounding minima.
- **confirmation time** and **censored** keep their current meanings.
- Report counts by kind (`n_maxima`, `n_cycles`, `n_crossings`) rather
  than one count of all events.

### 12. Data and identity

**Recommendation:** keep **recording**, **channel** (a source column),
**readout** (the signal analyzed for each ROI), **observation** (recording,
window, ROI and readout) and **trace** (one ROI's readout over the full
recording, as drawn). Use **ROI** in guides as in code, and avoid bare
"region".

### 13. Spectral terms

**Recommendation:** "taper" for the weighting function (Hann taper, DPSS
tapers), so "window" keeps one meaning. Keep "power spectral density
(PSD)", "band power", "spectral peak", "resolution" and "reference
segment", the longest segment, which supplies the spectrum and the
event–spectrum comparison.

### 14. Exclusions and missing data

**Recommendation:**

- **exclusion**: a curated decision that removes an ROI in a window, a
  window, an ROI or a recording, with one reason.
- **sample exclusion**: a curated time span of samples removed for named
  readouts and ROIs, with one reason.
- **bridge**: interpolation across a short sample exclusion, used only
  inside regular-grid steps.
- **excluded span**: the span from the retained sample before a sample
  exclusion to the one after it. It replaces the code name `Footprint`.
- **missing sample**: a recorded time without a value.
- **gap**: a step between samples longer than the gap limit.
- Retire "repair" and "recovery". They describe why an exclusion was made.

### 15. Settings and availability

**Recommendation:**

- **settings**: the saved scientific choices.
- **preset**: a named, shipped settings file.
- Retire "recipe".
- **status**: why a value is or is not available.
- **support flag**: a qualification that describes a value without removing
  it, such as period support.

## Naming rules that already hold

Times end in `_s` and frequencies in `_hz`. Counts start with `n_`.
Fractions have unit 1 and no suffix. Functions are verbs and types are
nouns. [API conventions](api.md#12-public-api-surface-and-stability)
