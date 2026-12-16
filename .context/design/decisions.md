# Decision register

Purpose: list the open design, vocabulary and scope choices with their options and a working direction, the resolved vocabulary that R1 applies, and the lab feedback that could change the design.
Read when: before a slice that a listed decision affects, when naming anything, or when resolving a decision.
Update when: the user resolves, reverses or defers a decision; move the result into the architecture, the method contract or the glossary, and delete the entry.

The user resolved the vocabulary below. It applies in slice R1. Each open
choice has a due point and a working direction, so work can continue until
the decision is due. The user decides each one.

## Vocabulary for R1

R1 applies these names in one change to code, settings, export columns, guides,
inspector labels and the [glossary](../../docs/glossary.md).
[AGENTS.md](../../AGENTS.md) holds the rule for code and guides until then.
The glossary will list each synonym so readers of earlier work can translate.

| Concept | Term | Synonyms to document; words retired | Name in code now |
| --- | --- | --- | --- |
| Curated interval of one recording, shared by its ROIs | window | MATLAB OscAr called this a "segment" | `Window` |
| Uninterrupted part of a window, ended by a missing sample, a gap or an unbridged exclusion | segment | "stretch" and "block" retired | `PeakSegment`, `observed_blocks` |
| Contiguous native samples inside a bridged segment | run | | `observed_slices` |
| Time between consecutive samples | sampling interval, `sampling_interval_s`; sampling frequency is its reciprocal | "cadence" retired in every sense | `cadence_s`, `infer_cadence` |
| Fitted slow curve, and the step that uses it | baseline; baseline correction | "trend" retired. Never use "baseline" for a period of time; use the window's condition. | `fit_trend`, `PolynomialTrend`, `BaselineResult.trend` |
| `(F − B) / B` | fractional change; setting value `fractional`; unit `1` | ΔF/F0, for intensities | `fractional` |
| A cycle's maximum minus the mean of its two bounding minima | amplitude (peak-to-trough). A sine of amplitude A, in the signal-processing sense, gives 2A. | "height" retired | `height`, `height_mean` |
| The mean of a cycle's two bounding minima | trough level | MATLAB's "baseline" in this sense retired | `low` inside `_cycles` |
| Percentile range of the corrected signal | spread, always with its percentiles (`spread_p95_p5`); range for maximum minus minimum; root-mean-square (RMS) variation for the centered RMS | never "amplitude" | not built |
| Peak cycle: the time from the first rising to the last falling crossing of the span level, over the cycle duration | span fraction; span level; span duration | "active fraction" and "active duration": synonyms from earlier OscAr work and the prototype | `active_level`, `span_fraction`, `half_height_span_fraction` |
| Plateau: high time over known high-plus-low time | high-state occupancy; cycle high fraction for complete cycles; high and low durations | "plateau fraction": synonym from earlier OscAr work. "Duty cycle" retired, because it implies a square wave. | not built |
| Any point a detector reports | event, of kind maximum, minimum, up or down | | `PeakEvent` |
| The event kind that times cycles | landmark | | `landmark` |
| A cycle's maximum and its bounding minima | peak, trough | | |
| Detector output | segment, event, cycle, state and timing-interval records, shared by both detectors | | `Peak*` types |
| Identity | recording, channel, readout, observation, trace, ROI | bare "region" retired in the inspector | "Region and channel" and "Exclude region…" labels |
| Spectral weighting function | taper, such as the Hann taper or DPSS tapers | never "window" | |
| The longest segment, which supplies the spectrum and agreement | reference segment | | `reference_segment`; `PeakResult.sample_slice` holds its range |
| Time span from the retained sample before an excluded run to the one after it | excluded span | "footprint", "repair" and "recovery" retired | `Footprint` |
| Interpolation across a short exclusion, inside regular-grid steps only | bridge | processing bridge | `bridge_max_s` |
| Saved scientific choices | settings; a shipped, named settings file is a preset | "recipe" retired | |
| Why a value is or is not available | status; a qualification that keeps the value is a support flag | | free strings |
| A folder written from results | export | "snapshot" until named, membership-checked exports exist; "run folder" retired | `run-…` folders |

Timing names wait for the [timing decision](#timing). Until then, "period"
means the mean interval between matching landmarks in adjacent complete
cycles, and "period support" replaces "supported cadence".

## Open decisions

### Timing

**Due:** R1, while the event detectors are generalized.

The prototype reports two event-based timing quantities for each detector.
Its primary one is the mean interval between the same crossing in adjacent
complete cycles. It also reports the mean trough-to-trough cycle duration.
OscarKit exports both now, as `timing_period_mean_s` and `cycle_period_mean_s`.
They differ in support and precision. One complete cycle has a duration but no
interval. Crossings are interpolated on steep edges, so they locate time
better than extrema do.

**Working direction:** report one period per detector, the mean landmark
interval. The landmark is a setting, and its default is the prototype's choice
of the steeper crossing. Each cycle record keeps its duration, and the mean
cycle duration follows from the cycle table. The spectral quantity is the
spectral period. If the reproduction check needs the mean cycle duration as a
feature column, derive it from the cycle records. The user decides after
seeing the generalized detector interface.

### Sensitivity evidence after the core

**Due:** when R6 lands. The user chose to finish the core first.

The prototype adds three kinds of evidence about how robust a measurement is.
All three appear in its feature table.

- **A DPSS spectrum:** a second spectral estimate on the same samples.
- **Settings sweeps:** the detectors rerun on the same prepared signal over a
  small grid of thresholds, such as peak reversal from 0.15 to 0.45, and
  plateau level and width. The sweep reports the range of each measurement and
  the share of settings that give a value.
- **Waveform recurrence:** how similar the shapes of successive cycles are.

**Working direction:** sweeps help a researcher judge how much a value
depends on a threshold, so they are the strongest candidate for 1.0. Port
recurrence only if the prototype's adoption needs it.

### Package name

`oscarkit` is provisional. The user confirms it right before the first public
push and makes the push. Do not call the desktop application "OSCAR": a Qt
application of that name analyzes sleep-therapy time series.

### Inspector time unit

**Due:** D1.

**Working direction:** display times in the source file's unit by default,
which is minutes for MetaFluor, and let the researcher switch to seconds.
Files and exports stay in seconds. Event details show the source row, so a
value can be found in the original file. Confirm in a lab session.

### Questions with a later trigger

| When | What to settle | Evidence to bring |
| --- | --- | --- |
| First proposed correction or bridge preset | Recommend subtraction for differences in ratio units, or fractional change for relative intensity, when that matches the stated question. The researcher chooses. | Show both results on the same trace. For a proposed bridge width, measure the clean cycles on both sides and reject the cycle that crosses the excluded span. Keep bridges off unless selected. |
| When spectrum-guided smoothing is ported (R6) | Reproduce the prototype's cutoff exactly, as an explicit option. Whether to recommend it for new projects stays open. Check invariance to signal units before relying on the prototype's fixed near-zero power tolerance. | The example in the [spectrum guide](../../docs/spectrum.md) keeps its strongest frequency after its amplitude is scaled by $10^{-24}$. A 256-point Gaussian noise control also has a unique maximum (NumPy seed 2026, half-second sampling interval, band 2–10 cycles/min). The cutoff at four times that frequency changes its peak count from 18 to 10. |
| First proposed lab preset | Which question the preset answers. Which size of timing error, missed pulse or extra pulse would change its use. Change the new-project support default only if the extra segments matter for that use. | Compare the candidate with existing settings on known signals and representative recordings. Show the differences in measurements and availability. Keep a reopened project's exact settings. |
| First downstream script or frozen table | Which fields and rule versions that consumer will depend on. A segment number is local to one calculation. The native sample index locates an event on its recording. | Reopen a saved example. Reproduce the observation, units, native indices, settings, values and reasons before promising compatibility. Edit a window to tell a changed result from the saved one. |
| First representative serial batch | Whether measured time or memory warrants caching or parallel work | Compare the batch with repeated single calls, including unavailable results. Profile a typical run and the slowest representative observation before choosing an optimization. |

## Lab feedback that could change the design

A short session with one lab member is most useful once the rebuilt desktop
has its first slice (D1). Some of these questions need no software and can be
asked now.

| Question | What it could change | Influence | When to ask |
| --- | --- | --- | --- |
| Where do lab members keep project folders: a local disk, a network share, OneDrive or similar? Does more than one person open the same project? | The save transaction, the lock and conflict handling, and whether merging is ever needed | High | Before R2b. Also test a save and reopen inside a synced folder on Windows. |
| How are recordings organized: one project per experiment, per study or per person? How many recordings and ROIs? | Project granularity, adding recordings in bulk, the project browser and the performance budgets | Medium | Before R2b |
| Do they need a record of who inspected which observation, and when? | A review record type, export modes, and marking reviews stale when settings change | Medium | First lab session |
| Do they read amplitude, period, segment, censored and support as intended? | Labels and glossary entries before 1.0 fixes the export names | Medium | Session with the rebuilt desktop |
| Which acquisition software and file layouts do other labs use? | Reader priorities | Medium for other labs | Ask collaborators |
| Can they install and start the desktop from the guide, or do they need an installer? | Packaging only | Low for the design | First lab session, on a clean Windows machine; macOS and Linux as machines become available |
| Do they tune thresholds, or keep defaults and presets? | How deep the settings editor goes; which presets to offer | Low | Lab session |
| Do they think in minutes or seconds? | The display default | Low | Lab session |

None of these blocks R1. R2 fixes the saved formats for later projects, so the
first two questions are worth asking before it. A short session before 1.0
can still change names cheaply, because the catalogs hold every label in one
place.
