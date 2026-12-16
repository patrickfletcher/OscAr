# Decision register

Purpose: list the choices that are the user's to make, with options, a recommendation and a due point; the working directions changed to remove work; the settled defaults; the vocabulary; and the questions for a lab session.
Read when: before a slice that a listed decision affects, when naming anything, or when resolving a decision.
Update when: the user resolves, reverses or defers a decision; move the result into the architecture, the method contract or the glossary, and delete the entry.

Five choices need the user. Each depends on preference or on how labs work,
so no option is clearly better. Each has a working direction, and none blocks
the next slice. Three goal questions would sharpen the scope and the order.
Below them are the working directions changed to remove work. Reverse any of
those by saying so.

## Decisions for you

| Decision | Options | Recommendation | Due |
| --- | --- | --- | --- |
| [Inspection tracking](#inspection-tracking) | (a) Notes and reasons only. (b) An "inspected" mark for each ROI in each window, with a date. (c) The prototype's review records: reviewer, time, aspects inspected, concerns with dispositions, and an export that requires review. | (a) for 1.0; add (b) if lab members want to see their progress | Before desktop curation |
| [Sensitivity evidence](#sensitivity-evidence) | (a) None in 1.0; an adopter runs sweeps and recurrence through the step functions. (b) Threshold sweeps in 1.0, shown beside each value. (c) Sweeps, recurrence and the DPSS spectrum. | (a), then (b) once the core is in use | After core summaries |
| [Installation](#installation) | (a) Wheels on PyPI, installed with `uv tool install`. (b) conda-forge. (c) A bundled installer for each platform. | (a); add (c) only if the lab session shows a need | Before the lab session |
| [Feature table in the desktop](#feature-table-in-the-desktop) | (a) None; exports open in Excel. (b) A sortable table of the project's features that opens the trace behind a row. (c) A cohort view with grouping and plots. | (b) | Before desktop settings and spectra |
| [Timing headline](#timing-headline) | (a) One period per detector: the mean landmark interval. (b) Interval and cycle duration as equal peers. (c) Period means the trough-to-trough cycle duration. | (a) | At saved formats |

### Inspection tracking

The prototype records who inspected which observation, when, and which
aspects. Open concerns block a completed review, and one export mode requires
review. That machinery serves a study with formal sign-off. A lab member
curating their own recordings may only need to see which windows they have
looked at. Notes and exclusion reasons already record why. Option (b) adds one
column to the ROI-in-window table and a "next uninspected" command. Option (c)
adds a review table, a concern table, signatures, stale-review rules and an
export mode.

### Sensitivity evidence

A threshold sweep reruns the detectors on one prepared signal over a small grid
of thresholds. It reports how much each value changes and the share of
settings that give a value. Waveform recurrence measures how similar the shapes
of successive cycles are. The DPSS spectrum is a second spectral estimate on
the same samples. The prototype's feature table has all three. With option (a),
1.0 still offers detector preparation separate from detection. An adopter can
then loop over thresholds in a few lines, and the prototype's adoption keeps
its own sweep columns. Option (b) helps a researcher judge in the desktop how
much a value depends on a threshold.

### Installation

`uv tool install "oscarkit[gui]"` puts the `oscarkit-inspect` command on the
path in an isolated environment. By default uv downloads a Python version when
none is found on the system
([uv documentation](https://docs.astral.sh/uv/concepts/python-versions/)).
A researcher installs uv with one command, then OscarKit with a second, and
starts it by typing a command. A bundled installer gives a double-click start
and a menu entry. pyBOAT, a comparable oscillation tool, ships a Windows
installer and a macOS disk image, and its macOS users must bypass an
untrusted-developer warning
([pyBOAT installation](https://github.com/tensionhead/pyBOAT/blob/master/README.md)).
A bundle costs a build for each platform, signing and notarization on macOS,
and a larger download. conda-forge suits labs that already use conda.

### Feature table in the desktop

Explaining any row of the exported feature table is a stated goal of the
desktop. Option (b) puts that table inside the desktop: sort or filter by one
feature, see the unavailable rows with their reasons, and open the trace,
window and settings behind a row. Option (c) adds grouping by condition or
biological unit and plots. It overlaps with the statistics tools that labs
already use.

### Timing headline

The prototype reports two event-based timing quantities for each detector. Its
primary one is the mean interval between the same crossing in adjacent complete
cycles. It also reports the mean trough-to-trough cycle duration. OscarKit
computes both in either case, because reproduction needs both. The decision
fixes which one the export and the desktop call "period". They differ in
support and precision. One complete cycle has a duration but no interval.
Crossings fall on steep edges, so they locate time better than extrema do.
With option (a), the cycle table keeps every duration, and the mean cycle
duration stays a column under its own name.

## Goal questions

| Question | What the answer changes | Working assumption |
| --- | --- | --- |
| When is the collaborator handoff of the study, and what must OscarKit do then? | The order of the desktop slices, and whether sensitivity evidence or inspection tracking must be in 1.0 | The core calculation, the saved formats and desktop curation are enough |
| Which labs beyond this one should 1.0 serve, and which acquisition software do they use? | Which readers and example files 1.0 needs, and which guides | MetaFluor files, plus mapped Excel and CSV tables |
| How large is a typical project? | Loading on demand, and the performance budgets | Up to 50 recordings, tens of ROIs and 20,000 samples per recording |

## Changed working directions

These replace earlier defaults. Each removes work without changing a
measurement.

| Change | Replaces | Reason |
| --- | --- | --- |
| Port by adapting the prototype's source in reviewed commits ([port modes](reproduction.md#how-a-port-is-done)) | Rewriting each method from its described behavior | The values match by construction, and the prototype's tests come with the code |
| Define the saved formats after the core calculation | Settings, project and export contracts before the remaining methods | The formats are designed once, with every setting and column known |
| Project sections for sampling, support, spectrum and agreement, and readout sections for baseline, detector input, peak and plateau | A complete settings block for each readout | No duplicated values to drift apart, and a simpler editor. The prototype uses this split. |
| Inclusion and notes as columns of the recording, window, ROI and ROI-in-window tables | Separate exclusion and note tables | Each decision sits beside what it describes. The prototype uses these tables, so its conversion is a mapping. |
| ROI parent links in the project | ROI families deferred | The ROI list and the parent display need them, and they are small |
| Desktop results keyed by the request, with stale results rejected, as in the prototype | Hashes of samples and rules as result identity | Simpler, and already proven |
| One comparison harness and one capture script, written once in the prototype | A comparison script and a capture for each method | One command checks every slice |
| Resolved names in new code at once, and guides rewritten in one documentation pass | Renaming everything in one change, and guide updates with each slice | No work on code or text that the port replaces |
| A note on each settings section | Preserving comments when settings are rewritten | The desktop writes the file. A note records why. |
| A save test inside a synced folder, such as OneDrive on Windows, in the saved-formats slice | Asking lab members where they keep projects before the saved formats | The test answers the question that could change the save engine |
| The timing headline settled with the saved formats | Settling timing names before any detector work | Reproduction needs both timing quantities, so the choice only names columns and labels |

## Settled

| Choice | Where it is described |
| --- | --- |
| A project holds many recordings, with one draft and one **Save project** | [Architecture](architecture.md#projects-and-curation) |
| Files use seconds and hertz. The desktop displays times in the source file's unit by default, and can switch. | [Architecture](architecture.md#settings), [desktop](desktop.md#display-preferences) |
| An observation holds numerical inputs only. An excluded observation exports its reason and no values. | [Architecture](architecture.md#data-model) |
| Two catalogs in code define every setting and export column | [Architecture](architecture.md#principles) |
| One person edits a project at a time | [Architecture](architecture.md#projects-and-curation) |
| The spectrum-guided cutoff is an explicit option, never a default | [Method contract](methods.md#detector-input) |
| `oscarkit` is the working name. The user confirms it and makes the first public push. Do not call the desktop "OSCAR": a Qt application of that name analyzes sleep-therapy data. | Here |
| Deferred features and the needs that would justify them | [Architecture](architecture.md#deferred-with-the-need-that-would-justify-each) |

## Vocabulary

The user resolved these names. The [roadmap's working rules](../roadmap.md#working-rules)
say when code, the inspector and the guides adopt them. The
[glossary](../../docs/glossary.md) will then list each synonym, so readers of
earlier work can translate.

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

Timing names follow the [timing headline](#timing-headline). Until then,
"period" means the mean interval between matching landmarks in adjacent
complete cycles, and "period support" replaces "supported cadence".

## Questions with a later trigger

| When | What to settle | Evidence to bring |
| --- | --- | --- |
| First proposed correction or bridge preset | Recommend subtraction for differences in ratio units, or fractional change for relative intensity, when that matches the stated question. The researcher chooses. | Show both results on the same trace. For a proposed bridge width, measure the clean cycles on both sides and reject the cycle that crosses the excluded span. Keep bridges off unless selected. |
| When spectrum-guided smoothing is ported | Reproduce the prototype's cutoff exactly, as an explicit option. Whether to recommend it for new projects stays open. Check invariance to signal units before relying on the prototype's fixed near-zero power tolerance. | The example in the [spectrum guide](../../docs/spectrum.md) keeps its strongest frequency after its amplitude is scaled by $10^{-24}$. A 256-point Gaussian noise control also has a unique maximum (NumPy seed 2026, half-second sampling interval, band 2–10 cycles/min). The cutoff at four times that frequency changes its peak count from 18 to 10. |
| First proposed lab preset | Which question the preset answers. Which size of timing error, missed pulse or extra pulse would change its use. Change the new-project support default only if the extra segments matter for that use. | Compare the candidate with existing settings on known signals and representative recordings. Show the differences in measurements and availability. Keep a reopened project's exact settings. |
| First downstream script or frozen table | Which fields and rule versions that consumer will depend on. A segment number is local to one calculation. The native sample index locates an event on its recording. | Reopen a saved example. Reproduce the observation, units, native indices, settings, values and reasons before promising compatibility. Edit a window to tell a changed result from the saved one. |
| First representative serial batch | Whether measured time or memory warrants caching or parallel work | Compare the batch with repeated single calls, including unavailable results. Profile a typical run and the slowest representative observation before choosing an optimization. |

## Lab session

Ask one lab member these questions with the rebuilt desktop, on a clean
machine. None blocks a slice. The catalogs hold every label in one place, so a
name can still change cheaply before 1.0.

| Question | What it could change |
| --- | --- |
| Can they install and start the desktop from the guide? | The [installation decision](#installation) |
| Do they read amplitude, period, segment, censored and support as intended? | Labels and glossary entries |
| Do they want to see which observations they have inspected? | The [inspection decision](#inspection-tracking) |
| Do they adjust thresholds, or keep the shipped settings? | How deep the settings editor goes, and which presets to offer |
| Do they think in minutes or seconds? | The display default |
