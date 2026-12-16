# Decision register

Purpose: list the choices still open, with options, a recommendation and a due point; the questions scoped for later; pointers to settled choices; the vocabulary; and the questions for a lab session.
Read when: before a slice that a listed decision affects, when naming anything, or when resolving a decision.
Update when: the user resolves, reverses or defers a decision; move the result into the architecture, the method contract, the roadmap or the glossary, and delete the entry.

Two choices remain open: installation, and the names of the timing and
landmark measures. Neither blocks the next slice. Feature inspection,
sensitivity evidence and readers for other software are scoped later, at the
points named below.

## Open decisions

| Decision | Options | Recommendation | Due |
| --- | --- | --- | --- |
| [Installation](#installation) | (a) Wheels on PyPI, installed with `uv tool install`. (b) conda-forge. (c) A bundled installer for each platform. | (a); add (c) if the lab session shows a need | Before the lab session |
| [Timing and landmark names](#timing-and-landmark-names) | Name each measure by the two landmarks it joins, with common terms as documented synonyms; or keep the current mixed names | The landmark names below | At saved formats |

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

### Timing and landmark names

Each landmark marks a different part of a waveform, and so a different part of
the biology. A crossing sits on a steep edge and locates time precisely. A
trough is wide and flat. Comparing measures from different landmarks is
useful, so OscarKit reports every one under its own name, with no single
headline period. The proposal names each measure by the two landmarks it
joins. Common terms become documented synonyms. The documentation pass adds
idealized diagrams that show each measure on a peak cycle and a plateau cycle.

| Measure | Proposed name | Synonyms to document |
| --- | --- | --- |
| Time from one bounding trough of a peak cycle to the other | `trough_to_trough_s` | cycle duration; period in MATLAB OscAr |
| Time between upward crossings in adjacent complete cycles | `up_to_up_s` | period from rising crossings; for plateaus, the cycle duration |
| Time between downward crossings in adjacent complete cycles | `down_to_down_s` | period from falling crossings |
| The same, on the steeper crossing, chosen for each segment | `crossing_to_crossing_s`, with `crossing` set to `up` or `down` | the prototype's primary period |
| Time from a cycle's first upward crossing to its last downward crossing | `up_to_down_s`, and `up_to_down_fraction` of the cycle | span duration and span fraction (peak); high duration and cycle high fraction (plateau); active duration and active fraction; plateau fraction |
| Time from a downward crossing to the next upward crossing | `down_to_up_s` | silent duration; low duration |
| Reciprocal of the spectral peak frequency | `spectral_period_s` | dominant period |

Statistics follow the name: `up_to_up_mean_s`, `up_to_up_sd_s`,
`up_to_up_cv` and `n_up_to_up`, prefixed by the detector in export columns.
The core-records slice uses these names provisionally. If the user accepts
them, the vocabulary rows for span and high durations become synonyms.

## Questions with a later trigger

| When | What to settle | Evidence to bring |
| --- | --- | --- |
| The core analysis and the desktop produce the full feature table | Feature inspection: which of a feature table, feature plots (the MATLAB toolbox had them) and mixed-effects model results go into the desktop, and how model results are explained | The exported feature table on a real project, and the questions researchers ask of it |
| After 1.0, or when an inspection session cannot answer how much a value depends on a setting | Sensitivity evidence: threshold sweeps, waveform recurrence and the DPSS spectrum. Until then, live settings preview in the desktop serves this purpose. | The step functions already separate detector preparation from detection, so a sweep reuses one prepared signal |
| Real use shows that notes and reasons are not enough to recall what was done | Inspection tracking beyond notes, such as an "inspected" mark | What a researcher could not reconstruct from notes, reasons and exports |
| Files from another lab or acquisition program arrive | A layout recognizer for that program, beside the generic column mapping | Its export files, verified against the mapping, as manufactured examples |
| First proposed correction or bridge preset | Recommend subtraction for differences in ratio units, or fractional change for relative intensity, when that matches the stated question. The researcher chooses. | Show both results on the same trace. For a proposed bridge width, measure the clean cycles on both sides and reject the cycle that crosses the excluded span. Keep bridges off unless selected. |
| When spectrum-guided smoothing is ported | Reproduce the prototype's cutoff exactly, as an explicit option. Whether to recommend it for new projects stays open. Check invariance to signal units before relying on the prototype's fixed near-zero power tolerance. | The example in the [spectrum guide](../../docs/spectrum.md) keeps its strongest frequency after its amplitude is scaled by $10^{-24}$. A 256-point Gaussian noise control also has a unique maximum (NumPy seed 2026, half-second sampling interval, band 2–10 cycles/min). The cutoff at four times that frequency changes its peak count from 18 to 10. |
| First proposed lab preset | Which question the preset answers. Which size of timing error, missed pulse or extra pulse would change its use. Change the new-project support default only if the extra segments matter for that use. | Compare the candidate with existing settings on known signals and representative recordings. Show the differences in measurements and availability. Keep a reopened project's exact settings. |
| First downstream script or frozen table | Which fields and rule versions that consumer will depend on. A segment number is local to one calculation. The native sample index locates an event on its recording. | Reopen a saved example. Reproduce the observation, units, native indices, settings, values and reasons before promising compatibility. Edit a window to tell a changed result from the saved one. |
| First representative serial batch | Whether measured time or memory warrants caching or parallel work | Compare the batch with repeated single calls, including unavailable results. Profile a typical run and the slowest representative observation before choosing an optimization. |

## Settled

| Choice | Where it is described |
| --- | --- |
| Port by keeping OscarKit's verified code and adapting the prototype's source for the rest, with the prototype as a reference that can be wrong | [Reproduction target](reproduction.md#how-a-port-is-done) |
| Tests prove the code: a small, layered suite backed by analysis, with the prototype cross-checks retired method by method | [Contributor guide](../../CONTRIBUTING.md#tests), [reproduction target](reproduction.md#leaving-the-cross-checks) |
| Saved formats after the core calculation; names in new code at once; guides in one documentation pass | [Roadmap](../roadmap.md#working-rules) |
| Project and readout settings sections, each with a note | [Architecture](architecture.md#settings) |
| A project holds many recordings, with inclusion and notes in each table, ROI parents, one draft and one **Save project** | [Architecture](architecture.md#projects-and-curation) |
| No review records; an export freezes an analysis | [Architecture](architecture.md#projects-and-curation), [exports](architecture.md#exports) |
| Sensitivity evidence deferred; live settings preview in the desktop | [Reproduction coverage](reproduction.md#coverage), [desktop](desktop.md#settings-preview) |
| Generic readers, with no acquisition program in the public names | [Architecture](architecture.md#readers) |
| Files use seconds and hertz. The desktop displays times in the source file's unit by default, and can switch. | [Architecture](architecture.md#settings), [desktop](desktop.md#display-preferences) |
| An observation holds numerical inputs only. An excluded observation exports its reason and no values. | [Architecture](architecture.md#data-model) |
| Two catalogs in code define every setting and export column | [Architecture](architecture.md#principles) |
| Desktop results keyed by the request, with stale results rejected | [Desktop](desktop.md#background-computation-and-stale-results) |
| One person edits a project at a time. A typical project holds about 20 recordings. | [Architecture](architecture.md#projects-and-curation), [budgets](architecture.md#performance-budgets) |
| The spectrum-guided cutoff is an explicit option, never a default | [Method contract](methods.md#detector-input) |
| The user chooses the moment of the study's collaborator handoff, after the desktop works | [Roadmap](../roadmap.md#after-the-desktop) |
| `oscarkit` is the working name. The user confirms it and makes the first public push. Do not call the desktop "OSCAR": a Qt application of that name analyzes sleep-therapy data. | Here |
| Deferred features and the needs that would justify them | [Architecture](architecture.md#deferred-with-the-need-that-would-justify-each) |

## Vocabulary

The user resolved these names. The [roadmap's working rules](../roadmap.md#working-rules)
say when code, the inspector and the guides adopt them. Timing and landmark
measures follow the [proposal above](#timing-and-landmark-names). The
[glossary](../../docs/glossary.md) will list each synonym, so readers of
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

## Lab session

Ask one lab member these questions with the rebuilt desktop, on a clean
machine. None blocks a slice. The catalogs hold every label in one place, so a
name can still change cheaply before 1.0.

| Question | What it could change |
| --- | --- |
| Can they install and start the desktop from the guide? | The [installation decision](#installation) |
| Do they read the landmark measures, amplitude, segment, censored and support as intended? | Labels, synonyms and glossary entries |
| Do notes and reasons let them recall what they did and why? | Whether inspection tracking returns |
| Can they change a setting and judge its effect quickly enough? | The settings editor, and the priority of sensitivity evidence |
| Do they think in minutes or seconds? | The display default |
