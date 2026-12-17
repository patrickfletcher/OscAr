# Architecture

Purpose: describe the design OscarKit is built to: layers, data model, settings, computation, results, readers, projects, exports and what the desktop needs from the library.
Read when: implementing or restructuring a package feature, or judging whether a change fits the design.
Update when: a design decision is made or reversed, or a planned part lands and its status changes.

The headless library computes every number. Scripts, project exports and the
desktop consume its returned results. Most remaining parts are adapted from
the prototype ([how a port is done](reproduction.md#how-a-port-is-done)).
Each part below is marked **Working**, **Next** with its
[roadmap](../roadmap.md) slice, or **Deferred** with the need that would
justify it. The [method contract](methods.md) holds the numerical rules, and
the [decision register](decisions.md) holds the open choices and the
vocabulary. This document uses that vocabulary. Code keeps its earlier names
until the code is replaced.

## Scope

| Kind | Content |
| --- | --- |
| Users | The biologist who recorded the data, working in the desktop. A colleague who scripts the same measurement in Python. A lab that exports a set of recordings for analysis. A typical project holds about 20 recordings gathered over months. |
| Version 1.0 | Excel and CSV import. Projects of many recordings, with windows, ROI parents, inclusion decisions and notes. Baseline correction. A reference spectrum with fixed bands and an adaptive peak. Detector smoothing that is off, fixed or spectrum-guided. Peak and plateau detectors with cycle records and summaries. Event–spectrum agreement. Exports with a data dictionary. The desktop over the same API, with live settings preview, and a manufactured starter. It reproduces the prototype's core measurements ([reproduction target](reproduction.md)). |
| After the desktop | Feature inspection: a feature table, feature plots and mixed-effects model results ([scoped later](decisions.md#questions-with-a-later-trigger)) |
| Deferred | Sensitivity evidence: threshold sweeps, waveform recurrence and a discrete prolate spheroidal sequence (DPSS) spectrum. Detector preparation separate from detection keeps them cheap to add. |
| Later, for a named need | ROI roles, ratios computed from two channels, layout recognizers for other acquisition programs, more baseline methods and plateau modes, parallel batch, figure panels |
| Out of scope | Image processing and ROI segmentation. Acquisition control. Group statistics and mixed-effects fitting. Automatic rhythm calls. Recommended biological presets. Multi-user editing. Study-specific reports. |

## Principles

| Principle | Consequence |
| --- | --- |
| One computation path | `analyze` is the only composition of steps. Scripts, exports and the desktop consume its results. None of them recomputes a value or reinterprets a setting. |
| Explicit inputs | Every computing function takes its settings as an argument. Nothing reads files, environment variables or module-level configuration at import or call time. |
| Native samples are the record | Steps never sort, drop, move or fill observed samples. Regular-grid steps interpolate within bounded limits and count what they filled. Filled values are never reported as observations. |
| Immutable values | Frozen, keyword-only dataclasses. Arrays are stored as bytes and exposed as read-only views. Edits return new values. |
| Unavailable is not zero | Each value belongs to a group with a `Status`. Unavailable scalars are `None`, array elements `NaN` and table cells empty. A count can be a measured zero. |
| Qualification differs from availability | Support flags describe a value and never remove it. Examples are period support, band tiers, edge flags and censoring. |
| Curation is data | Windows, inclusion decisions, sample exclusions and notes are saved records with a scope and a reason. Settings hold no recording identities. |
| Record why | A window note, an exclusion reason and a settings note say why a choice was made. Exports carry them. |
| Methods stay separate | Spectra and detectors are separate evidence. Their agreement is descriptive and never a gate. |
| Suggestions are not decisions | A generated candidate, such as a window proposed from protocol marks, becomes a decision only when the researcher accepts it. |
| Errors for misuse, statuses for data | Invalid settings or a malformed file raise an exception. A value the data cannot support returns a status with a reason. |
| One source for each name | Two catalogs in code define every setting and every export column with its label, unit and description. Export headers, the data dictionary, guide tables and desktop labels come from them. |

## Layers and modules

Keep a flat package with one private module per method. Add a module when
its first caller exists.

| Module | Responsibility | Status |
| --- | --- | --- |
| `model` | Time base, recording, ROI, window, readout, observation key and observation | Working. Saved formats removes curation fields from `Observation` and adds ROI parents. |
| `settings` | Settings sections, validation, TOML reading and writing, settings identity, field metadata | Partly working. Saved formats adds the sections, schema version, identity, notes and the writer, which now sits in `_project_files`. |
| `results` | `Status`, shared records, measurement groups and result types | Shared detector records and their statuses work. Core summaries adds the remaining measurement groups. |
| `compute` | `analyze` and the public step functions | Working for peaks and plateaus. Core summaries step 1 integrates the reference spectrum. |
| `_rules` | Rule versions and named numerical tolerances | Both detectors and the peak export use the registry. |
| `_support`, `_baseline`, `_spectrum`, `_filters`, `_detect`, `_timing`, `_summaries`, `_agreement` | One method each | The first six work. Core summaries extends timing and adds summaries and agreement. |
| `io` | Mapped-table reader for Excel and CSV, with typed source provenance | Working. Saved formats moves MetaFluor recognition into `_metafluor`. |
| `export` | Column catalog, feature, event, cycle and spectrum tables, data dictionary and manifest | Working as `_exports`. Saved formats adds the catalog and the schema. |
| `project` | Project folder, curation, draft with undo, saves, re-import and project export | Working for one recording. Saved formats makes it multi-recording. |
| `desktop/` | Qt-free view model, Qt widgets, background jobs, display preferences and plot style | Working as one widget class. The desktop frame rebuilds it. |

Dependencies point down this table. The desktop uses only the public API.
The core installs NumPy and SciPy. The `excel` extra adds the workbook readers.
The `gui` extra adds PySide6 and pyqtgraph. Optional engines load at the
point of use. Importing `oscarkit` reads no data and loads no Qt, plotting
library or pandas. A [package test](../../tests/contracts/test_package.py) checks this
boundary.

## Data model

Value classes use `@dataclass(frozen=True, slots=True, kw_only=True)`. Times
are in seconds and their names end in `_s`. Frequencies are in hertz and end in
`_hz`. Counts start with `n_`. Fractions have unit `1` and no suffix. Signal
units are strings such as `ratio`, `a.u.` or `1`. An undetermined unit is
`unknown`.

| Type | Holds | Status |
| --- | --- | --- |
| `TimeBase` | Source sample times in seconds on the acquisition clock, the elapsed-time origin (first sample or clock reset) and the recording's sampling interval | Working, with `cadence_s` until core records |
| `Recording` | Recording ID, time base, one signal column per channel and ROI, protocol marks with source rows, and source provenance | Working |
| `SourceInfo` | File name and SHA-256, reader and version, sheet, the requested and resolved column selection, time unit, and the source row of every sample | Working. Saved formats replaces `options_json` with a typed selection and moves MetaFluor fields out. |
| `Roi` | ROI ID and label from the source columns, and an optional parent from the project's ROI table | Next (saved formats) |
| `Window` | Window ID, closed bounds in seconds, condition label, boundary note, and permission to cross a protocol mark | Working without `condition`, which saved formats adds |
| `ReadoutSpec` | Readout key, label, source channel and unit. A ratio exported by the instrument is a channel. Recomputing it from intensities can give different values. | Working. Ratios computed from two channels are deferred. |
| `ObservationKey` | Recording, window, ROI and readout | Working |
| `Observation` | The key, the window's sample times and values, a sample-exclusion mask, the recording's sampling interval, the unit and the native index of the first sample | Working with extra curation fields, which saved formats removes |

**Sampling interval.** The interval belongs to the recording. The library
infers it once from the full time axis with the prototype's rule
([method contract](methods.md#rules)). A declared value can override it at
import. It is never a setting. The source clock is preserved, including a
nonzero first sample. The elapsed origin supports an elapsed-time display.

**Windows.** A window is a curated closed interval shared by every ROI in its
recording. A sample belongs when `start_s <= t <= end_s`, compared exactly.
Bounds keep their entered values, and moving a bound onto a sample is an
explicit editing step. A valid window starts before it ends, lies inside the
recording and holds at least one sample. No sample belongs to two windows of
one recording. Crossing a protocol mark needs explicit permission and a note.
For adjacent exposures, the editor shows which window holds the sample at the
shared edge. On a 30 s grid where the second exposure starts at 60 s, the first
window ends at 30 s.

**ROIs.** ROIs come from the source columns. The project's ROI table can give
an ROI a parent, so ROIs form a forest. A top-level ROI has no parent. Parent
links are curated. Roles and parent suggestions from geometry are deferred.

**Observation.** An observation is the numerical input of one measurement:
one readout of one ROI in one window. `build_observation(recording, window,
roi_id, readout, excluded=mask)` slices the recording and a full-recording
exclusion mask. `window=None` selects the whole recording.
`Observation.from_arrays` serves array users; without a key it uses
`adhoc/all/trace/signal`. Inclusion decisions and their reasons stay with
curation. Labels such as a window's condition never enter a calculation, so
renaming one leaves every value unchanged. Exports find source rows from the
recording's provenance by native index.

## Settings

Working now: one `AnalysisSettings` with nested baseline, detector-input,
peak, plateau and support settings, loaded from TOML. The saved-formats slice turns it
into the contract below.

| Section | Scope | Holds | Default |
| --- | --- | --- | --- |
| `sampling` | Project | Gap limit in sampling intervals; widest bridge in seconds | 1.5 intervals; no bridges |
| `support` | Project | Which segments the detectors measure (`longest_segment` or `all_segments`); adjacent intervals needed for period support | longest segment; 2 |
| `spectrum` | Project | Estimator; detrending; target range and named fixed bands; minimum cycles at a band's lower edge; minimum samples per cycle for the adaptive search | Hann periodogram; mean removed; no bands; 2; 5 |
| `agreement` | Project | Harmonics compared; tolerance in resolution cells | 1, 2, 3; 0.5 |
| `baseline` | Readout | Method and its parameters (`polynomial`, `anchored_butterworth`); correction (`none`, `subtract`, `fractional`); where fits split | no baseline; no correction; never split |
| `detector_input` | Readout | Smoothing (`off`, `fixed`, `spectrum_guided`); range percentiles; minimum range; crossing interpolation | off; 0–100; 0; on |
| `peak` | Readout | Reversal fraction, minimum reversal, span level | 0.35; 0; 0.5 |
| `plateau` | Readout | Threshold method, up and down thresholds | relative range; 0.5; 0.4 |

- **Shared and per-readout sections.** The question, the sampling rules and
  the support rule are the same for every readout of a project. Processing
  differs by readout, because readouts can have different units. A ratio can
  subtract its baseline while an intensity uses fractional change, and a
  detector floor is in the detector signal's units. A settings file holds the
  project sections once and one set of readout sections for each declared
  readout. `analyze` takes one resolved `ReadoutSettings`, and resolution
  merges nothing, because no field appears in both scopes. The prototype uses
  the same split.
- **Notes.** Each section can carry a short `note` that says why its values
  were chosen. The settings editor shows it beside the section, and exports
  copy it. A note replaces a comment in a hand-edited file, which the desktop
  would not preserve.
- **One canonical type per choice.** The TOML reader accepts the earlier
  shorthand names, such as `baseline = "constant_subtract"`, and normalizes
  them. Python code sees one type. Reading and writing live together in
  `settings`, with a round-trip test for every section.
- **Seconds and hertz in files.** The desktop can display minutes and cycles
  per minute. Entry units and exact decimal parsing wait until people edit
  settings files by hand in minutes.
- **Schema and identity.** Each settings file declares
  `schema = "oscarkit.settings"` and an integer `schema_version`. A newer version
  is an error. An older one migrates in memory, and writing always uses the
  current version. The settings identity is `s1:` followed by the SHA-256 of
  canonical JSON for one readout's resolved settings. Canonical JSON sorts
  keys, tags variants, writes floats with `float.hex()` and includes the
  schema version, and leaves out notes. Exports record the identity for each
  readout, so a reader can group results by settings.
- **Field metadata.** Each field carries a label, unit, range, help text and
  an advanced flag. The settings editor, the loader's error messages and the
  settings reference in the guides use it.
- **Defaults are implementation defaults.** No baseline, no smoothing, zero
  floors, the longest segment and no bridges. They make no scientific choice
  for the researcher. Detector floors are literal values in the detector
  signal's units. Automatic noise-based thresholds and cohort-wide threshold
  policies are deferred. The prototype's settings values stay with the
  prototype. The settings must still express them exactly.
- **Presets** are named, versioned settings files shipped as package data and
  loaded by name, such as `demo` for the starter. A file may record
  `based_on` for provenance.
- **Validation.** A problem in the settings alone raises `SettingsError`
  naming the field. A problem that depends on one observation becomes a
  status on that value. Examples are a band above the Nyquist frequency or a
  cutoff too high for the sampling interval. `check_settings(settings,
  sampling_interval_s)` lists such problems as warnings for the editor.

## Computation

`analyze(observation, settings) -> ObservationResult` runs these steps in
order. The [method contract](methods.md) gives each rule.

1. **Baseline** on the window's retained samples: fit, then subtract or
   express as fractional change. Fits split as the settings direct.
2. **Support**: segments from missing samples, gaps and bridgeable exclusions,
   the measured segments under the support policy, and the reference segment.
   The reference segment is the longest by native duration, with the earlier
   winning a tie.
3. **Reference spectrum** on the reference segment, before any detector
   smoothing: density, fixed bands and the adaptive peak.
4. **Detector input** for each measured segment: unsmoothed, a fixed low-pass,
   or a cutoff guided by that segment's own spectrum. Values outside measured
   segments are `NaN`.
5. **Detectors**: the peak and plateau state machines on each segment, with
   thresholds resolved per segment and stored on its record.
6. **Excluded spans**: reject cycles that cross one, clip plateau states and
   subtract the overlap from durations.
7. **Summaries and timing** for each detector: timing per segment, pooled
   over measured segments, and on the reference segment.
8. **Agreement** between the reference segment's timing and the reference
   spectrum's adaptive peak.

Today `analyze` prepares the baseline, support and unsmoothed or fixed-filter
input once, then calls `detect_peaks` and `detect_plateaus`. Both return
records after exclusions and crossing timing. A script can call
`prepare_detector_input` once and pass its result to either detector with
new thresholds. The prepared values are read-only and span the original window.
`estimate_spectrum` still computes its own baseline and support until core
summaries step 1.

**Step functions** stay public for scripts and tests. Each takes the results
of earlier steps instead of recomputing them. Examples are `fit_baseline`,
`find_support`, `estimate_spectrum`, `prepare_detector_input`, `detect_peaks`
and `detect_plateaus`. Detector preparation is separate from detection, so a
threshold change or a sweep reuses one prepared input. A convenience form of
each step accepts an observation and settings. A step whose input is
unavailable returns its result with `UPSTREAM_UNAVAILABLE`, naming that step.

**Batch.** A project export analyzes every included observation serially. An
unexpected exception becomes status `ERROR` for that observation, and the
others continue. Results are deterministic and picklable, so a process pool
grouped by recording can follow without changing any value. Compare the
batch with repeated single calls and profile it before optimizing.

### What the desktop needs from the library

The desktop is the researcher's main route into the package. These needs
shape the core.

| Need | Library provision | Lands |
| --- | --- | --- |
| Draw without recomputing | Results carry the corrected samples, the baseline curve, the detector input, segment ranges and runs, excluded spans, resolved thresholds, events, cycles, plateau states and the spectrum with its bands and search range | Core records, core summaries |
| Explain a blank where it appears | Every unavailable group has a `Status` with a description and a detail | Core records |
| Stay responsive | Pure functions on immutable inputs, safe in worker threads. The [budgets](#performance-budgets) below. | Core records, desktop frame |
| Reuse and discard results correctly | A request key for each result: the observation key, the window bounds, the settings identity and the recording's exclusion version. The desktop caches results by key and draws only a result whose key matches the current request. The prototype uses a similar key with a generation counter, and clears its cache when settings change. | Saved formats, desktop frame |
| Recompute only what changed | An edit names its recording and window, so the desktop clears only those results | Saved formats |
| Use the same words everywhere | Labels, units and help from the two catalogs, and the status descriptions | Saved formats |

## Results

- **Records shared by both detectors** (working). The prototype's records
  are the model. The field names follow the
  [landmark measures](decisions.md#landmark-measures). They can still change
  until the saved-formats slice fixes the public names. Unavailable fields are
  `None`.

  | Record | Fields |
  | --- | --- |
  | Segment | `segment`; `start`, `stop` (half-open native indices); `start_s`, `end_s`; `runs`; `status`; `lower`, `upper` (range limits); `reversal_threshold` (peak); `up_threshold`, `down_threshold`, `initial_state` (plateau) |
  | Event | `detector` (`peak` or `plateau`); `kind` (`maximum`, `minimum`, `up`, `down`); `segment`; `sample` (native index); `time_s`; `value`; `threshold`; `confirmed_s`; `censored`; `cycle` |
  | Cycle | `detector`, `segment`, `cycle`, `start_s`, `end_s`, `peak_s`, `peak_value`, `trough_level`, `amplitude`, `up_s`, `down_s`, `trough_to_trough_s` (peak), `up_to_up_s` (plateau), `up_to_down_s`, `down_to_up_s`, `down_to_up_status`, `outside_span_s` (peak), `up_to_down_fraction`, `max_slope`, `min_slope` (signal units per second), and `status`. Each segment keeps its rejected cycles separately. |
  | State (plateau) | `segment`; `state` (`high`, `low`, `unknown`); `start_s`, `end_s`; `left_censored`, `right_censored` |
  | Timing interval | `detector`; `crossing` (`up` or `down`); `segment` of the first cycle; `first_cycle`, `second_cycle`; `start_s`, `end_s`; `status`, which gives the reason when a break, an excluded span or a rejected cycle separates the two cycles |
- **Measurement groups.** Values with one availability rule form a group with
  one `Status`. Counts form their own group, so zero events is a measurement.
  The [method contract](methods.md#availability-and-statuses) lists the groups
  and statuses.
- **`Status`** is a `StrEnum` with stable snake_case values and a short
  description for each. Adding a value is a minor change. Renaming or removing
  one is a major change. A free-text detail explains each instance. Partial
  upstream results carry forward as a qualification, such as a count of
  samples without a baseline. A qualification is `None` when the value it
  describes is unavailable.
- **`ObservationResult`** holds the observation, its resolved settings, the
  rule versions used, and the results of every step.
- **`ObservationResult.features()`** returns the row that the export writes.
  The column catalog builds it, so a script and an export always agree.

## Readers

Working: `read_workbook` opens original MetaFluor `.xls` and edited `.xlsx`
files without Excel, using `xlrd` and `openpyxl`. `read_csv` applies the same
column mapping. The [import guide](../../docs/import.md) describes their use.

- Readers never drop, sort, fill or move samples. A trailing sample with an
  odd step stays and is reported. Times must be finite and strictly
  increasing; otherwise `ReaderError` names the row. A non-numeric signal
  cell becomes `NaN` and is reported. An infinite value raises an error.
- The source time unit is declared or recognized from a header, never
  guessed. Marks keep their source row, time and label on the sample clock. A
  mark at the time of a sample keeps its own row, and nearby marks stay
  distinct. A clock reset supplies the elapsed origin.
- `ColumnMapping` takes header names or one-based positions, a header flag,
  the time unit, channel and ROI columns, units and missing-value text. A sole
  ratio without an ROI label receives the local ID `R1`, and the import reports
  it.
- A row that could be a mark or a measurement is reported with every other
  such row (`AmbiguousRowsError`). One sheet convention and per-row exceptions
  resolve them. The choice is saved with the source digest.
- Provenance keeps the requested and the resolved column selection. A
  re-import can then match ROIs by name. It asks for an explicit match when
  names are absent or the source changed.

Next (saved formats): the reader stays generic, and public names carry no
acquisition program's name. A layout recognizer turns a known export, such as
MetaFluor's, into the same `ColumnMapping` a user could type. MetaFluor
recognition moves to `_metafluor`, and `MetaFluorOptions` becomes the generic
row and layout options. The generic reader holds no acquisition vocabulary,
and row classification becomes its own tested function.
`Recording.from_arrays` serves Python users. A recognizer for another program
is added when its files arrive, with a verified mapping and manufactured
example files.

## Projects and curation

**Three kinds of file.** Source recordings are read-only, and re-import is an
explicit operation with a reconciliation report. Curated decisions are saved
atomically: windows, inclusion decisions, sample exclusions, notes and
settings. Generated outputs, such as exports, are reproducible from the other
two and are never read back as inputs.

**Layout** (saved formats). It follows the prototype's tables, which are in
daily use, with seconds and OscarKit's names. A single fixed recording folder
works now.

```text
<project>/
    project.toml              identity, schema version, readout declarations, metadata fields
    settings.toml             project sections, and one set of readout sections per readout
    recordings.csv            one row per recording: ID, source file, include, notes, declared metadata
    recordings/<recording_id>/
        recording.toml        source provenance, time origin, sampling interval, column mapping
        samples.csv           normalized samples: time_s, then one <channel>|<roi> column per signal
        marks.csv             protocol marks with their source rows
        windows.csv           window_id, condition, start_s, end_s, include, notes
        rois.csv              roi_id, label, parent_id, include, notes
        window_rois.csv       window_id, roi_id, include, reason
        sample_exclusions.csv spans and after-gap rules for named readouts and ROIs, with reasons
    .oscarkit/                lock, revision and save journal
```

Text files open in a spreadsheet and diff in version control. Each decision
sits in the row of the thing it describes. Normalized samples stay in the
project, so it reopens after the source file moves. Display preferences live
in the user's configuration folder, keyed by project.

| Decision | Saved in | Rule | Status |
| --- | --- | --- | --- |
| Recording inclusion | `recordings.csv` | Excluding a recording needs a reason in its notes | Saved formats |
| Window bounds, condition and inclusion | `windows.csv` | The bounds apply to all ROIs. The note says why the bounds are where they are. Excluding a window needs a reason. | Bounds and note working; the rest in saved formats |
| ROI parent and inclusion | `rois.csv` | Excluding an ROI excludes it in every window of the recording, with a reason | Saved formats |
| ROI in one window | `window_rois.csv` | Excludes one ROI in one window, with a reason | Working, as `exclusions.csv` |
| Sample exclusion | `sample_exclusions.csv` | A closed time span, or a number of samples after every acquisition gap, for named readouts and ROIs, with a reason. Its times stay fixed when a window moves. | Saved formats |

An observation is included when its recording, window, ROI and ROI in that
window are all included. Inclusion is the same for every readout. A narrower
scope never re-includes what a broader one excludes. The desktop can still
show excluded data for inspection, and exports keep it out with its reason.

**Draft and save.** One project draft holds the settings and the curation of
every recording, with undo and redo across them. Each edit validates its
input and returns a new draft. **Save project** commits every changed file as
one revision. It takes a lock, checks the digests of the opened revision,
stages the files, and keeps a journal for replacing several files. Reopening
recovers an interrupted save. A file changed outside OscarKit since opening is
a conflict. The external bytes and the draft are both kept, and the draft can
be saved to a new folder. Closing with unsaved edits offers Save, Discard and
Cancel, and a failed save keeps the draft. Creating a project refuses an
existing folder, and adding a recording refuses an existing recording ID. This
works for one recording, and the
[project tests](../../tests/contracts/test_project.py) exercise interruptions and
conflicts.

**Re-import.** `preview_reimport` reports added, missing and ambiguous ROIs. A
replacement source is staged only with explicit matches for uncertain ROIs,
and decisions move with their ROI. Working.

**Single user, no review records.** One person edits a project at a time, and
the lock prevents a second writer. Notes and reasons record what was done and
why. The researcher freezes an analysis by exporting it: the export carries
the results with a copy of the project's settings and curation. Review records,
signatures and history by person wait until real use shows that notes and
reasons are not enough.

## Exports

Working: `export_results` writes `features.csv`, `events.csv` and
`manifest.json` for one or more observations into a new folder. The script and
the inspector share it.

Next (saved formats), export schema version 1:

| File | One row per | Content |
| --- | --- | --- |
| `features.csv` | Observation | Key, units, settings identity, a status for each group, and the values. An excluded observation appears with its reason and no values. |
| `events.csv` | Event | Key, detector, kind, segment, native index, source row, time, value, confirmation time, censoring, cycle |
| `cycles.csv` | Cycle | Key, detector, segment, bounds, amplitude, crossings, durations and status. Rejected cycles are included. |
| `spectra.csv` | Frequency bin, when requested | Key, estimator, frequency in hertz, density and its unit |
| `inventory.csv` | Planned observation | Key, labels and metadata, inclusion, exclusion scopes and reasons (project exports) |
| `data_dictionary.csv` | Column | Name, unit, group, availability rule and definition, from the column catalog |
| `project/` | Project export | A copy of `project.toml`, `settings.toml` and the curation tables at export time, and the samples when requested, so the export records the analysis it came from |
| `manifest.json` | Export | Schema versions, package version and source-control revision, settings, identities and notes per readout, rule versions, source digests, sample ranges and excluded spans per observation, row counts |

Tables are UTF-8 CSV in seconds and hertz, with `repr` floats, empty cells
for unavailable values and `true` or `false`. Large tables may be compressed
as `.csv.gz`. An export rejects a repeated observation key. A project export
refuses unsaved edits and previews. A folder is written under a temporary
name and renamed when complete. Folder names are never reused. Exports are
the storage format for results; in-memory result objects are not.

## Public API and conventions

The supported interface is what `oscarkit` re-exports and the reference
documents. Each public module declares `__all__`. Numerical helpers, caches,
the view model and workbook engines stay private until a script needs them.

| Convention | Example or status |
| --- | --- |
| Functions are verbs and types are nouns | `build_observation`, `ObservationKey` |
| `StrEnum` with upper-case members and snake_case values | `Status.TOO_FEW_INTERVALS == "too_few_intervals"` |
| Units in names | `start_s`, `cutoff_hz`, `n_cycles` |
| numpydoc docstrings that state units, statuses and definitions; `py.typed`; strict mypy; no `Any` in public signatures | Working |
| Exceptions derive from `OscarKitError`: `SettingsError`, `ReaderError`, `ProjectError` with `ConflictError`, and `DataError`. Warnings derive from `OscarKitWarning`. | Saved formats. Readers and projects raise `ValueError` subclasses now. |
| Semantic versioning for the package, an integer schema version for each file type, and a version for each numerical rule | Rule versions working for both detectors |
| Deprecated names keep working for two minor releases | |

A script should read as directly as the desktop works. This is the target for
the saved-formats slice.

```python
import oscarkit as ok

rec = ok.read_workbook("recording.xlsx", recording_id="rec01")
obs = rec.observation("R1", "ratio", window=(15.0, 555.0))
result = ok.analyze(obs, ok.load_settings("settings.toml").for_readout("ratio"))
print(result.features())
```

## Adding a method

Method sets are closed and typed. A new baseline, estimator or detector needs
these parts:

1. A settings variant with field metadata.
2. A private module and a rule version.
3. Its statuses and its catalog columns.
4. Known-answer tests, and a captured reference when the prototype has the method.
5. A public guide.

A plug-in registry waits until a second package needs to add methods.

## Deferred, with the need that would justify each

| Feature | Need |
| --- | --- |
| Hashes of samples and rules as result identity | A result cache shared between sessions or computers |
| A `steps` argument for partial requests | The first support-only request while a bound is dragged (desktop curation) |
| Entry units and exact decimal parsing | People edit settings files by hand in minutes |
| Plan binding and named snapshots that verify a confirmed membership | A downstream analysis depends on a confirmed export population |
| A long-format feature table with catalog versions | A downstream script needs one |
| An edit protocol with descriptions | An edit-history view |
| ROI roles, and parent suggestions from ROI geometry | A project needs roles, or geometry is imported |
| Ratios computed from two channels | A project needs a ratio the instrument did not export |
| Review records and concerns | Real use shows that notes and reasons are not enough |
| Savitzky–Golay and spline baselines; plateau modes beyond relative range and absolute | An adopter asks for one |
| A converter for the prototype's project | The reproduction check. It is written in the prototype. |
| Parallel batch and a disk cache | A measured batch is too slow |
| A plug-in registry and entry points | A second package adds methods |

## Performance budgets

These targets are proposed for a named lab machine. A typical project holds
about 20 recordings, each with up to a few dozen ROIs, one or two readouts and
a few windows. Measure the targets with the desktop benchmark adapted from the
prototype, on the manufactured project. The desktop should also respond at
least as quickly as the prototype's own benchmark on a project of similar
size. Measure file reading, computation and drawing separately. Record the
machine, library versions, workload and median wall time.

| Operation | Budget |
| --- | --- |
| `analyze` with default steps, 300 samples | median 30 ms |
| `analyze` with default steps, 20,000 samples | median 300 ms |
| Serial export of 1,000 observations of 300 samples | 60 s |
| Open a project of 50 recordings, with samples loaded on demand | 1 s |
| Inspector selection to the first drawn trace, cached or with one new calculation | 100 ms or 500 ms |
| Longest block of the inspector's main thread during background work | 50 ms |

## Similar tools

A research assistant read the documentation and source of nine tools in
December 2026, and two published papers in full. The software was not run. The
uv, pyBOAT installation and Mesmerize statements were rechecked directly on the
linked pages. None of these sources sets a value that later work depends on.

| Tool | What its documentation or source shows | What OscarKit takes |
| --- | --- | --- |
| [pyBOAT](https://github.com/tensionhead/pyBOAT/blob/master/README.md) | A Qt desktop and a Python API for oscillation analysis call the same spectrum code ([desktop](https://github.com/tensionhead/pyBOAT/blob/master/pyboat/ui/analyzer.py#L170-L176), [API](https://github.com/tensionhead/pyBOAT/blob/master/pyboat/api.py#L215-L227)). It ships a Windows installer and a macOS disk image, and macOS warns about an untrusted developer. | One computation path, with parity tests; the [installer option](decisions.md#installation) and its signing cost |
| [Pynapple](https://pynapple.org/user_guide/01_introduction_to_pynapple.html) | Labelled, non-overlapping interval sets restrict time series | Windows as closed, non-overlapping intervals of one recording |
| [Mesmerize](https://mesmerize.readthedocs.io/en/master/user_guides/flowchart/overview.html) | The archived desktop warns that some flowchart parameter values are lost on save. Its successor stores batches in a pandas pickle ([source](https://github.com/nel-lab/mesmerize-core/blob/master/mesmerize_core/batch_utils.py#L23-L33)). | Plain-text project files, atomic saves and a round-trip test for every decision |
| [NeuroKit2](https://neuropsychology.github.io/NeuroKit/codebook.html) | Processing returns signals with metadata, and a codebook describes the variables | `ObservationResult.features()` and the data dictionary |
| [PeakCaller](https://pmc.ncbi.nlm.nih.gov/articles/PMC5644055/) | Its script sets the interval and frequency fields to zero when fewer than two peaks exist ([download](https://hussmanautism.org/resources/software/)) | An unavailable value stays empty, with a reason |
| [MetaCycle](https://cran.r-project.org/web/packages/MetaCycle/refman/MetaCycle.html), [CaSiAn](https://pmc.ncbi.nlm.nih.gov/articles/PMC6129310/) | A spectral period with a p-value, or a mean interspike interval with its standard deviation. Neither is a confidence interval for the period. | Report support and dispersion, and never call them a confidence interval |
| [Suite2p](https://github.com/MouseLand/suite2p) | Its desktop runs the shared pipeline in a separate process ([source](https://github.com/MouseLand/suite2p/blob/main/suite2p/gui/rungui_utils.py#L118-L147)) | A pattern to adopt if worker threads block the interface |

Among these tools, none was confirmed to keep curated decisions in plain-text
project files that round-trip completely. The search covered nine tools and is
not exhaustive.
