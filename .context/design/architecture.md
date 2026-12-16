# Architecture

Purpose: describe the design OscarKit is built to: layers, data model, settings, computation, results, readers, projects, exports and what the desktop needs from the library.
Read when: implementing or restructuring a package feature, or judging whether a change fits the design.
Update when: a design decision is made or reversed, or a planned part lands and its status changes.

The headless library computes every number. Scripts, project exports and the
desktop consume its returned results. Each part below is marked **Working**,
**Next** with its [roadmap](../roadmap.md) slice, or **Deferred** with the
need that would justify it. The [method contract](methods.md) holds the
numerical rules, and the [decision register](decisions.md) holds open choices
and the vocabulary that slice R1 applies. This document uses that vocabulary.
The code keeps its current names until R1.

## Scope

| Kind | Content |
| --- | --- |
| Users | The biologist who recorded the data, working in the desktop. A colleague who scripts the same measurement in Python. A lab that exports a set of recordings for analysis. |
| Version 1.0 | Excel and CSV import. Projects of many recordings with windows, exclusions and notes. Baseline correction. A reference spectrum with fixed bands and an adaptive peak. Detector smoothing that is off, fixed or spectrum-guided. Peak and plateau detectors with cycle records and summaries. Event–spectrum agreement. Exports with a data dictionary. The desktop over the same API, and a manufactured starter. It reproduces the prototype's measurements ([reproduction target](reproduction.md)). |
| After the core | Sensitivity evidence: a discrete prolate spheroidal sequence (DPSS) spectrum, threshold sweeps and waveform recurrence. Their place in 1.0 is [decided when the core lands](decisions.md#sensitivity-evidence-after-the-core). |
| Later, for a named need | Cohort and model views, ROI families, ratios computed from two channels, other acquisition formats, more baseline methods and plateau modes, parallel batch, figure panels. |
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
| Curation is data | Windows, exclusions, sample exclusions and notes are saved records with a scope and a reason. Settings hold no recording identities. |
| Methods stay separate | Spectra and detectors are separate evidence. Their agreement is descriptive and never a gate. |
| Suggestions are not decisions | A generated candidate, such as a window proposed from protocol marks, becomes a decision only when the researcher accepts it. |
| Errors for misuse, statuses for data | Invalid settings or a malformed file raise an exception. A value the data cannot support returns a status with a reason. |
| One source for each name | Two catalogs in code define every setting and every export column with its label, unit and description. Export headers, the data dictionary, guide tables and desktop labels come from them. |

## Layers and modules

Keep a flat package with one private module per method. Add a module when
its first caller exists.

| Module | Responsibility | Status |
| --- | --- | --- |
| `model` | Time base, recording, window, readout, observation key and observation | Working. R2 removes curation fields from `Observation`. |
| `settings` | Settings sections, validation, TOML reading and writing, settings identity, field metadata | Partly working. R2 adds the sections, schema version, identity and the writer, which now sits in `_project_files`. |
| `results` | `Status`, shared records, measurement groups and result types | Next (R1). The records are in `compute` now. |
| `compute` | `analyze` and the public step functions | Working for peaks. R1 makes it the only composition. |
| `_rules` | Rule versions and named numerical tolerances | Next (R1). Tolerances are inline literals now. |
| `_support`, `_baseline`, `_spectrum`, `_filters`, `_peaks`, `_plateaus`, `_timing`, `_summaries` | One method each | The first four work. R1 moves `_peaks` and `_timing` out of `compute`. The rest land with their slices. |
| `io` | Mapped-table reader for Excel and CSV, with typed source provenance | Working. R2 moves MetaFluor recognition into `_metafluor`. |
| `export` | Column catalog, feature, event and cycle tables, data dictionary and manifest | Working as `_exports`. R2 adds the catalog and the schema. |
| `project` | Project folder, curation, draft with undo, saves, re-import and project export | Working for one recording. R2 makes it multi-recording. |
| `desktop/` | Qt-free view model, Qt widgets, background computation, display preferences and plot style | Working as one widget class. D1 rebuilds it. |

Dependencies point down this table. The desktop uses only the public API.
The core installs NumPy and SciPy. The `excel` extra adds the workbook readers.
The `gui` extra adds PySide6 and pyqtgraph. Optional engines load at the
point of use. Importing `oscarkit` reads no data and loads no Qt, plotting
library or pandas. A [package test](../../tests/test_package.py) checks this
boundary.

## Data model

Value classes use `@dataclass(frozen=True, slots=True, kw_only=True)`. Times
are in seconds and their names end in `_s`. Frequencies are in hertz and end in
`_hz`. Counts start with `n_`. Fractions have unit `1` and no suffix. Signal
units are strings such as `ratio`, `a.u.` or `1`. An undetermined unit is
`unknown`.

| Type | Holds | Status |
| --- | --- | --- |
| `TimeBase` | Source sample times in seconds on the acquisition clock, the elapsed-time origin (first sample or clock reset) and the recording's sampling interval | Working, with `cadence_s` until R1 |
| `Recording` | Recording ID, time base, one signal column per channel and ROI, protocol marks with source rows, and source provenance | Working |
| `SourceInfo` | File name and SHA-256, reader and version, sheet, the requested and resolved column selection, time unit, and the source row of every sample | Working. R2 replaces `options_json` with a typed selection and moves MetaFluor fields out. |
| `Window` | Window ID, closed bounds in seconds, condition label, boundary note, and permission to cross a protocol mark | Working without `condition`, which R2 adds |
| `ReadoutSpec` | Readout key, label, source channel and unit. A ratio exported by the instrument is a channel. Recomputing it from intensities can give different values. | Working. Ratios computed from two channels are deferred. |
| `ObservationKey` | Recording, window, ROI and readout | Working |
| `Observation` | The key, the window's sample times and values, a sample-exclusion mask, the recording's sampling interval, the unit and the native index of the first sample | Working with extra curation fields, which R2 removes |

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
peak and support settings, loaded from TOML. Slice R2a turns it into the
contract below.

| Section | Holds | Default |
| --- | --- | --- |
| `sampling` | Gap limit in sampling intervals; widest bridge in seconds | 1.5 intervals; no bridges |
| `support` | Which segments the detectors measure (`longest_segment` or `all_segments`); adjacent intervals needed for period support | longest segment; 2 |
| `baseline` | Method and its parameters (`polynomial`, `anchored_butterworth`); correction (`none`, `subtract`, `fractional`); where fits split | no baseline; no correction; never split |
| `spectrum` | Estimator; detrending; target range and named fixed bands; minimum cycles at a band's lower edge; minimum samples per cycle for the adaptive search | Hann periodogram; mean removed; no bands; 2; 5 |
| `detector_input` | Smoothing (`off`, `fixed`, `spectrum_guided`); range percentiles; minimum range; crossing interpolation | off; 0–100; 0; on |
| `peak` | Reversal fraction, minimum reversal, span level | 0.35; 0; 0.5 |
| `plateau` | Threshold method, up and down thresholds (R3) | relative range; 0.5; 0.4 |
| `agreement` | Harmonics compared; tolerance in resolution cells (R6) | 1, 2, 3; 0.5 |

- **Complete settings per readout.** `analyze` takes one `ReadoutSettings`
  with every section resolved. A project file stores a complete block for each
  declared readout, with no merged overrides. The settings editor shows one
  control where all readouts share a value, and lets the researcher edit one
  readout separately. Readouts can have different units. A ratio can subtract
  its baseline while an intensity uses fractional change.
- **One canonical type per choice.** The TOML reader accepts the earlier
  shorthand names, such as `baseline = "constant_subtract"`, and normalizes
  them. Python code sees one type. Reading and writing live together in
  `settings`, with a round-trip test for every section.
- **Seconds and hertz in files.** The desktop can display minutes and cycles
  per minute. Entry units, exact decimal parsing and comment-preserving
  rewriting wait until people edit settings files by hand in minutes.
- **Schema and identity.** Each settings file declares
  `schema = "oscarkit.settings"` and an integer `schema_version`. A newer version
  is an error. An older one migrates in memory, and writing always uses the
  current version. The settings identity is `s1:`
  followed by the SHA-256 of canonical JSON. Canonical JSON sorts keys, tags
  variants, writes floats with `float.hex()` and includes the schema version.
  Exports record the identity for each readout, so a reader can group results
  by settings.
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

Working now: steps 1, 2 and 4 without guidance, step 5 for peaks and part of
step 7 run inside `analyze`. `estimate_spectrum` repeats steps 1 and 2 on its
own. R1 folds it into `analyze`.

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
| Draw without recomputing | Results carry the corrected samples, the baseline curve, the detector input, segment ranges and runs, excluded spans, resolved thresholds, events, cycles, plateau states and the spectrum with its bands and search range | R1, R3, R5 |
| Explain a blank where it appears | Every unavailable group has a `Status` with a description and a detail | R1 |
| Stay responsive | Pure functions on immutable inputs, safe in worker threads and processes. A request for baseline and support alone while a bound is dragged. The [budgets](#performance-budgets) below. | R1, D2 |
| Reuse and discard results correctly | A computation identity: the observation key, a data identity, the settings identity and the rule versions. The data identity is a hash of the times, values, mask, sampling interval and unit. The desktop caches results by it and draws only results that match the current request. | D1 |
| Recompute only what changed | Each draft edit identifies the affected observations | R2b |
| Use the same words everywhere | Labels, units and help from the two catalogs, and the status descriptions | R2 |

## Results

- **Records shared by both detectors** (R1):
  - A segment record holds its native index range, runs and status. It also stores the resolved thresholds: range limits, reversal threshold, up and down thresholds and initial state.
  - An event record holds the detector, kind, segment, native sample index, time and value. It also holds the threshold, confirmation time, censoring and cycle.
  - A cycle record holds the bounds, peak time and value, trough level, amplitude, crossing times, durations, slopes and status. Cycles rejected at an excluded span are included.
  - Plateau state records and timing interval records complete the set.
  - Unavailable fields are `None`.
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

Next (R2b): MetaFluor recognition moves to `_metafluor`, which returns the
same mapping a user could type. The generic reader holds no acquisition
vocabulary, and row classification becomes its own tested function.
`Recording.from_arrays` serves Python users. A new acquisition format is
listed as supported only with a verified mapping and manufactured example
files.

## Projects and curation

**Three kinds of file.** Source recordings are read-only, and re-import is an
explicit operation with a reconciliation report. Curated decisions are saved
atomically: windows, exclusions, sample exclusions, notes and settings.
Generated outputs, such as exports and caches, are reproducible from the
other two and are never read back as inputs.

**Layout** (R2b). The single fixed recording folder works now.

```text
<project>/
    project.toml          identity, schema version, readout declarations, metadata fields
    settings.toml         complete settings per readout
    recordings.csv        one row per recording: ID, source file, declared metadata
    recordings/<recording_id>/
        recording.toml    source provenance, time origin, sampling interval, column mapping
        samples.csv       normalized samples: time_s, then one <channel>|<roi> column per signal
        marks.csv  windows.csv  exclusions.csv  sample_exclusions.csv  notes.csv
    .oscarkit/            lock, revision and save journal
```

Text files open in a spreadsheet and diff in version control. Normalized
samples stay in the project, so it reopens after the source file moves.
Display preferences live in the user's configuration folder, keyed by
project.

| Curation record | Scope and rule | Status |
| --- | --- | --- |
| Window | One recording. Its bounds apply to all ROIs. | Working |
| Exclusion | A recording, a window, an ROI throughout a recording, or an ROI in one window, with one specific reason. A recording, window and ROI are included when no exclusion covers them, for every readout. A narrower scope never re-includes what a broader one excludes. | Working for an ROI in one window; R2b adds the others |
| Sample exclusion | A closed time span on one recording, for named readouts and ROIs, with a reason. Its times stay fixed when a window moves. | R2b |
| After-gap rule | Expands to sample exclusions after every acquisition gap on the full recording | R7 |
| Note | Free text at any scope. A window's boundary note is one. Notes never change inclusion. | Boundary note working; R2b adds the rest |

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
[project tests](../../tests/test_project.py) exercise interruptions and
conflicts.

**Re-import.** `preview_reimport` reports added, missing and ambiguous ROIs. A
replacement source is staged only with explicit matches for uncertain ROIs,
and decisions move with their ROI. Working.

**Single user.** One person edits a project at a time, and the lock prevents a
second writer. Formal review records, signatures, reviewer queues and history
by person are deferred until a named need
([lab feedback](decisions.md#lab-feedback-that-could-change-the-design)).

## Exports

Working: `export_results` writes `features.csv`, `events.csv` and
`manifest.json` for one or more observations into a new folder. The script and
the inspector share it.

Next (R2c), export schema version 1:

| File | One row per | Content |
| --- | --- | --- |
| `features.csv` | Observation | Key, units, settings identity, a status for each group, and the values. An excluded observation appears with its reason and no values. |
| `events.csv` | Event | Key, detector, kind, segment, native index, source row, time, value, confirmation time, censoring, cycle |
| `cycles.csv` | Cycle | Key, detector, segment, bounds, amplitude, crossings, durations and status. Rejected cycles are included. |
| `inventory.csv` | Planned observation | Key, labels and metadata, inclusion, exclusion scopes and reasons (project exports) |
| `data_dictionary.csv` | Column | Name, unit, group, availability rule and definition, from the column catalog |
| `manifest.json` | Export | Schema versions, package version and source-control revision, settings and identity per readout, rule versions, source digests, sample ranges and excluded spans per observation, row counts |

Tables are UTF-8 CSV in seconds and hertz, with `repr` floats, empty cells
for unavailable values and `true` or `false`. Large tables may be compressed
as `.csv.gz`. An export rejects a repeated observation key. A folder is
written under a temporary name and renamed when complete. Folder names are
never reused. Exports are the storage format for results; in-memory result
objects are not.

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
| Exceptions derive from `OscarKitError`: `SettingsError`, `ReaderError`, `ProjectError` with `ConflictError`, and `DataError`. Warnings derive from `OscarKitWarning`. | R2b. Readers and projects raise `ValueError` subclasses now. |
| Semantic versioning for the package, an integer schema version for each file type, and a version for each numerical rule | Rule versions working for peaks |
| Deprecated names keep working for two minor releases | |

A script should read as directly as the desktop works. This is the target for
R2.

```python
import oscarkit as ok

rec = ok.read_workbook("recording.xlsx", recording_id="rec01")
obs = rec.observation("R1", "ratio", window=(15.0, 555.0))
result = ok.analyze(obs, ok.load_settings("settings.toml"))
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
| Data identity, rule-set identity and a result cache | The desktop rebuild (D1) |
| A `steps` argument for partial requests | The first support-only request while a bound is dragged (D2) |
| Entry units, exact decimal parsing and comment-preserving TOML writes | People edit settings files by hand in minutes |
| Plan binding and named snapshots that verify a confirmed membership | A downstream analysis depends on a confirmed export population |
| A long-format feature table with catalog versions | A downstream script needs one |
| An edit protocol with descriptions | An edit-history view |
| ROI families with parent links and roles | The family view, or an adopter's ROI roles |
| Ratios computed from two channels | A project needs a ratio the instrument did not export |
| Concerns with categories and dispositions | Researchers need to track problems separately from notes |
| Savitzky–Golay and spline baselines; plateau modes beyond relative range and absolute | An adopter asks for one |
| A converter for the prototype's project layout | The prototype's adoption (V2). It is written first in the prototype. |
| Parallel batch and a disk cache | A measured batch is too slow |
| A plug-in registry and entry points | A second package adds methods |

## Performance budgets

These targets are proposed for a named lab machine. Measure file reading,
computation and drawing separately. Record the machine, library versions,
workload and median wall time.

| Operation | Budget |
| --- | --- |
| `analyze` with default steps, 300 samples | median 30 ms |
| `analyze` with default steps, 20,000 samples | median 300 ms |
| Serial export of 1,000 observations of 300 samples | 60 s |
| Open a project of 50 recordings, with samples loaded on demand | 1 s |
| Inspector selection to the first drawn trace, cached or with one new calculation | 100 ms or 500 ms |
| Longest block of the inspector's main thread during background work | 50 ms |
