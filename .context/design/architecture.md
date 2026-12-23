# Architecture

Purpose: describe the design OscarKit is built to: layers, data model, settings, computation, results, readers, projects, exports and what the desktop needs from the library.
Read when: implementing or restructuring a package feature, or judging whether a change fits the design.
Update when: a design decision is made or reversed, or a planned part lands and its status changes.

The headless library computes every number. Scripts, project exports and the
desktop consume its returned results. Most remaining parts are adapted from
the prototype ([how a port is done](reproduction.md#how-a-port-is-done)).
Each part below is marked **Working**, **Next** with its
[roadmap](../roadmap.md) slice, or **Deferred** with the need that would
justify it. The [method contract](methods.md) holds the numerical rules, the
[decision register](decisions.md) holds the open choices, and the
[glossary](../../docs/glossary.md) holds the terms. This document uses those
terms.

## Scope

| Kind | Content |
| --- | --- |
| Users | The biologist who recorded the data, working in the desktop. A colleague who scripts the same measurement in Python. A lab that exports a set of recordings for analysis. A typical project holds about 20 recordings gathered over months. |
| Version 1.0 | Excel and CSV import. Projects of many recordings, with windows, ROI parents, inclusion decisions and notes. Baseline correction. A reference spectrum with fixed bands and an adaptive peak. Detector smoothing that is off, fixed or spectrum-guided. Peak and plateau detectors with cycle records and summaries. Event–spectrum agreement. Exports with a data dictionary. The desktop over the same API, with live settings preview, and a manufactured starter. It reproduces the prototype's core measurements ([reproduction target](reproduction.md)). |
| After the desktop | Further feature inspection, relationship plots and mixed-effects model results ([scoped later](decisions.md#questions-with-a-later-trigger)) |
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
| Qualification differs from availability | Support flags describe a value and never remove it. Examples are `enough_adjacent_intervals`, band tiers, edge flags and censoring. |
| Curation is data | Windows, inclusion decisions, sample exclusions and notes are saved records with a scope and a reason. Settings hold no recording identities. |
| Record why | A window note, an exclusion reason and a settings note say why a choice was made. Exports carry them. |
| Methods stay separate | Spectra and detectors are separate evidence. Their agreement is descriptive and never a gate. |
| Initialize once | Protocol marks define initial windows on import. Reopening a saved project restores the decisions it contains. |
| Errors for misuse, statuses for data | Invalid settings or a malformed file raise an exception. A value the data cannot support returns a status with a reason. |
| One source for each name | Two catalogs in code define every setting and every export column with its label, unit and description. Export headers, the data dictionary, guide tables and desktop labels come from them. |

## Layers and modules

Keep a flat package with one private module per method. Add a module when
its first caller exists.

| Module | Responsibility | Status |
| --- | --- | --- |
| `model` | Time base, recording, ROI, window, readout, observation key and observation | Working. Curation stays on the recording and window tables. |
| `settings` | Settings sections, validation, TOML reading and writing, settings identity, field metadata | Working. The reader and writer share a field catalog and resolve settings per readout. |
| `results` | `Status` and every public record a calculation returns, from `ObservationResult` down to the detector, spectrum, baseline and support records | Working. One module says what a result holds. |
| `compute` | `analyze` and the public step functions | Working for the complete per-observation calculation. It imports no export code. |
| `_rules` | Named numerical tolerances | Working |
| `_support`, `_analysis_support`, `_baseline`, `_spectrum`, `_filters`, `_detect`, `_timing`, `_summaries`, `_agreement` | One method each | Working. The support record keeps the native runs shared by these steps. |
| `io` | Mapped-table reader for Excel and CSV, with typed source provenance | Working. `_metafluor` recognizes tables and reads [ROI boxes and outlines](#bringing-in-roi-geometry). |
| `export` | Column catalog and feature row (in `_columns`), feature, event, cycle and spectrum tables, data dictionary and manifest | Working. The catalog supplies the export headers, feature projection and dictionary. |
| `project`, `session` | Project folder (`_project_files`), curation records and the project state (`_curation`), the draft with undo, saves, re-import and project export | Working for multiple recordings with one recoverable save. The file codec and the draft share the project state without importing each other. |
| `desktop/` | Qt-free view model, Qt widgets, background jobs, display preferences and plot style | Working. The [desktop design](desktop.md#working-now) describes the available controls. |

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
| `TimeBase` | Source sample times in seconds on the acquisition clock, the elapsed-time origin (first sample or clock reset) and the recording's sampling interval | Working |
| `Recording` | Recording ID, time base, one signal column per channel and ROI, protocol marks with source rows, and source provenance | Working |
| `SourceInfo` | File name and SHA-256, reader and version, sheet, the requested and resolved column selection, time unit, and the source row of every sample | Working. A typed selection retains requested and resolved column addresses and source row conventions. |
| `Roi` | ROI ID and label from the source columns, and an optional parent from the project's ROI table | Working |
| `Window` | Window ID, closed bounds in seconds, condition label, notes, permission to cross a protocol mark, and its inclusion with a reason | Working |
| `ReadoutSpec` | Readout key, label, source channel and unit. A ratio exported by the instrument is a channel. Recomputing it from intensities can give different values. Every recording in a project uses one unit for each readout: a project refuses a recording whose known unit differs, and converts nothing. | Working. Ratios computed from two channels are deferred. |
| `ObservationKey` | Recording, window, ROI and readout | Working |
| `Observation` | The key, the window's sample times and values, a sample-exclusion mask, the recording's sampling interval, the unit and the native index of the first sample | Working |

**Sampling interval.** The interval belongs to the recording, and every
recording and observation has one. The library infers it once from the full
time axis with the prototype's rule ([method contract](methods.md#rules)). A
declared value can override it at import, and a recording without a single
most common step needs one. It is never a setting. The source clock is
preserved, including a nonzero first sample. The elapsed origin supports an
elapsed-time display.

**Windows.** A project recording has at least one named window. The draft
accepts explicit windows or [initializes them from marks](workflow.md#windows-from-protocol-marks).
A window is a closed interval shared by every ROI in its recording. A sample belongs when `start_s <= t <= end_s`, compared exactly.
Bounds keep their entered values, and moving a bound onto a sample is an
explicit editing step. A valid window starts before it ends, lies inside the
recording and holds at least one sample. No sample belongs to two windows of
one recording. A protocol mark strictly inside a window needs
`allow_mark_crossing` on that window. The inspector sets this flag on an
explicit bounds edit because a valve change can precede solution arrival.
Scripts supply the flag directly. `Draft.set_window(window, *related)`
validates the combined edit and keeps one undo entry.
For adjacent exposures, the editor shows which window holds the sample at the
shared edge. On a 30 s grid where the second exposure starts at 60 s, the first
window ends at 30 s.

**ROIs.** ROIs come from the source columns. The project's ROI table can give
an ROI a parent, so ROIs form a forest. A top-level ROI has no parent. Parent
links are curated. The [desktop review](desktop.md#optional-roi-map) uses box
sizes and enclosure as prompts. Roles and automatic assignments remain open.

**Observation.** An observation is the numerical input of one measurement:
one readout of one ROI in one window. `build_observation(recording, window,
roi_id, readout, excluded=mask)` slices the recording and a full-recording
exclusion mask. At this lower level, `window=None` selects the whole
recording. Draft measurements require an existing window ID.
`Observation.from_arrays` serves array users; without a key it uses
`adhoc/all/trace/signal`. Inclusion decisions and their reasons stay with
curation. Labels such as a window's condition never enter a calculation, so
renaming one leaves every value unchanged. Exports find source rows from the
recording's provenance by native index.

## Settings

Working. The file stores shared sections under `project` and one set of processing sections under `readouts.<key>`. The same resolver supplies scripts and the inspector. The [settings tests](../../tests/contracts/test_settings.py) pin the demo preset identity and check two different baseline corrections.

| Section | Scope | Holds | Default |
| --- | --- | --- | --- |
| `sampling` | Project | Gap limit in sampling intervals; widest bridge in seconds; tolerance for counting irregular steps | 1.5 intervals; no bridges; 1.2 s |
| `support` | Project | Which segments the detectors measure (`longest_segment` or `all_segments`); adjacent intervals needed for `enough_adjacent_intervals` | longest segment; 2 |
| `spectrum` | Project | Estimator; detrending; target range, named fixed bands and the primary band; cycles at a band's lower edge for the minimum, limited and strong support tiers; minimum samples per cycle for the adaptive search | Hann periodogram; mean removed; no target, no bands, `primary`; 2, 3 and 5; 5 |
| `agreement` | Project | Harmonics compared; tolerance in resolution cells | 1, 2, 3; 0.5 |
| `baseline` | Readout | Method and its parameters (`polynomial`, `anchored_butterworth`); correction (`none`, `subtract`, `fractional`); where fits split | no baseline; no correction; never split |
| `detector_input` | Readout | Smoothing (`off`, `fixed` with a cutoff, `spectrum_guided` with a multiplier of the segment's peak and a cap as a fraction of the Nyquist frequency); range percentiles; minimum range; crossing interpolation | off, with a guide of 4 × the peak capped at 0.8; 0–100; 0; on |
| `peak` | Readout | Reversal fraction, minimum reversal, span level | 0.35; 0; 0.5 |
| `plateau` | Readout | Threshold method, up and down thresholds | relative range; 0.5; 0.4 |

- **Shared and per-readout sections.** The question, the sampling rules and
  the support rule are the same for every readout of a project. Processing
  differs by readout, because readouts can have different units. A ratio can
  subtract its baseline while an intensity uses fractional change, and a
  detector floor is in the detector signal's units. A settings file holds the
  project sections once and one set of readout sections for each declared
  readout. `ReadoutSettings` holds the same sections for one readout, so each
  field is declared once. `analyze` takes it, or project settings, which it
  resolves by the observation's readout. Resolution merges nothing, because no
  field appears in both scopes. The prototype uses the same split.
- **Notes.** Each section can carry a short `note` that says why its values
  were chosen. The settings editor shows it beside the section, and exports
  copy it. A note replaces a comment in a hand-edited file, which the desktop
  would not preserve.
- **One canonical type per choice.** Each section has one type, and the
  file has one form. Reading and writing live together in `settings`, with a
  round-trip test for every section.
- **Seconds and hertz in files.** The desktop can display minutes and cycles
  per minute. Entry units and exact decimal parsing wait until people edit
  settings files by hand in minutes.
- **No format version, and an identity.** A settings file holds its sections
  and an optional `based_on`, with no format version. An unknown key is an
  error that names it, so a file from an earlier development build fails
  clearly. Users track their own versions with Git or the section notes. The
  settings identity is `s1:` followed by the SHA-256 of canonical JSON for one
  readout's resolved settings. Canonical JSON sorts keys, tags variants,
  writes floats with `float.hex()` and leaves out notes. Exports record the
  identity for each readout, so a reader can group results by settings.
- **Field metadata.** Each field carries a label, unit, range, help text and
  an advanced flag. The settings editor, the loader's error messages and the
  settings reference in the guides use it.
- **Defaults are implementation defaults.** No baseline, no smoothing, zero
  floors, the longest segment and no bridges. They make no scientific choice
  for the researcher. Detector floors are literal values in the detector
  signal's units. Automatic noise-based thresholds and cohort-wide threshold
  policies are deferred. The prototype's settings values stay with the
  prototype. The settings must still express them exactly.
- **Presets** are named settings files shipped as package data and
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

The support record from `find_support` holds the baseline and the selected
native runs. Both `estimate_spectrum` and `prepare_detector_input` accept
this record. `prepare_detector_input` estimates the reference spectrum and
returns it with the prepared input, so `analyze` computes each step once.
Each measured segment supplies its own timing search range and optional
guide, from that segment's spectrum. Under the default `longest_segment`
policy the reference segment is the only measured segment, so no other
spectrum is estimated. Pooled timing uses the reference range. Each segment
records its smoothing cutoff.

**Step functions** stay public for scripts and tests. Each later step accepts
the support record, so none refits the baseline. Examples are `fit_baseline`,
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

| Need | Library provision | Status |
| --- | --- | --- |
| Draw without recomputing | Results carry the corrected samples, the baseline curve, the detector input, segment ranges and runs, excluded spans, resolved thresholds, events, cycles, plateau states and the spectrum with its bands and search range | Working. The inspector shows [selected runs and exclusions](../../docs/peaks.md#check-an-interruption) and [plateau states](../../docs/peaks.md#inspect-plateau-states) from the same returned results. |
| Explain a blank where it appears | Every unavailable group has a `Status` with a description and a detail | Working |
| Stay responsive | Pure functions on immutable inputs, safe in worker threads. The [budgets](#performance-budgets) below. | [Measured on Windows](../../tests/desktop/benchmark.md) |
| Reuse and discard results correctly | `Draft.request_key` returns a `RequestKey`: the observation key, the window bounds, the settings identity, a source digest of the window's native offset, source rows, times and values, the sampling interval and a digest of the sample exclusions and inclusion. An excluded observation has a key even when its ROI lacks the readout's channel. The desktop matches the key and the observation's source information before reuse. A renamed file can have identical samples and a different export filename. The prototype uses a similar key with a generation counter, and clears its cache when settings change. | Working in the library and desktop model |
| Reuse trace results | Keep current requests available and reuse recent measurements by key. Recompute an older observation from its immutable inputs on demand. | [Bounded history](desktop.md#background-computation-and-stale-results) in the desktop model |
| Inspect saved observations | The same planned observations and measurement API supply [Features and Diagnostics](desktop.md#project-views) and export. The sortable table and plots in window order share the scalar cache for the opened revision. | Working for raw mean, corrected window spread and mean crossing interval from either detector |
| Locate recurring processing problems | [Shared diagnostics](desktop.md#choosing-features-and-diagnostics) group cached observations by status and recording. Feature availability stays independent. | Working in the desktop model. Display is next. |
| Use the same words everywhere | Labels, units and help from the two catalogs, and the status descriptions | Working |

## Results

- **Records shared by both detectors** (working). The prototype's records
  are the model. The field names follow the
  [landmark measures](../../docs/glossary.md#landmark-measures). The export schema fixes the column names. Unavailable fields are
  `None`.

  | Record | Fields |
  | --- | --- |
  | Segment | `segment`; `start`, `stop` (half-open native indices); `start_s`, `end_s`; `runs`; `status`; `analyzed_duration_s`; the applied smoothing, `cutoff_hz`, `guide_status` and `search_range_hz`; `lower`, `upper` (range limits); `reversal_threshold` (peak); `up_threshold`, `down_threshold`, `initial_state` (plateau) |
  | Event | `detector` (`peak` or `plateau`); `kind` (`maximum`, `minimum`, `up`, `down`); `segment`; `sample` (native index); `time_s`; `value`; `threshold`; `confirmed_s`; `censored`; `cycle` |
  | Cycle | `detector`, `segment`, `cycle`, `start_s`, `end_s`, `peak_s`, `peak_value`, `trough_level`, `amplitude`, `up_s`, `down_s`, `trough_to_trough_s` (peak), `up_to_up_s` (plateau), `up_to_down_s`, `down_to_up_s`, `down_to_up_status`, `outside_span_s` (peak), `up_to_down_fraction`, `max_slope`, `min_slope` (signal units per second), and `status`. Each segment keeps its rejected cycles separately. |
  | State (plateau) | `segment`; `state` (`high`, `low`, `unknown`); `start_s`, `end_s`; `left_censored`, `right_censored` |
  | Timing interval | `detector`; `crossing` (`up` or `down`); `segment` of the first cycle; `first_cycle`, `second_cycle`; `first_peak_s`, `second_peak_s`; `start_s`, `end_s`; `status`, which gives the reason when a break, an excluded span or a rejected cycle separates the two cycles. The export adds its scope, segment or pooled. |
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
- **`ObservationResult`** holds the observation, its resolved settings and
  the results of every step.
- **`ObservationResult.features()`** returns the row that the export writes.
  The column catalog builds it, so a script and an export always agree.

## Readers

Working: `read_workbook` opens original MetaFluor `.xls` and edited `.xlsx`
files without Excel, using `xlrd` and `openpyxl`. `read_csv` applies the same
column mapping. The [import guide](../../docs/import.md) describes their use.

- Readers never drop, sort, fill or move samples, except the rows before a
  clock reset. A trailing sample with an odd step stays and is reported. Times
  must be finite and increasing. They may fall only where the clock restarts
  near zero, within 1.5 median steps between rows. The rows before the last
  restart are left out, a restart row without values records the reset, and
  the import reports it. A reset row before the first sample causes no fall,
  so it is read like any other row. Any other fall raises `ReaderError` with
  the row. A non-numeric signal cell becomes `NaN` and is reported. An
  infinite value raises an error.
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

### Source types and responsibilities

Choose the import path by what the source contains. The same Excel or CSV
format can hold several layouts. The same layout can occur in both formats.

| Source | What OscarKit needs | Where it belongs |
| --- | --- | --- |
| Traces in memory | Times in seconds and values by channel and ROI on one clock | `Recording.from_arrays` serves scripts. Keep original sample order. |
| A table of measured traces | Time column and unit, at least one signal, and a channel and ROI for each signal | `ColumnMapping` takes names or one-based positions. A header is optional. |
| A known table layout | A recognizable arrangement of headings and optional acquisition information | A private recognizer resolves the layout before the common table reader selects rows. MetaFluor is the current example. |
| A file accompanying measured traces | An explicit match to the acquisition and its signal identities | Optional ROI outlines have their own source record. |
| Image frames without measured traces | A clock, channel order, ROI masks and a defined way to measure the pixels | Future extraction work. Its sampling, units and measurement choices need independent checks before creating a recording. |

Keep the [recording](#data-model) as the common input to curation and
analysis. Resolve the sampling interval on import. Preserve
native sample indices, missing values, source identities and units. If a new
source has different clocks for its signals, establish how to align them
before import. A reader must never silently interpolate them.

**Where to add a source.** Start with an explicit mapping. If the layout
needs special treatment, collect representative files and a verified column
and row assignment. Make a small manufactured example that distinguishes
it from an ordinary table. An unrecognized layout still needs a mapping.
A new file format for already measured signals can have its own decoder.
It can build the same recording without manufacturing spreadsheet rows.

- `io` decodes tables, resolves explicit mappings and asks a private
  recognizer about known layouts. Both paths produce a resolved
  `_Layout`. The common reader applies row choices, checks the clock and
  builds the recording and source record. `column_mapping` can replay
  the selection by name or position.
- `_metafluor.table` owns the heading patterns, wavelength and ROI headers, local
  ROI assignment and the tests for acquisition mark conventions. Keep the
  conventions when a researcher maps a subset of the columns. Deciding
  whether a row can be a mark requires the full original row. A lone value
  in the second column can be a measurement in an ordinary table.
- `_metafluor.regions` reads the optional text file with recorded outlines.
  Keep new vendor formats separate from the common reader. Add a registry
  only when several recognizers need a choice among them.

### Bringing in ROI geometry

**Workbook boxes.** `resolve_roi_bounds(recording)` returns one `RoiBounds`
per uniquely matched signal ROI. `_metafluor.table` reads the source ROI number
from each original signal heading and the location and size from its
corresponding header. Use the saved headings even when a researcher mapped
columns by position or gave an ROI a different ID. Reject a match if
channels disagree, the same source ROI maps to multiple IDs, or the header
is repeated, malformed or has a nonpositive size. A local ID assigned to
a sole ratio is insufficient.

The saved project already retains the headings and headers. Derive the boxes
from that single source on reopen and from the replacement on re-import.
Keep both identifiers and the top-left location, width and height in pixels.
The [map](desktop.md#optional-roi-map) uses an ellipse when only a box is known.
Size and reported area cannot establish an outline or a parent ROI. A box
without a signal adds no observation. A trace without a box remains usable.

**Recorded outlines.** `read_roi_outlines` decodes a MetaFluor text
`.RGN` file into `RoiOutlines`. Each line contains numbered fields separated
by commas. Support the observed records with explicit vertices, types 3 and
5 in field 0 and two zeros in field 3. Field 6 is a vertex count followed
by integer x and y pairs. Check that the minimum coordinates match field 2.
Treat field 7 as a candidate source ROI number. Line order is unreliable.
Check each polygon against the image dimensions when supplied. The furthest
ROI pixel cannot establish the image size.

The researcher confirms that the workbook and region file belong together.
Identical locations can recur in different acquisitions. On attachment,
re-import and reopen, require at least one unique workbook match. For every
resolved box require a polygon with the same source number, top-left pixel
and inclusive extents (`max - min + 1` on both axes). Reject the attachment
if any such check fails. Keep shapes without a signal in the source record
alone. The [manufactured cases](../../tests/contracts/test_roi_outlines.py)
include reordered columns and polygons, a one-pixel mismatch and a missing header.

`Draft.set_roi_outlines` replaces or clears `Recording.roi_outlines`.
The optional `[roi_outlines]` section in `recording.toml` keeps the vertices,
coordinate convention, optional image dimensions, filename, SHA-256 digest,
reader and reader version independently of the trace source. A matched
`RoiBounds.vertices_px` gives the map the original polygon. The observation
and measurement key depend on the measured signals and curation alone.

## Projects and curation

**Three kinds of file.** Source recordings are read-only, and re-import is an
explicit operation with a reconciliation report. Curated decisions are saved
atomically: windows, inclusion decisions, sample exclusions, notes and
settings. Generated outputs, such as exports, are reproducible from the other
two and are never read back as inputs.

The [metadata editor](../../docs/import.md#enter-recording-metadata)
calls `Draft.edit_metadata` once. It adds or removes project fields and
updates text by recording ID. `Draft.pending_changes()` compares the
field list even if every cell is blank. Values and field declarations use
the existing project and export tables. The [Cohort tab](desktop.md#project-views)
keeps visible columns, grouping and the choice of a biological unit
separate from saved metadata. [Protocol](workflow.md#protocol-order-in-recording-metadata)
is derived in both recording tables.

**Working layout.** Project tables use seconds and OscarKit's names. They
carry no format version, and a project from an earlier development build is
disposable. An export copies the saved decisions and omits the raw files.

```text
<project>/
    project.toml              identity, readout declarations, metadata fields
    settings.toml             project sections, and one set of readout sections per readout
    recordings.csv            one row per recording: ID, source file, include, reason, notes, declared metadata
    raw/<recording_id>/<file_code>/<filename>   protected capture of the original file
    recordings/<recording_id>/
        recording.toml        source provenance, import issues, time origin, sampling interval, column mapping, optional ROI outlines
        samples.csv           normalized samples: time_s, then one <channel>|<roi> column per signal
        marks.csv             protocol marks with their source rows
        windows.csv           window_id, condition, start_s, end_s, include, notes, reason, allow_mark_crossing
        rois.csv              roi_id, label, parent_id, include, reason, notes
        window_rois.csv       window_id, roi_id, include, reason, notes
        sample_exclusions.csv spans and after-gap rules for named readouts and ROIs, with reasons
    .oscarkit/                lock, revision and save journal
```

Text files open in a spreadsheet and diff in version control. Each decision
sits in the row of the thing it describes. Normalized samples stay in the
project, so it reopens after the source file moves. Display preferences live
in the user's configuration folder, keyed by project.

| Decision | Saved in | Rule | Status |
| --- | --- | --- | --- |
| Recording inclusion | `recordings.csv` | Excluding a recording needs a reason | Working |
| Window bounds, condition and inclusion | `windows.csv` | The bounds apply to all ROIs. The notes say why the bounds are where they are. Excluding a window needs a reason. | Working |
| ROI parent and inclusion | `rois.csv` | Excluding an ROI excludes it in every window of the recording, with a reason | Working |
| ROI in one window | `window_rois.csv` | Excludes one ROI in one window, with a reason. An included ROI can have a note. | Working |
| Sample exclusion | `sample_exclusions.csv` | A closed time span, or a number of samples after every acquisition gap, for named readouts and ROIs, with a reason. Its times stay fixed when a window moves. | Working |

The four saved inclusion decisions apply to every readout. A narrower
scope never re-includes what a broader one excludes. The desktop can still
show excluded data for inspection. An included ROI can also await parent review.

`Draft.window_roi(window_id, roi_id)` returns the local decision alone.
The default is included. `Draft.exclude` preserves local notes.
Use `set_window_roi` to restore inclusion and clear the exclusion reason.
An included decision without notes or a reason needs no saved row.
An empty row would require a match for an otherwise removable ROI on re-import.

`Draft.set_roi_parents` edits only parent IDs across recordings. Validate the
complete set of links before recording one undo step. A repeated ROI ID
in another recording has its own assignment.

`RecordingDecisions.pending_roi_parents` derives [size checks](../../docs/import.md#check-roi-parents)
from matched boxes and current links. The check is independent of whether
an ellipse suggests a parent. It leaves saved inclusion and individual trace
inspection intact. `Draft.planned()` omits these ROIs across windows and
readouts. Pass `include_pending=True` to enumerate the inventory, including
observations awaiting review. Recompute after changes to source, links or inclusion.

`Recording.import_issues` belongs to the imported recording. Replacing the
source replaces the report. The project and its exported copy keep the
addresses and consequences of reader findings. The immediate `ImportResult`
retains raw text for unmapped headings and nonnumeric cells. An absent
report is distinct from an empty report, including on normalized inputs.

**Protected files.** The Excel, CSV and MetaFluor outline readers keep
the bytes they decoded. Capturing them on import prevents a workbook
changed before Save from becoming the source of earlier measurements.
`Recording.raw_filenames` lists the available files. Arrays and normalized
project copies can have no original files. Never reconstruct a source
from normalized samples or search for a file with the same name.

A new project stores the active originals as read-only files under
`raw/`. The first 16 hexadecimal characters of each file's SHA-256 digest
separate versions. Check the full digest in the project revision.
A later save can add files but cannot replace or delete a raw copy,
even during recovery. Re-import and undo can therefore change the active
source without losing the preceding bytes. **Save as project…** starts
a new archive with the active inputs. Verify archived files before export.
Exclude them even from exports with normalized samples because an entire
workbook can contain unrelated information. The [archive tests](../../tests/contracts/test_archive.py)
exercise these boundaries.

**Draft and save.** One project draft holds the settings and the curation of
every recording, with undo and redo across them. Each edit validates its
input and returns a new draft. `Draft.pending_changes()` compares the
starting or last saved decisions and settings with the current ones,
returning a `PendingChange` per field. **Save project** commits every changed file as
one revision. It takes a lock, checks the digests of the opened revision,
stages the files, and keeps a journal for replacing several files. Reopening
recovers an interrupted save. A file changed outside OscarKit since opening is
a conflict. The external bytes and the draft are both kept, and the draft can
be saved to a new folder. Closing with unsaved edits offers Save, Discard and
Cancel, and a failed save keeps the draft. Creating a project refuses an
existing folder, and adding a recording refuses an existing recording ID. The
[project tests](../../tests/contracts/test_project.py) exercise interruptions and
conflicts.

**Re-import.** `reimport_channel_keys` returns the channel keys that
`LayoutOptions` needs to read a replacement source. `preview_reimport`
reports added, missing and ambiguous ROIs. A replacement source is staged
only with explicit matches for uncertain ROIs, and decisions move with their
ROI. Working.

**Single user, no review records.** One person edits a project at a time, and
the lock prevents a second writer. Notes and reasons record what was done and
why. The researcher freezes an analysis by exporting it: the export carries
the results with a copy of the project's settings and curation. Review records,
signatures and history by person wait until real use shows that notes and
reasons are not enough.

## Exports

Exports are working. `export_results` writes returned measurements. `Project.export` and **Export project** use the same writer and saved revision. Every project row has an explicit window ID and bounds. Each observation table carries the window condition and all declared recording metadata in `metadata.<field>` columns.

In a project export the inventory and manifest cover the same observation
keys. Match on `recording_id`, `window_id`, `roi_id` and `readout_key`.
The feature table covers every inventory key with a blank `parent_review`,
including explicit exclusions. Both exclusions and pending decisions set
`included=false`. [Export checks](../../tests/integration/test_project_export.py)

| File | One row per | Content |
| --- | --- | --- |
| `features.csv` | Planned observation | Key, units, settings identity, a status for each group, and the values. An excluded observation appears with its reason and no values. |
| `features.xlsx` | Observation, only when requested | Same columns and rows as `features.csv`. Stream the same typed values to Excel, with literal text cells, native numbers and booleans, and blanks for missing values. |
| `events.csv` | Event | Key, detector, kind, segment, native index, source row, time, value, confirmation time, censoring, cycle |
| `cycles.csv` | Cycle | Key, detector, segment, bounds, amplitude, crossings, durations and status. Rejected cycles are included. |
| `spectra.csv` | Frequency bin, only when requested | Key, estimator, frequency in hertz, density and its unit. Scripts that reanalyze the reference spectrum request it; it is not needed to read the features. |
| `segments.csv`, `states.csv`, `points.csv`, `timing_intervals.csv` | Returned segment, plateau state, supplementary extremum or adjacent crossing interval at segment and pooled scope | Native addresses, landmark measures and statuses |
| `inventory.csv` | Every observation | Key, labels, metadata, inclusion, exclusion scopes and reasons. A populated `parent_review` gives the reason for withholding the row from measurement tables. The manifest records it too. |
| `data_dictionary.csv` | Column | Name, unit, group, availability rule and definition, from the column catalog |
| `project/` | Project export | A copy of `project.toml`, `settings.toml` and the curation tables at export time, and the samples when requested, so the export records the analysis it came from |
| `manifest.json` | Export | Package version and source-control revision, settings, identities and notes per readout, each recording's source once, sample ranges and excluded spans per observation, row counts |

Tables are UTF-8 CSV in seconds and hertz, with `repr` floats, empty cells
for unavailable values and `true` or `false`. Text cells hold the saved text
exactly, so a script, the manifest and the project copy agree. Frequency bins
stream into the spectrum table. An export rejects a repeated observation key. A project export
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
| Exceptions derive from `OscarKitError`: `SettingsError`, `ReaderError`, `ProjectError` with `ProjectConflictError`, and `DataError`. Warnings derive from `OscarKitWarning`. | Working for settings, source readers, recording data and project files. |
| Semantic versioning for the package. Files carry no format version until users need one; the package version and source-control revision in an export identify the code that wrote it. | Working for settings, projects and exports |
| From version 1.0, deprecated names keep working for two minor releases | Nothing is released, so a rename before 1.0 keeps no alias |

A script should read as directly as the desktop works. The source selection and per-readout settings use the same public entry points. This script measures the starter from its folder.

```python
import oscarkit as ok
from oscarkit.io import load_column_mapping

mapping = load_column_mapping("mapping.toml")
rec = ok.read_workbook("recording.xlsx", mapping, recording_id="rec01").recording
draft = ok.Draft.start(rec, ok.load_settings("settings.toml"))
measured = draft.measure("W2", "R1", "ratio")
if measured.result is not None:
    print(measured.result.features())
```

## Adding a method

Method sets are closed and typed. A new baseline, estimator or detector needs
these parts:

1. A settings variant with field metadata.
2. A private module, and a named rule in the method contract.
3. Its statuses and its catalog columns.
4. Known-answer tests, and a captured reference when the prototype has the method.
5. A public guide.

A plug-in registry waits until a second package needs to add methods.

## Deferred, with the need that would justify each

| Feature | Need |
| --- | --- |
| A version for each numerical rule, recorded with every result | Results are published, or another tool depends on exports from several package versions. Until then the package version and source-control revision identify the code. |
| Hashes of samples and the code version as result identity | A result cache shared between sessions or computers |
| A `steps` argument for partial requests, with `analyze` passing each step's result to the next instead of `prepare_detector_input` estimating the spectra | The first support-only request while a bound is dragged (desktop curation) |
| Entry units and exact decimal parsing | People edit settings files by hand in minutes |
| Plan binding and named exports that verify a confirmed set of observations | A downstream analysis depends on a confirmed export population |
| A long-format feature table with catalog versions | A downstream script needs one |
| An edit protocol with descriptions | An edit-history view |
| Explicit ROI roles | A project needs distinctions that [parent links](desktop.md#optional-roi-map) cannot express |
| Ratios computed from two channels | A project needs a ratio the instrument did not export |
| Review records and concerns | Real use shows that notes and reasons are not enough |
| Savitzky–Golay and spline baselines; plateau modes beyond relative range and absolute | An adopter asks for one |
| A converter for the prototype's project | The reproduction check. It is written in the prototype. |
| Parallel batch and a disk cache | A measured batch is too slow |
| Loading each recording's samples on first use instead of when a project opens | Opening a project misses its budget in the desktop benchmark |
| A plug-in registry and entry points | A second package adds methods |

## Performance budgets

A typical project holds about 20 recordings, each with up to a few dozen
ROIs, one or two readouts and a few windows. The
[desktop benchmark](../../tests/desktop/benchmark.md) measures reading,
computation and drawing separately on manufactured projects. It records the
machine, versions, workload, median wall times and longest pause. Compare desktop
response times with the prototype on projects of similar size. The target
is to match or improve on its times.

| Operation | Budget |
| --- | --- |
| `analyze` with default steps, 300 samples | median 30 ms |
| `analyze` with default steps, 20,000 samples | median 300 ms |
| Serial export of 1,000 observations of 300 samples | 60 s |
| Open a project of 50 recordings | 1 s |
| Inspector selection to the first drawn trace, cached or with one new calculation | 100 ms or 500 ms |
| Longest block of the inspector's main thread during background work | 50 ms |

## Similar tools

A research assistant read the documentation and source of nine tools, and two
published papers in full. The software was not run. The uv, pyBOAT
installation and Mesmerize statements were rechecked directly on the linked
pages. None of these sources sets a value that later work depends on.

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
