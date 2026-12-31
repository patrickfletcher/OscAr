# Architecture

Purpose: define library boundaries, data flow, file formats and the reasons behind them.
Read when: implementing or restructuring a feature, or checking whether a change fits the design.
Update when: a boundary, an interface promise, a file format or a reason changes. Field lists, defaults and module inventories live in the code.

The headless library computes each measurement. Scripts, exports and the
inspector consume the returned results. The [method contract](methods.md)
defines the calculations.

## Scope

Version 1.0 covers the [route from recording to comparison](../project.md#purpose-and-useful-outcome)
for a biologist, a colleague measuring the same samples in Python, and a lab
exporting a project for analysis. [Decisions](decisions.md) holds what is
open, parked and out of scope.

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
| Methods stay separate | Spectra and detectors are separate evidence. Their agreement is descriptive and never a gate. |
| Initialize once | Protocol marks define initial windows on import. Reopening a saved project restores the decisions it contains. |
| Errors for misuse, statuses for data | Invalid settings or a malformed file raise an exception. A value the data cannot support returns a status with a reason. |
| Names and definitions | The [settings catalog](../../src/oscarkit/_settings_fields.py) supplies the editor. The [column catalog](../../src/oscarkit/_columns.py) supplies headers and the data dictionary. Generate reference tables from them. |

## Layers

Keep a flat package with one private module per method. Add a module when
its first caller exists.

- Numerical modules import neither files, exports nor Qt.
- `results` says what every result holds. `compute` composes the steps.
- `io` turns a source into a recording. `project` and `session` own curation,
  the draft and saves. The file codec and the draft share the project state
  without importing each other.
- `export` writes returned results.
- `desktop` uses only the public API. The library works without it.

The core needs NumPy and SciPy. Optional extras add workbook engines and the
desktop, loaded where they are used. A [package test](../../tests/contracts/test_package.py)
checks that importing `oscarkit` loads no Qt, plotting library or pandas.

## Data model

**Sampling interval.** It belongs to the recording, and every observation has
one. The library infers it from the full time axis as the
[largest group of similar steps](methods.md#sampling-interval-windows-and-segments). A recording without one needs a
declared value. It is never a setting. The source clock keeps a nonzero first
sample.

**Windows.** A window is a closed interval shared by every region of interest
(ROI) in its recording. Bounds keep their entered values. A window lies inside
the recording and holds at least one sample. No sample belongs to two. A
protocol mark inside a window needs `allow_mark_crossing`, which records that a
valve change can precede solution arrival. The inspector sets it on an
explicit bounds edit.

**ROIs.** They come from the source columns. Curated parent links make a forest.

**Observation.** One readout of one ROI in one window is the input of one
measurement. Inclusion, reasons and condition labels stay with curation, so
renaming a condition leaves every value unchanged.

**Readout.** It names a source channel. A ratio exported by the instrument is a
channel, because recomputing it from intensities can give different values. A
project uses one unit per readout and converts nothing.

## Settings

- **Two scopes, no merging.** Sampling, support, spectrum and agreement are
  shared. Baseline, detector input and detector settings belong to a readout,
  because readouts have different units. No field appears in both.
- **Defaults are implementation defaults:** no baseline, smoothing, floors or
  bridges, and the longest segment. They make no scientific choice.
  Recommending a preset needs [evidence for its use](../scientific-practice.md#this-projects-practice).
- **Notes travel with values.** Each section can say why it was chosen. A
  comment in a file would be lost by the editor.
- **Settings identity** hashes one readout's resolved values and leaves out
  notes, so results group by what was computed.
- **Two kinds of problem.** A fault in the settings alone raises an error. A
  problem that depends on the observation, such as a band above the Nyquist
  frequency, becomes a status. `check_settings` warns the editor in advance.
- **Files use seconds and hertz.** The desktop converts for display.

## Computation

`analyze` runs these steps in order.

1. **Baseline** on the window's retained samples, then the correction.
2. **Support**: segments, the measured segments and the reference segment.
3. **Reference spectrum** on the reference segment, before detector smoothing.
4. **Detector input** for each measured segment. A guided cutoff uses that
   segment's own spectrum.
5. **Detectors**, with thresholds resolved and stored per segment.
6. **Excluded spans**: reject cycles that cross one, clip plateau states and
   subtract the overlap from durations.
7. **Summaries and timing**, per segment, pooled and on the reference segment.
8. **Agreement** between the reference timing and the adaptive peak.

Later steps accept the support record, so none refits the baseline. Detector
preparation is separate from detection, so a threshold change reuses one
prepared input. A step whose input is unavailable names that step.

A project export runs serially. An unexpected exception becomes status
`ERROR` for that observation and the others continue.

**Request keys.** `Draft.request_key` identifies a result by its observation,
bounds, settings identity, interval, samples and exclusions. Match the source
record too, because renaming a file changes provenance while every sample matches.

## Results

- Values with one availability rule share one `Status`. Counts form their own
  group, so zero events is a measurement. See the [groups](methods.md#availability-and-statuses).
- A status is stable text with a description, and a detail explains the
  instance. Adding one is a minor change. Renaming one is a major change.
- A partial upstream result carries forward as a qualification, such as a count
  of samples without a baseline.
- `ObservationResult.features()` returns the exported row, so a script and an
  export agree.

## Readers

- Readers never drop, sort, fill or move samples, except the rows before a
  clock reset. Report each reset and every non-numeric cell.
- Times are finite and increasing. They may fall only where the clock
  restarts near zero, within 1.5 median steps. Any other fall is an error.
- The time unit is declared or recognized from a header, never guessed.
- Marks keep their source row, time and label. A mark at a sample's time
  keeps its own row.
- A row that could be a mark or a measurement is reported with the others like
  it. One convention and per-row exceptions resolve them, saved with the
  source digest.
- Provenance keeps the requested and the resolved columns. Re-import matches
  ROIs by name and asks when names are missing.

### Adding a source

Name readers by input type and keep acquisition software names in private
recognizers. The same file format can hold several layouts.

1. Start with an explicit column mapping.
2. If the layout needs special treatment, collect representative files and a
   verified column and row assignment.
3. Manufacture a small example that distinguishes it from an ordinary table.
4. Add a private recognizer that resolves the layout. The common reader still
   applies row choices and checks the clock.

Every source becomes the same recording. If signals have different clocks,
establish how to align them first. A reader never interpolates silently.
Image frames need extraction work outside this scope.

### Bringing in ROI geometry

- **Match a box by the source ROI number** in the original heading, even when
  columns were mapped by position. Reject a match when channels disagree, a
  source ROI maps to several IDs, or a header is repeated, malformed or empty.
- **Derive boxes from the saved headings** on each open. A trace without a box
  stays usable, and a box without a signal adds no observation.
- **Outlines come from a MetaFluor `.RGN` file** that the researcher pairs with
  the workbook. Identical locations recur between acquisitions, so every
  matched box needs a polygon with the same number, corner and extents. One
  mismatch rejects the attachment. [Manufactured cases](../../tests/contracts/test_roi_outlines.py)
- Outlines have their own source record. Measurements ignore them.

## Projects and curation

**Three kinds of file.** Sources are read-only. Curated decisions are saved
atomically. Generated outputs can be reproduced and are never read back.

```text
<project>/
    project.toml              identity, readouts, metadata fields
    settings.toml             shared sections and one set per readout
    recordings.csv            one row per recording, with inclusion and metadata
    raw/<recording>/<code>/   protected copies of the original files
    recordings/<recording>/
        recording.toml        provenance, import issues, clock, mapping, outlines
        samples.csv, marks.csv
        windows.csv, rois.csv, window_rois.csv, sample_exclusions.csv
    .oscarkit/                lock, revision and save journal
```

Text files open in a spreadsheet and diff in version control. Each decision
sits in the row of the thing it describes. The normalized samples let a project
reopen after its source moves. Display preferences stay on the computer.

- **Protected inputs.** Capture the bytes that were decoded, so a workbook
  changed before saving cannot become the source of earlier measurements. A
  save adds files under `raw/` and never replaces one. Never rebuild a source
  from samples or search for a file by name. [Archive tests](../../tests/contracts/test_archive.py)
- **One draft, one revision.** A draft holds settings and curation for every
  recording, with undo across them. A save locks the project, checks the
  opened revision, stages the files and journals the replacement. Reopening
  recovers an interrupted save. An outside change is a conflict that keeps
  both versions. [Project tests](../../tests/contracts/test_project.py)
- **Pending parents.** The size check is derived from current boxes and links,
  never saved. `Draft.planned()` omits those ROIs.
- **Import issues belong to the recording.** Replacing the source replaces them.
  An absent report differs from an empty one.
- **Reopening preserves the saved sampling interval.** A new inferred value
  carries `interval_rule = "grouped"` in `recording.toml`. Check an untagged
  inferred value against the old 6 ms rule. Flag it when today's inference
  differs or needs a declaration. Changing it is an undoable recording edit,
  because it can move after-gap exclusions. A declared interval survives
  re-import by default. [Saved clock check](../../tests/contracts/test_project.py)
- **One person edits at a time.** Freeze an analysis by exporting it. The export
  carries a copy of its settings and curation.

## Exports

Every export writes to a temporary folder, renames it on completion and never
reuses a name. The data dictionary defines each column.

| File | One row per |
| --- | --- |
| `features.csv`, optionally `features.xlsx` | Planned observation. An exclusion keeps its row and reason, with blank values. |
| `inventory.csv` | Every observation, including ROIs awaiting parent review |
| `events.csv`, `cycles.csv`, `states.csv`, `points.csv` | Returned event, cycle (including rejected), plateau state or supplementary point |
| `segments.csv`, `timing_intervals.csv` | Segment, or crossing interval at segment and pooled scope |
| `spectra.csv`, on request | Frequency bin |
| `manifest.json`, `data_dictionary.csv`, `project/` | Versions, settings, sources and sample ranges; column definitions; the saved decisions |

- **The inventory and manifest cover the same keys.** The feature table omits
  ROIs awaiting parent review and includes explicit exclusions. Match on `recording_id`, `window_id`,
  `roi_id` and `readout_key`. [Export checks](../../tests/integration/test_project_export.py)
- **A display filter never narrows an export.** A project export needs a saved
  revision, and preview values never enter it.
- **Preserve text exactly.** Prefixing a cell to protect it in Excel would
  change what scripts read for IDs and labels such as `+/+`. The workbook uses
  literal text cells instead.
- **Original files stay out,** even with samples requested. A workbook can hold
  unrelated information.

## Public API and conventions

The supported interface is what `oscarkit` re-exports and what its documented
public modules list in `__all__`, such as `oscarkit.settings`. Everything else
stays private until a script needs it.

- Functions are verbs and types are nouns. Units appear in names: `start_s`,
  `cutoff_hz`, `n_cycles`. Fractions have unit `1`.
- Public signatures are typed without `Any`, with numpydoc docstrings that
  state units and statuses.
- Exceptions derive from `OscarKitError` and warnings from `OscarKitWarning`.
- **Compatibility.** Before 1.0 a rename keeps no alias. From 1.0, deprecated
  names work for two minor releases. Settings, project and export files carry
  no format version yet, so treat files from development builds as disposable.
  [When that changes](decisions.md#open-decisions) is open.

## Adding a method

Method sets are closed and typed. A new baseline, estimator or detector needs:

1. A settings variant with field metadata.
2. A private module, and a named rule in the method contract.
3. Its statuses and its catalog columns.
4. A [known-answer test](../../CONTRIBUTING.md#tests) and a control that exposes a plausible error.
5. A public guide.

## Performance budgets

A typical project holds about 20 recordings gathered over months, each with
up to a few dozen ROIs, one or two readouts and a few windows. The
[desktop benchmark](../../tests/desktop/benchmark.md) measures these. Compare
revisions on the same machine and workload.

| Operation | Budget |
| --- | --- |
| `analyze` with default steps, 300 samples | median 30 ms |
| `analyze` with default steps, 20,000 samples | median 300 ms |
| Serial export of 1,000 observations of 300 samples | 60 s |
| Open a project of 50 recordings | 1 s |
| Inspector selection to the first drawn trace, cached or with one new calculation | 100 ms or 500 ms |
| Longest block of the inspector's main thread during background work | 50 ms |
