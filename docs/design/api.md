# OscAr Python package: public API design (draft 2)

Status: revised proposal after an independent review. The import name is not
decided; `pkg` is a placeholder in every sketch. Items marked **Open** are
listed in [section 15](#15-open-decisions).

The package replaces the retired MATLAB application. Scripts, batch jobs and
an optional desktop application call one API. The design draws on a working
Python prototype written inside a research project ("the prototype"), a small
first-pass rewrite and a retired MATLAB refactor. Examples use manufactured
data only: readouts `signal_a` and `signal_b`, ROIs `R1` to `R3`, windows
`w01` and `w02`.

## Central choices at a glance

1. **One computation path in a fixed order.** `pkg.analyze(observation,
   settings)` selects window samples, fits the trend, corrects, then finalizes
   measurement support on the corrected signal. Spectra and both detectors use
   that same support ([section 6.1](#61-pipeline-order)).
2. **Explicit, immutable inputs.** No import-time I/O and no module-level
   configuration. Data, settings, curation and results are frozen; arrays are
   read-only copies; mappings are frozen copies.
3. **Computation identity on every result.** A data identity (samples,
   exclusion mask, sampling cadence, unit), a settings identity, an
   algorithm-rule identity and the requested steps identify each computation.
   Caches, the desktop and exports match on it. Labels and curation metadata
   are separate records joined by `ObservationKey`.
4. **Availability separate from qualification.** Each independently available
   quantity has its own group and `Status`. Support qualifications (band
   tiers, supported cadence, edge flags) are separate fields. Unavailable
   scalars are `None`, array elements `NaN`, table cells empty. A count can be
   a measured zero.
5. **Prototype equivalence first.** Version 1.0 reproduces the prototype's
   numerical conventions as versioned algorithm rules, lists every intended
   difference, and compares reference outputs after dimensional
   normalization ([section 14](#14-porting-map-and-prototype-behavior-contract)).
6. **Exact window membership.** Closed bounds compared exactly, as the
   prototype does. Snapping a bound to a sample is an explicit editing action.
7. **Seconds are canonical.** Arrays, results, tables and canonical settings
   use seconds and hertz. Human-edited files declare an entry unit; conversion
   is exact, and the settings identity does not depend on the entry unit.
8. **Curation is data.** Bounds, exclusions with reasons, sample-exclusion
   rules, concerns and reviews are curation records. A snapshot exports a
   frozen observation plan and requires complete, identity-matched results.
9. **A small 1.0.** Observations, settings, `analyze`, serial batch, feature
   and event export, essential curation, a converter from the prototype, and a
   single-recording inspector. Sweeps, recurrence, parallel batch, plug-in
   registries and project-wide desktop views come later.

## Terms

| Term | Meaning in this API |
| --- | --- |
| Recording | One acquisition: one time axis, one or more channels, many ROIs |
| Channel | An acquired series per ROI as exported by the acquisition software |
| Readout | A signal analyzed per ROI, defined pointwise from channels |
| ROI | Region of interest; ROIs form a tree of parents and children |
| Window | A curated closed time interval of one recording with a condition label |
| Observation | One readout of one ROI in one window; key (recording, window, ROI, readout) |
| Cadence | The nominal sampling interval of a recording, inferred or declared |
| Segment | A maximal run of usable samples; missing values, long steps and unbridged exclusions end it |
| Support | The segments, samples, cycles or intervals behind a value |
| Exclusion | A curated decision with a reason that removes a recording, window, ROI or ROI-in-window |
| Sample exclusion | A curated time span, with a reason, whose samples are not observations for named readouts and ROIs |
| Footprint | The time span an excluded run removes from measurement, bounded by its native neighbors ([4.7](#47-exclusions-sample-exclusions-and-the-repair-footprint)) |
| Bridge | Bounded linear interpolation across a short excluded run, used only inside regular-grid steps |
| Concern | A recorded problem at a scope; it does not exclude data |
| Review | A signed record that a person inspected the evidence for a scope |
| Draft | Unsaved curation edits for one recording, with undo history |
| Plan | A frozen list of every observation to export, with inclusion, reasons and computation identities |
| Snapshot | A named, immutable export of a plan, its results, saved curation and settings |

## 1. Purpose, users and scope

The package measures recurring activity in fluorescence imaging time series:
readouts per ROI in curated windows, trend correction, power spectra with
explicit support rules, peak and plateau events, per-cycle measurements and
per-observation feature tables with provenance.

| User | Typical task | Entry points |
| --- | --- | --- |
| Script author | Analyze a few traces, compare settings | `pkg.analyze`, `pkg.compute` steps, `pkg.io.read_csv` |
| Batch user | Measure every saved observation of a project and export | `pkg.open_project`, `pkg.plan_observations`, `pkg.analyze_many`, `pkg.export_snapshot` |
| Desktop user | Inspect one recording, trim, exclude, review, preview settings | The `gui` extra, built on the Qt-free `pkg.app` layer |
| Downstream project | Convert saved prototype data, then use the stable API | `pkg.migrate.convert_legacy_project` |

**Version 1.0**

- Data model, readers for generic CSV and MetaFluor-style XLS exports.
- Settings schema, TOML files, exact identity.
- `analyze` with trend correction, spectra (with an optional sensitivity
  spectrum), both detectors, cycle summaries, edge timing and descriptive
  cadence-spectrum agreement.
- Serial batch, feature and event tables, export bundles.
- Essential curation: windows, exclusions, sample exclusions and rules,
  concerns, notes, reviews, drafts with undo, atomic saves, snapshots.
- A one-way converter from the prototype's saved project layout.
- A single-recording desktop inspector with editing and saving.

**Later (1.x), each for a named need:** settings sweeps, waveform
recurrence, parallel batch, a disk cache, public plug-in registries and
entry-point discovery, a read-only legacy project interface, project-wide
desktop views (recording list, review queue, cohort view), noise references,
periodic waveform methods and spatial comparisons.

**Out of scope:** image processing and ROI segmentation, acquisition control,
group statistics and mixed-effects models, automatic rhythm or detection
labels, recommended biological presets, multi-user editing, study-specific
reports.

## 2. Design principles

| Principle | Consequence for the API |
| --- | --- |
| One computation path | `analyze` is the only composition of steps. Batch, export and the desktop consume its results. |
| Explicit inputs | Every computing function receives its settings as an argument; the cadence travels in the observation. No defaults read files or environment variables. |
| No import-time effects | `import pkg` opens no file and imports neither Qt, matplotlib nor pandas. |
| Immutable values | Frozen dataclasses, read-only arrays, `FrozenMap` mappings. Edits return new values. |
| Native samples are the record | Steps never sort, drop or move observed samples. Regular-grid steps may interpolate within bounded limits and report how many values they filled. |
| Identity covers every numerical input | Data identity includes the cadence and the exclusion mask; settings identity covers every scientific choice; algorithm identity covers every versioned rule. |
| Labels are not inputs | Condition, ROI role, metadata, inclusion and review state travel in separate records joined by key, so they cannot change numbers. |
| Unavailable is not zero | Every value has an availability status. Unavailable scalars are `None`. |
| Qualification is not availability | Support tiers and "supported cadence" describe how well a measured value is supported; they never remove it. |
| Curation is data | Exclusions, rules and reviews carry scope, reason and author. Settings contain no recording identities. |
| Methods stay separate | Spectra and detectors are separate measurements; their agreement is descriptive. |
| Seeds are not decisions | Generated candidates (window bounds, ROI parents, sample anomalies) are suggestions until accepted. |
| Errors for misuse, statuses for data | Invalid settings or malformed files raise. A value the data cannot support returns a status. |

## 3. Package layout and dependencies

```text
src/pkg/
    __init__.py   facade re-exports; no I/O        py.typed
    rules.py      versioned algorithm rules and their identity
    errors.py     exceptions and warnings
    status.py     Status, StatusCategory, SupportTier
    units.py      TimeUnit, unit strings
    model/        FrozenMap, TimeBase, channels, readouts, ROIs, Recording,
                  Window, exclusions, footprints, Observation, identities, labels
    settings/     schema, per-readout resolution, TOML text codec, canonical
                  form, settings identity, presets (package data)
    results.py    result and record types
    compute/      support, filters, trend, spectrum, detect/, cycles, timing,
                  agreement, pipeline (analyze)
    features/     catalog and numerical tables (no I/O)
    curation/     curation state, edits, drafts, reviews, inventory rows
    batch.py      analyze_many, cache protocol, progress, cancellation
    io/           readers (CSV, MetaFluor), settings files, curation tables,
                  result-table writers, NPZ arrays
    project/      Project, transactions, plans, snapshots, importing
    migrate/      prototype settings and layout converter
    testing/      manufactured recordings with ground truth
    plotting/     style.py (PlotStyle, no plotting import); mpl.py (extra)
    app/          Qt-free inspector state and compute service
    gui/          PySide6 and pyqtgraph desktop (extra "gui")
```

| Layer | Owns | May import |
| --- | --- | --- |
| `rules`, `errors`, `status`, `units` | Rule versions, exceptions, statuses, units | standard library |
| `model` | Data types, `FrozenMap`, `ObservationKey`, `ComputationIdentity`, labels, footprints | `rules`, `errors`, `status`, `units`, numpy |
| `settings` | Settings types, text codec, canonical form, settings identity | `errors`, `units`, `decimal`, `fractions`, `tomllib`, `tomlkit` |
| `results` | Step results, records, measurement groups | `model`, `settings`, `status`, `units`, numpy |
| `compute` | Step functions and `analyze` | `model`, `settings`, `results`, `rules`, `status`, `units`, numpy, scipy |
| `features` | Feature catalog, numerical tables | `model`, `results`, `status`, `units` |
| `curation` | Curation state, edits, drafts, reviews, `InventoryRow` | `model`, `settings`, `rules`, `status` |
| `batch` | Serial orchestration, cache protocol | `compute`, `features`, `model`, `settings`, `results` |
| `io` | Every file read and write except project transactions | all layers above; optional `xlrd`, `pyarrow` inside functions |
| `project` | Project store, transactions, plans, snapshots | all layers above |
| `migrate` | Converter from the prototype | `project`, `io`, `settings`, `curation`, `model` |
| `plotting.style` | `PlotStyle` | standard library |
| `app` | Inspector state, compute service | `project`, `batch`, `curation`, `compute`, `plotting.style` |
| `gui` | Widgets | `app`, `plotting.style`, PySide6, pyqtgraph |

Rules:

1. Only `io`, `project` and `migrate` touch the file system. `settings`
   converts between text and objects; `io.settings_files` reads and writes
   files. Tables are written by `io.tables`, not by table objects.
2. Step functions return results without identity. `analyze` attaches one
   `ComputationIdentity` to the `ObservationResult` it assembles.
3. Only `gui` imports Qt. Nothing imports `app` or `gui` except `gui`.
4. No module performs I/O, reads environment variables or builds a mutable
   registry at import time. Optional dependencies load inside functions and
   raise `MissingDependencyError` naming the extra.
5. Import-linter contracts encode this table and run in continuous
   integration (CI).

## 4. Data model

### 4.1 Conventions

- Value classes are `@dataclass(frozen=True, slots=True, kw_only=True)`.
  Classes that hold arrays set `eq=False` and compare by identity; their
  keys and identities carry equality.
- `freeze(values)` copies into an owned buffer and clears `writeable`.
  Unpickling re-freezes, so worker processes cannot return writable arrays.
- Every mapping field is a `FrozenMap[K, V]`: an immutable, hashable,
  order-preserving copy. Constructors copy any mapping they receive.
- **Missing values:** an unavailable scalar is `None` in every Python object;
  an unavailable element of a float array is `NaN`; an unavailable table cell
  is empty. Zero always means a measured zero.
- **Units:** times in seconds (names end in `_s`), frequencies in hertz
  (`_hz`); no name ends in `_min`, which the prototype used for both
  "minutes" and "minimum". Signal units are strings such as `a.u.`, `ratio`,
  `1` (dimensionless), `a.u./s`, `a.u.^2/Hz`; an undetermined unit is
  `"unknown"`.

### 4.2 Time base and cadence

```python
@dataclass(frozen=True, slots=True, kw_only=True, eq=False)
class TimeBase:
    time_s: FloatArray                # finite, strictly increasing
    origin: TimeOrigin                # kind (source | first_sample | clock_reset | explicit),
                                      # source_offset_s, note
    cadence_s: float | None           # nominal sampling interval; None when unknown
    cadence_source: Literal["inferred", "declared", "unknown"]
    def index_range(self, start_s: float, end_s: float) -> slice: ...   # exact closed membership
    def gaps(self, max_gap_intervals: float) -> tuple[Gap, ...]: ...

def infer_cadence(time_s: FloatArray) -> float | None: ...   # rule cadence.modal@1
```

The cadence belongs to the **recording**, not the window: the prototype
infers it once from the full time axis and passes it to every observation.
Rule `cadence.modal@1` reproduces the prototype: the unique most frequent
positive step after rounding each step, expressed in minutes, to four
decimals; `None` when no unique mode exists. A cadence declared at import
(stored in `recording.toml`) overrides inference; the cadence is never an
analysis setting. Because steps depend on it, the cadence is part of every
observation's data identity ([4.8](#48-observation-identity-and-labels)).

### 4.3 Channels and readouts

A **channel** is what the acquisition software exported. A **readout** is a
pointwise function of channel samples at the same index. Anything that looks
across time, such as a fitted trend or a filter, is an analysis step.

```python
@dataclass(frozen=True, slots=True, kw_only=True)
class ChannelSpec:
    key: str                                   # "w1"
    label: str
    unit: Unit = "a.u."
    kind: Literal["intensity", "ratio", "unknown"] = "intensity"
    source: FrozenMap[str, str] = FrozenMap()  # reader provenance (column pattern, wavelength)

@dataclass(frozen=True, slots=True)
class FromChannel:
    channel: str

@dataclass(frozen=True, slots=True)
class Ratio:
    numerator: str
    denominator: str                           # |denominator| <= 1e-12 gives NaN, counted

@dataclass(frozen=True, slots=True, kw_only=True)
class ReadoutSpec:
    key: str                                   # "signal_a"
    label: str
    expr: FromChannel | Ratio
    unit: Unit                                 # unit before trend correction
```

A ratio already computed by the acquisition software is a channel of kind
`ratio`, read through `FromChannel`; recomputing it with `Ratio` can differ.
"Fraction of baseline" is `correction = "fractional"` in the trend settings,
with unit `"1"`.

### 4.4 ROIs

| Type | Fields (type) | Notes |
| --- | --- | --- |
| `Roi` | `roi_id` (str), `parent_id` (str or None), `label` (str), `role` (str), `geometry` (`Ellipse` or `Polygon` or None), `metadata` (`FrozenMap`) | Any nonblank identifier; `role` is project vocabulary such as "whole" or "subregion" |
| `RoiSet` | `rois` (tuple of `Roi`) | `get`, `roots`, `children`, `ancestors`, `descendants`, `depth`; unique IDs, existing parents, no cycles, any depth |
| `RoiPopulation` | `name`, `rule` (`roots`, `all`, `role`, `depth`), `role`, `depth` | Names the set that plans and exports cover |

Parent links are curated data. Geometry overlap only suggests parents
([section 9](#9-io)).

### 4.5 Recordings and traces

| Type | Fields (type) | Notes |
| --- | --- | --- |
| `ChannelData` | `spec` (`ChannelSpec`), `roi_ids` (tuple), `values` (FloatArray, samples x ROIs) | `NaN` = missing value |
| `ProtocolMark` | `time_s`, `label`, `source` (`reader` or `user`) | Marks are not samples |
| `SourceInfo` | `path` (project-relative), `sha256`, `reader`, `reader_version`, `options` (`FrozenMap`), `notes` (tuple) | Import provenance |
| `Recording` | `recording_id`, `timebase`, `channels` (`FrozenMap` of `ChannelData`), `rois`, `marks`, `metadata` (`FrozenMap`), `source` | `channel_values(channel, roi_id)`, `readout(spec, roi_id) -> Trace` |
| `Trace` | `key` (`TraceKey`: recording, ROI, readout), `timebase`, `values`, `unit`, `n_invalid` | `n_invalid` counts values the readout expression set to `NaN` |

`channel_values` raises `MissingDataError` when a channel has no column for an
ROI; planning reports that case before computing.

### 4.6 Windows and bounds

```python
@dataclass(frozen=True, slots=True, kw_only=True)
class Window:
    window_id: str
    start_s: float
    end_s: float                         # closed interval [start_s, end_s]
    condition: str = ""
    note: str = ""                       # why the bounds are where they are
    seed: tuple[float, float] | None = None   # generated candidate bounds, kept for audit

def window_slice(timebase: TimeBase, window: Window) -> slice: ...
def snap_to_sample(timebase: TimeBase, value_s: float,
                   direction: Literal["nearest", "previous", "next"]) -> float: ...
```

**Membership is exact** (rule `window.membership@1`): a sample belongs to a
window when `start_s <= t <= end_s`, with no tolerance, exactly as the
prototype compares. `window_slice` returns the half-open index slice of those
samples; no other module compares times to bounds. Dragged bounds keep their
raw values. Moving a bound onto a sample time is an explicit editing action
(`snap_to_sample`), used by the desktop's step-to-sample command.

Validation: `start_s < end_s`; both inside the recording span; at least one
sample; no sample in two windows of one recording; no window across a
protocol mark unless the edit records `allow_mark_crossing=True` with a note.

### 4.7 Exclusions, sample exclusions and the repair footprint

| Type | Fields (type) | Rules |
| --- | --- | --- |
| `Scope` | `recording_id`, `window_id`, `roi_id`, `readout` (each str or None) | Kind follows the fields: recording, window, ROI, ROI in window, observation |
| `Exclusion` | `exclusion_id`, `scope`, `reason`, `author`, `created_utc` | Scope is recording, window, ROI or ROI in window; never readout-specific |
| `SampleExclusion` | `exclusion_id`, `recording_id`, `start_s`, `end_s` (closed), `readouts`, `rois` (frozensets or None = all), `reason`, `author`, `created_utc`, `rule_id` | Time-based, so it can start before a window and end inside it |
| `AfterGapRule` | `rule_id`, `recording_id`, `samples` (int), `gap_intervals` (float = 1.5), `readouts`, `rois`, `reason`, `author`, `created_utc` | Expands on the full recording: offsets 0 to `samples - 1` after every step above `gap_intervals` x cadence |

- Effective inclusion of (recording, window, ROI) is true when no
  `Exclusion` covers it. It is the same for every readout. A narrower scope
  never re-includes what a broader scope excludes.
- Every exclusion and rule needs a specific nonblank reason.
- A readout-specific problem is a sample exclusion for that readout. If it
  covers a whole window, the observation reports `ALL_EXCLUDED`.

**Repair footprint.** For one observation with native samples `t[0..n-1]`,
take each maximal run of excluded samples at native indices `i..j` (rule
`footprint@1`):

- **Footprint:** the closed span `[t[max(i-1, 0)], t[min(j+1, n-1)]]`, from the
  native sample before the run to the native sample after it.
- **Bridgeable:** `0 < i` and `j < n-1`; samples `i-1` and `j+1` are retained
  (finite and not excluded); every native step from `i-1` to `j+1` passes the
  gap rule; and the width `t[j+1] - t[i-1]`, measured between those retained
  neighbors, is at most `sampling.bridge_max_s`.
- A missing (`NaN`) sample that is not excluded never joins a run. It ends a
  segment as missing data.

| Use | Rule |
| --- | --- |
| Segments | A bridgeable run joins the segments on both sides; any other run ends the segment |
| Regular-grid steps (spectral regularization, smoothing grid) | Interpolate linearly across a bridged run between its retained neighbors; filled values are counted and never reported as samples |
| Cycle rejection | A cycle with `start < footprint_end` and `end > footprint_start` keeps status `CROSSES_EXCLUSION` and leaves summaries |
| Timing intervals | Never join cycles across a footprint or a rejected cycle |
| Plateau states | A state that overlaps a footprint is split: the earlier part ends at the footprint start and is right-censored; the later part starts at the footprint end and is left-censored |
| Duration accounting | A segment's analyzed duration subtracts its overlap with footprints |

```python
@dataclass(frozen=True, slots=True, kw_only=True)
class Footprint:
    start_s: float
    end_s: float
    first_excluded: int                  # native index i
    last_excluded: int                   # native index j
    bridgeable: bool
    exclusion_ids: tuple[str, ...]       # joins to reasons; not a numerical input
```

### 4.8 Observation, identity and labels

```python
@dataclass(frozen=True, slots=True, kw_only=True, order=True)
class ObservationKey:
    recording_id: str
    window_id: str
    roi_id: str
    readout: str                         # str(key) == "rec01/w01/R1/signal_a"

@dataclass(frozen=True, slots=True, kw_only=True, eq=False)
class Observation:                       # numerical inputs only
    key: ObservationKey
    time_s: FloatArray                   # window samples (exact closed bounds)
    values: FloatArray                   # uncorrected readout; NaN = missing or invalid
    excluded: BoolArray
    footprints: tuple[Footprint, ...]
    cadence_s: float | None              # the recording's cadence
    unit: Unit
    data_id: str                         # "d1:" + SHA-256, see below

    @classmethod
    def from_arrays(cls, time_s: ArrayLike, values: ArrayLike, *,
                    cadence_s: float | None, unit: Unit = "a.u.",
                    key: ObservationKey | None = None,
                    excluded: ArrayLike | None = None) -> Observation: ...

@dataclass(frozen=True, slots=True, kw_only=True)
class ComputationIdentity:
    data_id: str                         # "d1:..."
    settings_id: str                     # "s1:..." of the readout's resolved settings
    algorithm_id: str                    # "a1:..." of the rule versions the steps use
    steps: frozenset[Step]

@dataclass(frozen=True, slots=True, kw_only=True)
class ObservationLabels:                 # never read by calculations
    key: ObservationKey
    condition: str
    window_start_s: float
    window_end_s: float
    roi_parent_id: str | None
    roi_role: str
    readout_label: str
    metadata: FrozenMap[str, str]        # declared project metadata fields only

def build_observation(recording: Recording, window: Window, roi_id: str,
                      readout: ReadoutSpec, *,
                      sample_exclusions: Sequence[SampleExclusion] = (),
                      rules: Sequence[AfterGapRule] = ()) -> Observation: ...
def observation_labels(recording: Recording, window: Window, roi_id: str,
                       readout: ReadoutSpec) -> ObservationLabels: ...
```

`data_id` hashes, with a format version: the sample count, `time_s` and
`values` as little-endian float64 (one canonical `NaN` bit pattern), the
exclusion mask, the cadence (`float.hex` or `none`) and the unit. These are
every numerical input of an observation. Window bounds, the readout
definition, exclusion identifiers and reasons, labels and inclusion are not
inputs; they reach results only through the samples and mask, or through
joinable records. `from_arrays` without a key uses
`ObservationKey(recording_id="adhoc", window_id="all", roi_id="trace",
readout="signal")`. Its `cadence_s` has no default: pass a value, `None`, or
`infer_cadence(time_s)`.

### 4.9 Missing samples, gaps and exclusions

| Situation | Representation | Effect on measurement |
| --- | --- | --- |
| Missing value at a recorded time | `NaN` | Ends a segment; never filled outside regular-grid steps |
| Step above `max_gap_intervals` x cadence | No samples; `TimeBase.gaps()` lists it | Ends a segment |
| Shorter delay | Samples at recorded times | Same segment; regular-grid steps interpolate across it and count filled values |
| Excluded sample | Value kept; `excluded` true | Not an observation; bridged or segment-ending per [4.7](#47-exclusions-sample-exclusions-and-the-repair-footprint) |
| Marker row in a source file | `ProtocolMark` | None |
| Invalid readout value | `NaN`, counted in `Trace.n_invalid` | Same as a missing value |
| Unknown cadence | `cadence_s is None` | Steps that need a cadence report `UNKNOWN_SAMPLING_INTERVAL` |

Times are never `NaN`; readers reject nonfinite or non-increasing times with
the row number.

## 5. Settings model

Settings hold method choices only: no recording identities, exclusion counts,
display options or file names.

### 5.1 Sections

| Section | Field (type = default) | Meaning |
| --- | --- | --- |
| `sampling` | `max_gap_intervals` (float >= 1 = 1.5) | The one gap rule: a longer step ends a segment for support, spectra and detectors |
| | `bridge_max_s` (float >= 0 = 0) | Widest bridgeable excluded run, measured between retained neighbors; 0 disables bridges |
| `support` | `policy` (`longest_segment` or `all_segments` = `longest_segment`) | Which segments the detectors measure; the spectrum always uses the reference segment |
| | `minimum_intervals` (int >= 1 = 2) | Adjacent intervals in one run that qualify cadence as supported |
| `baseline` | `trend` (variant = `none`) | `none`; `polynomial(degree 0-2)`; `anchored_butterworth(anchor_degree=2, transition_hz, order=3, grid_interval_s=None, max_interpolation_gap_s, edge="gustafsson")`; `savitzky_golay(degree=2, span_s, max_gap_s)`; `smoothing_spline(transition_hz, max_gap_s)` |
| | `correction` (`none`, `subtract`, `fractional` = `none`) | `fractional` is `(F - B) / B` with unit `"1"`; any correction needs a trend |
| | `split` (`never`, `at_breaks`, `when_excluded` = `never`) | Where separate trend pieces are fitted ([6.1](#61-pipeline-order)) |
| `spectrum` | `estimator` (`hann_periodogram` or `dpss_multitaper(time_halfbandwidth=1.5, tapers=2)`) | Primary estimator |
| | `sensitivity_estimator` (estimator or None = None) | Optional second spectrum on the same support |
| | `detrend` (`none`, `constant`, `linear` = `constant`) | Applied to the regular grid |
| | `target`, `primary` (`Band(low_hz, high_hz)` or None) | Fixed bands; with both, `slow` and `fast` are derived; requires `target.low < primary.low < primary.high < target.high` |
| | `minimum_cycles` (float > 0 = 2) | A fixed band is eligible when support duration x lower edge reaches this |
| | `minimum_samples_per_cycle` (float >= 2 = 5) | Upper edge of the adaptive peak search only |
| `detector_input` | `smoothing` (`off`; `fixed(cutoff_hz, order=2)`; `spectrum_guided(multiplier=4, nyquist_fraction=0.8, order=2)`) | Detector-only low-pass; never feeds spectra |
| | `range_percentiles` ((float, float) = (0, 100)) | Range anchors for both detectors |
| | `minimum_range` (float >= 0 = 0) | A segment whose percentile range is at most this is not analyzed |
| | `interpolate_crossings` (bool = True) | Crossing times interpolated inside the adjacent sample pair |
| `peak` | `reversal_fraction` (0 < x < 1 = 0.35), `minimum_reversal` (>= 0 = 0), `active_level` (0 < x < 1 = 0.5) | Reversal threshold and half-height-type active span |
| `plateau` | `threshold_method` (= `relative_range`), `up` (= 0.5), `down` (= 0.4) | Mode-specific rules in [5.2](#52-detector-thresholds-by-mode) |
| `agreement` | `harmonics` (increasing positive ints = (1, 2, 3)), `half_cells` (float > 0 = 0.5) | Descriptive cadence-spectrum comparison and near-edge flag |

```python
@dataclass(frozen=True, slots=True, kw_only=True)
class ReadoutSettings:                  # one readout, fully resolved, hashable
    sampling: SamplingSettings = SamplingSettings()
    support: SupportSettings = SupportSettings()
    baseline: BaselineSettings = BaselineSettings()
    spectrum: SpectrumSettings = SpectrumSettings()
    detector_input: DetectorInputSettings = DetectorInputSettings()
    peak: PeakSettings = PeakSettings()
    plateau: PlateauSettings = PlateauSettings()
    agreement: AgreementSettings = AgreementSettings()

@dataclass(frozen=True, slots=True, kw_only=True)
class AnalysisSettings:                 # one settings file
    defaults: ReadoutSettings = ReadoutSettings()
    overrides: FrozenMap[str, ReadoutOverride] = FrozenMap()   # readout -> section -> field -> value
    based_on: str = ""                  # preset name and version; provenance only
    entry_time_unit: TimeUnit = TimeUnit.SECOND
    def for_readout(self, readout: str) -> ReadoutSettings: ...
```

The prototype stored range percentiles, the range floor and crossing
interpolation once per detector, and kept separate gap limits for spectra and
detectors, using the smaller. Here each is one field. Trend methods that
resample keep their own `max_interpolation_gap_s`, because it limits the
trend fit, not segment support.

### 5.2 Detector thresholds by mode

Plateau thresholds are resolved per segment from the detector input, where
`lower` and `upper` are the `range_percentiles` and `range = upper - lower`
(rule `detect.plateau@1`):

| Mode | Up threshold | Down threshold | Valid settings |
| --- | --- | --- | --- |
| `relative_range` | `lower + up * range` | `lower + down * range` | `0 <= down <= up <= 1` |
| `absolute` | `up` | `down` | finite, `up >= down` |
| `mean_offset` | `mean + up * range` | `mean - down * range` | `up >= 0`, `down >= 0`, either may be larger |
| `median_offset` | `median + up * range` | `median - down * range` | as `mean_offset` |
| `median_absolute` | `median + up` | `median - down` | as `mean_offset`; for example `up=0.1, down=0.2` is valid |

In every valid case the resolved up threshold is at least the resolved down
threshold.

- **State rules.** The initial state is high when the first value is at or
  above the up threshold, low when at or below the down threshold, else
  unknown. An upward crossing occurs at sample `k` when the state is not high
  and `x[k] > up`, or `x[k] == up` and `x[k-1] < up`; a downward crossing is
  symmetric; upward is tested first. Repeated values at a threshold do not
  alternate state. A crossing out of the unknown state is censored.
- **Range floor.** A segment whose range is at most `minimum_range` reports
  `BELOW_MINIMUM_RANGE`, with zero events. The exception is `absolute` mode
  with `minimum_range = 0`, which analyzes flat segments, so a constant level
  can be fully high or fully low with censored states.
- **Cycles.** Consecutive uncensored upward crossings with exactly one
  uncensored downward crossing between them.
- **Peak detector** (rule `detect.peak@1`): reversal threshold
  `max(minimum_reversal, reversal_fraction * range)`; an extremum is confirmed
  when the signal moves strictly beyond it; equal extrema keep the first
  sample; terminal candidates are censored; a cycle runs between consecutive
  confirmed minima with exactly one confirmed maximum between; height is the
  maximum minus the mean of the two minima; the active span runs between the
  first and last samples at or above `trough + active_level * height`, and is
  unavailable when it reaches either cycle end. Flat segments report
  `BELOW_MINIMUM_RANGE`.

**Invariance claims are limited.** A map `x -> a*x + b` with `a > 0` leaves
events, cycles and statuses unchanged, up to rounding at exact ties, for the
peak detector when `minimum_reversal = 0` and `minimum_range = 0`, and for the
`relative_range`, `mean_offset` and `median_offset` plateau modes when
`minimum_range = 0`. `median_absolute` is invariant to offsets only;
`absolute` to neither. Positive floors break scale invariance.

### 5.3 Per-readout overrides

`for_readout(key)` starts from `defaults` and applies that readout's override
section by section. A named field replaces the default. For variant fields
(`trend`, `estimator`, `smoothing`), naming `method` or `mode` replaces the
variant; naming only parameters merges into the default variant, and a
parameter the variant lacks is an error. The result is validated as a whole.
Each readout has its own settings identity.

### 5.4 Defaults and presets

Defaults are conservative implementation choices: no trend, no smoothing,
the longest segment, no bridges, no sensitivity spectrum. They are not
scientific recommendations. Presets are versioned TOML files shipped as
package data (`library-defaults@1`, `prototype-compatible@1` for
comparisons, `demo@1` for manufactured examples), loaded only through
`load_preset(name)`. A settings file may record `based_on` for provenance.

### 5.5 Validation

| Problem depends on | Examples | Outcome |
| --- | --- | --- |
| Settings alone | Wrong type, out-of-range value, plateau mode rule, band order, missing trend parameter, correction without a trend, unknown key, unsupported schema version | `SettingsError` naming the TOML path, at construction or load |
| The cadence or the data of one observation | A fixed band above Nyquist, too little duration for a band's lower edge, an empty adaptive search range, a fixed detector cutoff at or above Nyquist, a segment too short for the filter | A status on that band or branch; other bands and branches still compute |
| A missing guide | Spectrum-guided smoothing without a supported spectral peak | Unfiltered detection (the prototype's fallback), recorded as `smoothing_applied = "unfiltered_no_guide"` |

`check_settings(settings, cadence_s)` lists cadence-dependent problems as
warnings so the editor can show them early; it never blocks computation.

### 5.6 TOML format

```toml
schema = "pkg.settings"
schema_version = 1
time_unit = "min"             # time values in minutes; frequencies in cycles per minute
based_on = "demo@1"

[sampling]
max_gap_intervals = 1.5
bridge_max = 0.0

[baseline]
trend = { method = "polynomial", degree = 0 }
correction = "subtract"

[spectrum]
estimator = { method = "hann_periodogram" }
target_period = [1.0, 10.0]   # bands are entered as period ranges
primary_period = [2.0, 5.0]

[detector_input]
smoothing = { mode = "off" }

[peak]
reversal_fraction = 0.35

[plateau]
threshold_method = "relative_range"
up = 0.5
down = 0.4

[readouts.signal_b.baseline]  # per-readout override: only what differs
correction = "fractional"
```

### 5.7 Exact numbers and settings identity

1. **Reading.** `tomllib` parses numbers as `decimal.Decimal`
   (`parse_float=Decimal`). Time and frequency values convert exactly with
   `fractions.Fraction` (minutes x 60, cycles per minute / 60, periods
   inverted exactly) and are rounded once to float64. That float is the
   computation input. Python callers pass floats in SI units directly.
2. **Canonical form** (rule `settings.canonical@1`). JSON with sorted keys;
   variants tagged by `method` or `mode`; enums as values; tuples as arrays;
   integers as integers; every float as `float.hex()`; the schema version
   included. `based_on`, the entry unit, comments and display options are
   excluded.
3. **Identity.** `settings_id = "s1:" + SHA-256(canonical bytes)`. Two
   settings objects have the same identity exactly when every computation
   input is the same float. The entry unit cannot change it: `0.5` minutes
   and `30` seconds both become `30.0`.
4. **Writing.** `io.save_settings` rewrites the file with `tomlkit`.
   Unchanged values keep their original text and comments. A changed value is
   written in the file's unit as the shortest decimal that loads back to the
   identical float, and the writer verifies this by reloading.
5. **Guarantee, tested as a property:**
   `settings_id(load(dump(s, unit=u))) == settings_id(s)` for `u` in seconds
   and minutes.

### 5.8 Versioning

`schema_version` is an integer independent of the package version. A newer
version is an error. An older version migrates in memory through chained pure
functions and emits `SettingsMigrationWarning`; writing always uses the
current version.

## 6. Computation API

### 6.1 Pipeline order

`analyze` runs these steps in this order. The order matches the prototype,
which fits the trend on the window and prepares measurement support only after
correction.

1. **Window samples.** `window_slice` selects samples with exact closed
   bounds. Sample exclusions and expanded rules give the mask; footprints
   follow from it ([4.7](#47-exclusions-sample-exclusions-and-the-repair-footprint)).
2. **Trend-fit support.** Retained samples (finite and not excluded). With
   `baseline.split = "never"`, one fit spans the whole window, so it can span
   measurement breaks: a step longer than `max_gap_intervals` that the trend
   method's own `max_interpolation_gap_s` still allows. With `"at_breaks"`,
   separate pieces are fitted on the blocks that the gap and bridge rules
   define on the uncorrected signal. `"when_excluded"` reproduces the
   prototype: pieces only when the observation has excluded samples. A piece
   with fewer samples than its method needs gets no trend.
3. **Correction.** Corrected values are `NaN` at missing, excluded, untrended
   and zero-denominator samples.
4. **Measurement support**, finalized on the corrected values: segments from
   the gap and bridge rules; the policy selects measured segments; the
   reference segment is the longest by native duration, the earlier on a tie.
5. **Reference spectrum** on the reference segment's regular grid, with the
   primary and optional sensitivity estimators, fixed bands and peaks.
6. **Smoothing guides.** For spectrum-guided smoothing, each measured
   segment's own spectrum supplies its adaptive peak; the cutoff is
   `min(multiplier * peak, nyquist_fraction * Nyquist)`. A segment without a
   peak is detected unfiltered.
7. **Detector input.** Per measured segment: regrid, filter, map back to
   native times. Values outside measured segments are `NaN`.
8. **Detectors.** Both state machines run per segment with per-segment
   thresholds.
9. **Footprints.** Reject crossing cycles, clip plateau states, subtract
   footprint overlap from durations.
10. **Summaries** per detector ([7.4](#74-measurement-groups)).
11. **Timing** per segment, then the aggregate, then the reference segment
    ([7.6](#76-timing-per-segment-aggregate-and-reference)).
12. **Agreement** between the reference segment's timing and the reference
    spectrum's adaptive peak.

Spectra and both detectors receive the same `SupportResult`, so the
cadence-spectrum comparison uses the same samples.

### 6.2 Step functions

Steps live in `pkg.compute`, take model and result objects, and return
results **without** identity (rule 2 in [section 3](#3-package-layout-and-dependencies)).

```python
def fit_trend(obs: Observation, baseline: BaselineSettings,
              sampling: SamplingSettings) -> BaselineResult: ...
def measurement_support(obs: Observation, corrected: BaselineResult,
                        sampling: SamplingSettings, support: SupportSettings) -> SupportResult: ...
def estimate_spectrum(obs: Observation, corrected: BaselineResult, support: SupportResult,
                      settings: SpectrumSettings, *, segment: int | None = None,
                      estimator: Estimator | None = None) -> SpectrumResult: ...
def prepare_detector_input(obs: Observation, corrected: BaselineResult, support: SupportResult,
                           settings: DetectorInputSettings, *,
                           guides: FrozenMap[int, SpectrumResult] = FrozenMap()) -> DetectorInput: ...
def detect_peaks(prepared: DetectorInput, settings: PeakSettings) -> DetectorResult: ...
def detect_plateaus(prepared: DetectorInput, settings: PlateauSettings) -> DetectorResult: ...
def summarize_detector(result: DetectorResult, support: SupportResult) -> DetectorSummary: ...
def edge_timing(result: DetectorResult, prepared: DetectorInput, support: SupportResult,
                spectrum: SpectrumResult, settings: SupportSettings) -> TimingResult: ...
def spectral_agreement(timing: TimingResult, spectrum: SpectrumResult,
                       support: SupportResult, settings: AgreementSettings) -> AgreementResult: ...
```

Inputs are never modified; outputs are frozen. A step whose input is
unavailable returns its result type with `UPSTREAM_UNAVAILABLE` and a detail
naming the upstream step. Detector kernels see one segment at a time; segment
ownership belongs to `measurement_support`. Both detectors read the shared
fields from `prepared.settings`, so they cannot disagree.

### 6.3 `analyze` and computation identity

```python
class Step(StrEnum):
    BASELINE = "baseline"
    SPECTRUM = "spectrum"
    SENSITIVITY_SPECTRUM = "sensitivity_spectrum"
    EVENTS = "events"              # both detectors and their summaries
    TIMING = "timing"
    AGREEMENT = "agreement"

DEFAULT_STEPS = frozenset({Step.BASELINE, Step.SPECTRUM, Step.EVENTS,
                           Step.TIMING, Step.AGREEMENT})

def analyze(observation: Observation, settings: ReadoutSettings | AnalysisSettings, *,
            steps: Collection[Step] = DEFAULT_STEPS,
            cancel: CancelToken | None = None) -> ObservationResult: ...
def computation_identity(observation: Observation, settings: ReadoutSettings | AnalysisSettings,
                         steps: Collection[Step] = DEFAULT_STEPS) -> ComputationIdentity: ...
```

`analyze` resolves `settings.for_readout(observation.key.readout)`, adds
prerequisite steps, runs the pipeline and attaches one
`ComputationIdentity` to the `ObservationResult`. `computation_identity`
returns the same identity without computing, so the desktop, caches and plans
can match results cheaply. `analyze` raises only for invalid settings
(`SettingsError`), malformed input (`DataError`) or cancellation
(`Cancelled`); every data-dependent limitation is a status.

### 6.4 Facade and an end-to-end script

```python
# re-exported from pkg/__init__.py
analyze, analyze_many, computation_identity, build_observation, observation_labels,
open_project, create_project, plan_observations, export_results, export_snapshot,
load_settings, save_settings, infer_cadence, Status
```

```python
from pathlib import Path
import pkg
from pkg.io import CsvMapping, read_csv
from pkg.model import FromChannel, Ratio, ReadoutSpec, Window

imported = read_csv(Path("rec01.csv"),                       # 1. load; the time unit is declared
                    CsvMapping(time_column="Time", time_unit="min",
                               channels={"w1": "{roi} W1", "w2": "{roi} W2"}),
                    recording_id="rec01")
recording = imported.recording
readouts = (ReadoutSpec(key="signal_a", label="W1/W2", expr=Ratio("w1", "w2"), unit="ratio"),
            ReadoutSpec(key="signal_b", label="W2", expr=FromChannel("w2"), unit="a.u."))
windows = (Window(window_id="w01", start_s=60.0, end_s=1500.0, condition="A"),
           Window(window_id="w02", start_s=1740.0, end_s=1830.0, condition="B"))
settings = pkg.load_settings(Path("settings.toml"))          # 2. explicit settings file

observations = [pkg.build_observation(recording, w, roi.roi_id, r)   # 3. every top-level ROI
                for w in windows for roi in recording.rois.roots() for r in readouts]
results = pkg.analyze_many(observations, settings)           # 4. serial batch

first = results.get(observations[0].key)                     # 5. statuses, not zeros
cadence = first.timing["peak"].aggregate.selected.level
print(cadence.status, cadence.mean_s, first.timing["peak"].cadence_supported)

labels = [pkg.observation_labels(recording, w, roi.roi_id, r)
          for w in windows for roi in recording.rois.roots() for r in readouts]
pkg.export_results(results, Path("out"), labels=labels)      # 6. tables, settings, manifest
```

The project route plans, analyzes and exports one frozen plan:

```python
project = pkg.open_project(Path("my-project"))
plan = pkg.plan_observations(project, population="roots")
results = pkg.analyze_many(plan, project.settings, cache=project.memory_cache())
pkg.export_snapshot(project, "first-look", plan=plan, results=results, actor="A. Researcher")
```

### 6.5 Batch, caching, progress and cancellation

```python
def analyze_many(items: ObservationPlan | Iterable[Observation], settings: AnalysisSettings, *,
                 steps: Collection[Step] = DEFAULT_STEPS, cache: ResultCache | None = None,
                 progress: Callable[[Progress], None] | None = None,
                 cancel: CancelToken | None = None,
                 on_error: Literal["record", "raise"] = "record") -> ResultSet: ...

@dataclass(frozen=True, slots=True, kw_only=True, eq=False)
class ResultSet:
    results: FrozenMap[ObservationKey, ObservationResult]   # key order
    complete: bool                     # False after cancellation
    def get(self, key: ObservationKey) -> ObservationResult: ...
    def features(self, catalog: FeatureCatalog = DEFAULT_CATALOG) -> FeatureTable: ...
    def events(self) -> EventTable: ...
```

- **Serial in 1.0.** A plan's excluded entries are not computed. With
  `on_error="record"`, an unexpected exception becomes status `ERROR` with
  its text; other observations continue.
- **Caching.** `ResultCache.get(key, identity)` and `put(key, identity,
  result)` use `(ObservationKey, ComputationIdentity)`. `MemoryCache` is a
  least-recently-used (LRU) cache. A disk cache is later work and never
  authoritative.
- **Progress.** `Progress(done, total, key, status)` after each observation.
- **Cancellation.** `CancelToken` wraps a `threading.Event`; `analyze` checks
  it between steps. A cancelled set has `complete=False` and cannot be
  exported.
- **Parallel execution (1.x).** Results are deterministic and picklable, and
  the core uses no random numbers, so a process pool grouped by recording can
  be added without changing any value.

## 7. Results model

### 7.1 Availability, qualification and missing values

- **Availability.** Values are grouped so that every value in a group has
  the same availability rule. Each group has a `status`. When it is `OK`,
  every value in the group is set; otherwise every value is `None`.
- **Zero is a measurement.** Counts live in their own group. When a
  detector analyzed at least one segment, its counts are available, and zero
  events or zero cycles is a measured result.
- **Qualification.** Support descriptors never remove a value: `SupportTier`
  per fixed band, `cadence_supported`, `frequency_supported`, `near_edge`,
  `smoothing_applied`, the number of unanalyzed segments and censoring flags.
  A qualification is `None` when the value it qualifies is unavailable.
- **One missing-value convention** ([4.1](#41-conventions)): `None` for
  scalars, `NaN` in float arrays, empty cells in tables.

| Status | Category | Meaning |
| --- | --- | --- |
| `OK` | ok | Value available |
| `NO_SAMPLES`, `TOO_FEW_SAMPLES`, `MISSING_INPUT`, `ALL_EXCLUDED` | input | Not enough usable samples, or a channel absent for the ROI |
| `UNKNOWN_SAMPLING_INTERVAL`, `GAP_EXCEEDS_LIMIT` | input | No cadence; a gap the regular grid may not fill |
| `INSUFFICIENT_DURATION`, `BAND_EXCEEDS_NYQUIST`, `EMPTY_SEARCH_RANGE`, `NO_FREQUENCIES_IN_BAND` | support | Duration or sampling cannot support this band or search |
| `FLAT_SPECTRUM`, `ZERO_POWER`, `TIED_MAXIMUM` | signal | No unique spectral maximum |
| `BELOW_MINIMUM_RANGE` | signal | Segment range at or below `minimum_range` (counts stay available) |
| `NO_COMPLETE_CYCLES`, `TOO_FEW_CYCLES`, `NO_CROSSINGS`, `TOO_FEW_INTERVALS` | signal | Not enough cycles, crossings or intervals for this group |
| `NO_STATE_SUPPORT`, `NO_COMPLETE_STATES` | signal | No known high or low time; no complete state of a kind |
| `ZERO_DENOMINATOR` | signal | Zero relative-power denominator or near-zero fractional trend |
| `CROSSES_EXCLUSION` | signal | A cycle record that overlaps a footprint (record status only) |
| `FILTER_UNSUPPORTED`, `FIT_FAILED` | method | The configured filter or trend cannot run on this observation |
| `NOT_APPLICABLE`, `NOT_REQUESTED`, `UPSTREAM_UNAVAILABLE` | method | Not meaningful here, step not run, or an input step unavailable |
| `EXCLUDED` | curation | Excluded by a curated decision; reasons are in the inventory |
| `ERROR`, `CANCELLED` | execution | Unexpected exception or cancellation |

Values are stable snake_case strings. Adding a value is a minor change;
renaming or removing one is a major change. A free-text `detail` explains
each instance.

| Earlier vocabulary | New status |
| --- | --- |
| Prototype `no_finite_samples`, `no_finite_segment`; MATLAB `emptySegment` | `NO_SAMPLES` |
| `insufficient_samples`, `insufficient_finite_points`, `insufficient_regularized_points`; MATLAB `tooFewSamples` | `TOO_FEW_SAMPLES` |
| `unknown_sampling_interval`, `invalid_or_nonunique_recording_modal_interval` | `UNKNOWN_SAMPLING_INTERVAL` |
| `observed_gap_exceeds_interpolation_limit` | `GAP_EXCEEDS_LIMIT` |
| `fewer_than_exploratory_minimum_cycles_at_fixed_lower_edge`, `insufficient_finite_duration` | `INSUFFICIENT_DURATION` |
| `band_exceeds_quantitative_or_nyquist_limit` | `BAND_EXCEEDS_NYQUIST` |
| `unsupported_band` (adaptive search) | `EMPTY_SEARCH_RANGE` |
| `no_bin_centers_in_fixed_search_band`; MATLAB `noFrequenciesInBand` | `NO_FREQUENCIES_IN_BAND` |
| `flat_search_band_spectrum`, `flat_spectrum`; MATLAB `flatSignal` | `FLAT_SPECTRUM` |
| `zero_or_near_zero_search_band_power`, `zero_or_unavailable_power` | `ZERO_POWER` |
| `tied_search_band_maximum`, `tied_peak` | `TIED_MAXIMUM` |
| `below_minimum_amplitude`; MATLAB `lowAmplitude` | `BELOW_MINIMUM_RANGE` |
| `no_complete_cycles`; MATLAB `tooFewPeriods`, `thresholdNotCrossed` | `NO_COMPLETE_CYCLES` |
| `insufficient_landmark_intervals`, `no_supported_crossing_slopes` | `TOO_FEW_INTERVALS`, `NO_CROSSINGS` |
| `active_duration_unavailable` | `NO_CROSSINGS` |
| `no_state_support` | `NO_STATE_SUPPORT` |
| `zero_relative_power_denominator` | `ZERO_DENOMINATOR` |
| `filter_cutoff_above_nyquist`, `insufficient_filter_support`, `nonfinite_filter_output` | `FILTER_UNSUPPORTED` |
| `no_spectral_guide` | Qualification `smoothing_applied = "unfiltered_no_guide"` |
| `partial` | Qualification: `n_unanalyzed_segments > 0` |
| `ok`, `success`, `eligible_*`, `measured_*`, `unique_peak` | `OK` |

### 7.2 Result types

| Type | Fields |
| --- | --- |
| `ObservationResult` | `key`, `identity` (`ComputationIdentity`), `status` (execution or input outcome), `detail`, `observation` (dropped by `compact()`), `signal`, `baseline`, `support`, `spectrum`, `sensitivity_spectrum`, `detector_input`, `peak`, `plateau`, `timing` and `agreement` (`FrozenMap` by detector) |
| `SignalSummary` | Counts `n_samples`, `n_missing`, `n_excluded`; groups `raw_level` (mean and median of retained native samples), `window_spread` (P95-P5 of corrected retained samples in the window), `reference_spread` (P95-P5 and centered RMS of the reference segment) |
| `BaselineResult` | `status`, `trend` and `corrected` (arrays), `correction`, `unit`, `pieces` (fitted time spans), `fit` (`n_support`, `rmse`, `parameters`), `n_untrended`, `n_zero_denominator` |
| `SupportResult` | `status`, `policy`, `segments` (index range, times, `n_retained`, bridged spans), `measured`, `reference`, `retained` (array), `observed_duration_s` |
| `SpectrumResult` | `status`, `role`, `estimator`, `segment`, `frequency_hz`, `psd`, `psd_unit` (`<unit>^2/Hz`), `resolution_hz`, `support_duration_s`, `n_filled`, `bands`, `band_peaks`, `adaptive_peak`, `relative_primary_power` ([7.5](#75-spectral-availability-per-band-and-branch)) |
| `DetectorInput` | `settings` (shared detector fields), `time_s`, `values`, `detection`, `segments`; per segment `smoothing_applied` (`off`, `fixed`, `guided`, `unfiltered_no_guide`), `cutoff_hz`, `status` |
| `DetectorResult` | `detector`, `segments`, `events`, `points` (events plus supplementary cycle extrema), `cycles` (including rejected ones), `states` (plateau), `summary` ([7.4](#74-measurement-groups)) |
| `TimingResult`, `AgreementResult` | [7.6](#76-timing-per-segment-aggregate-and-reference) |

### 7.3 Records

| Record | Fields |
| --- | --- |
| `DetectorSegment` | `index`, `start`, `stop` (half-open native indices), `start_s`, `end_s`, `status`, `lower`, `upper`, `up_threshold`, `down_threshold`, `reversal_threshold` (None when not applicable), `initial_state` |
| `Event` | `detector`, `kind` (`maximum`, `minimum`, `up`, `down`), `segment`, `sample`, `time_s`, `value`, `threshold`, `confirmed_time_s`, `censored`, `cycle`, `supplementary` |
| `Cycle` | `detector`, `segment`, `index`, `start_s`, `end_s`, `period_s`, `peak_time_s`, `trough_level`, `peak_value`, `height`, `up_time_s`, `down_time_s`, `active_s`, `silent_s`, `active_fraction`, `max_slope`, `min_slope` (per second), `status` (`OK`, `NO_CROSSINGS`, `CROSSES_EXCLUSION`) |
| `StateInterval` | `segment`, `state` (`high`, `low`, `unknown`), `start_s`, `end_s`, `left_censored`, `right_censored` |
| `TimingInterval` | `detector`, `landmark`, `segment`, `first_cycle`, `second_cycle`, `start_s`, `end_s`, `period_s` |

Unavailable record fields are `None`. Supplementary points never count as
events.

### 7.4 Measurement groups

`DetectorSummary` has one group per availability rule. Groups pool the
measured segments; cycles never span segments.

| Group | Values | Available when | Otherwise |
| --- | --- | --- | --- |
| `counts` | `n_analyzed_segments`, `n_unanalyzed_segments`, `n_events`, `n_cycles`, `n_rejected_cycles`, `analyzed_duration_s` | At least one segment analyzed; `BELOW_MINIMUM_RANGE` segments contribute zeros | Status of the failure, for example `UNKNOWN_SAMPLING_INTERVAL` |
| `period` | `mean_s` of complete-cycle periods | `n_cycles >= 1` | `NO_COMPLETE_CYCLES` |
| `period_dispersion` | `sd_s`, `cv` | `n_cycles >= 2` | `TOO_FEW_CYCLES` |
| `height` | `mean`, `median`, `unit` | `n_cycles >= 1` | `NO_COMPLETE_CYCLES` |
| `active_span` (peak) | `mean` of half-height-type span fractions, `n` | One cycle with both crossings | `NO_CROSSINGS` |
| `cycle_high_fraction` (plateau) | `mean`, `n` | `n_cycles >= 1` | `NO_COMPLETE_CYCLES` |
| `weighted_fraction` | sum of active durations / sum of periods | One cycle with an active duration | `NO_CROSSINGS` |
| `slopes` | `max_mean`, `min_mean`, `unit` | `n_cycles >= 1` | `NO_COMPLETE_CYCLES` |
| `occupancy` (plateau) | `observed_high_fraction`, `known_s` | Known high plus low time above zero | `NO_STATE_SUPPORT` |
| `occupancy_bounds` (plateau) | `lower`, `upper`, `unknown_s` | Analyzed duration above zero | `NO_SAMPLES` |
| `high_width`, `low_width` (plateau) | `mean_s`, `n` (each group separately) | One complete state of that kind | `NO_COMPLETE_STATES` |

Peak results report the plateau-only groups as `NOT_APPLICABLE`.

### 7.5 Spectral availability per band and branch

Requested bands beyond the sampling limits are ineligible bands, never
settings errors. Each band and branch has its own status (rule
`spectrum.bands@1`).

| Branch | Available when | Unavailable statuses | Qualifications |
| --- | --- | --- | --- |
| Regularization | At least 10 finite samples, positive span, no gap above `max_gap_intervals`, at least 10 grid points | `TOO_FEW_SAMPLES`, `GAP_EXCEEDS_LIMIT`, `UNKNOWN_SAMPLING_INTERVAL` | `n_filled`, unused tail |
| Fixed band power (each band) | Spectrum available; upper edge at most Nyquist and at most `target.high`; support duration x lower edge at least `minimum_cycles` | `BAND_EXCEEDS_NYQUIST`, `INSUFFICIENT_DURATION` | `tier` (cycles at the lower edge); samples per cycle at the upper edge, reported only |
| Fixed-band peak | Its band power available; bins in the band; a nonzero, nonflat, unique maximum | `NO_FREQUENCIES_IN_BAND`, `ZERO_POWER`, `FLAT_SPECTRUM`, `TIED_MAXIMUM` | None |
| Adaptive peak | Search range `[max(target.low, minimum_cycles / D), min(target.high, 1 / (minimum_samples_per_cycle x cadence))]` is not empty; unique maximum | `EMPTY_SEARCH_RANGE`, `ZERO_POWER`, `FLAT_SPECTRUM`, `TIED_MAXIMUM` | `near_edge` |
| Relative primary power | Primary band available; denominator `[primary.low, target.high]` supported and positive | `INSUFFICIENT_DURATION`, `BAND_EXCEEDS_NYQUIST`, `ZERO_DENOMINATOR`, `NOT_APPLICABLE` | None |

`D` is the smallest of the reference segment's native duration, the
spectral support duration and the regularized duration. Missing `target`
bounds fall back to zero and Nyquist. The samples-per-cycle limit applies
only to the adaptive search, never to fixed-band power.

### 7.6 Timing per segment, aggregate and reference

```python
@dataclass(frozen=True, slots=True, kw_only=True)
class IntervalStats:                   # intervals of one landmark
    n_intervals: int                   # measured; zero allowed
    longest_run: int
    level: PeriodLevel                 # status, mean_s            (n_intervals >= 1)
    dispersion: PeriodDispersion       # status, sd_s, cv          (n_intervals >= 2)

@dataclass(frozen=True, slots=True, kw_only=True)
class SegmentTiming:                   # one measured segment, its own edge selection
    segment: int
    landmark: Landmark | None          # steeper median crossing slope; ties choose UP
    median_rise_slope: float | None
    median_fall_slope: float | None
    n_slope_cycles: int
    rising: IntervalStats
    falling: IntervalStats
    selected: IntervalStats
    intervals: tuple[TimingInterval, ...]

@dataclass(frozen=True, slots=True, kw_only=True)
class TimingResult:
    detector: DetectorName
    segments: tuple[SegmentTiming, ...]    # every measured segment
    aggregate: SegmentTiming               # pooled slopes and intervals over measured segments
    reference: SegmentTiming | None        # the spectral reference segment
    cadence_supported: bool | None         # aggregate longest_run >= minimum_intervals
    frequency_supported: bool | None       # 1 / aggregate mean inside the adaptive search range

@dataclass(frozen=True, slots=True, kw_only=True)
class AgreementResult:                     # descriptive; never a gate
    detector: DetectorName
    status: Status
    reference_period_s: float | None       # reference.selected.level.mean_s
    reference_duration_s: float | None     # native duration of the reference segment
    error_cells: tuple[float, ...] | None  # |h / period - peak| x duration, per harmonic h
    matched_harmonic: int | None
    within_tolerance: bool | None
```

Rules (`timing.edges@1`, `agreement@1`): each segment chooses its own edge
from the median absolute slope at crossing sample pairs of cycles with both
crossings. The aggregate pools slopes and intervals over measured segments,
as the prototype's primary timing does; intervals never join different
segments. Agreement uses the **reference** segment's timing with its own
edge selection, as the prototype's agreement calculation does, never the
aggregate. Under `longest_segment` the aggregate, the only segment and the
reference coincide.

### 7.7 Feature tables

```python
@dataclass(frozen=True, slots=True, kw_only=True)
class FeatureDef:
    name: str            # "peak.period.mean"
    column: str          # wide column "peak_period_mean_s"
    group: str           # "peak.period"
    unit: str            # "s", "Hz", "1", "count", "{readout}", "{signal}", "{signal}/s", "{signal}^2"
    dtype: Literal["float", "int", "bool", "str"]
    description: str     # operational definition
    since: str           # catalog version
```

| Table | Grain | Columns |
| --- | --- | --- |
| `features` (canonical, long) | Observation x feature | four key columns, `data_id`, `settings_id`, `algorithm_id`, `feature`, `value`, `unit`, `status`, `detail` |
| `features_wide` (derived) | Observation | key, identity, one column per feature, one `<group>_status` column per group |
| `events` | Segment, event, point, cycle, interval or state | key, identity, `detector`, `record_type`, record fields |
| `spectra` (optional) | Frequency | key, identity, `role`, `frequency_hz`, `psd`, `psd_unit` |
| `inventory` | Planned observation, including exclusions | key, labels, `included`, `exclusion_ids`, `exclusion_reasons`, `review_status`, expected identity |
| `data_dictionary` | Feature x readout | wide column, resolved unit, dtype, group, description, catalog version |

Numerical tables carry no labels or curation fields; `inventory` carries no
measurements. All join on the four key columns. `{readout}` is the
uncorrected unit and `{signal}` the corrected unit; each row states its
resolved unit.

### 7.8 Serialization

Canonical tables are CSV in seconds and hertz: UTF-8, comma separators,
`repr()` floats, empty cells for unavailable values, `true`/`false`. Large
tables use `.csv.gz`. Converted-unit tables are not produced; the data
dictionary states every unit. Optional NPZ archives hold traces and spectra.
`read_feature_table(path)` checks the manifest and dictionary. In-memory
results are not a storage format.

## 8. Projects and curation

### 8.1 Three artifact tiers

| Tier | Examples | Rules |
| --- | --- | --- |
| Source | Acquisition exports; normalized samples written once at import | Read-only; never renamed or cleaned. Re-import is an explicit operation with a reconciliation report. |
| Curated decisions | Windows, ROI parents, exclusions, sample exclusions, rules, concerns, notes, reviews, settings | Changed only through drafts and atomic saves with an explicit author. Seeds become decisions only when accepted. |
| Generated outputs | Snapshots, tables, caches, figures | Reproducible from the tiers above; never read back as inputs, except a snapshot opened read-only. |

### 8.2 On-disk layout (recommendation; Open, decision 15.4)

```text
<project>/
    project.toml                  identity, schema version, entry time unit, channels,
                                  readouts, metadata fields, ROI populations, display labels
    settings.toml                 analysis settings (section 5)
    recordings/<recording_id>/
        recording.toml            source path and SHA-256, reader and options, time origin,
                                  cadence, metadata values
        samples.csv               normalized samples: time_s, one column per channel|ROI
        rois.csv  marks.csv  windows.csv
        exclusions.csv  sample_exclusions.csv  rules.toml
        concerns.csv  notes.csv  reviews.csv
    outputs/snapshots/<name>/     generated exports
    .pkg/                         lock, revision.json, history.jsonl, transactions/, cache/
```

Text files diff in version control and open in spreadsheets and R. Curation
files live beside their recording, so one recording's save touches few files.
Display preferences live outside the project ([10.5](#105-display-preferences)).
Nothing overwrites curation by default: `create_project` refuses an existing
folder, `import_recording` refuses an existing recording ID, and
`reimport_recording` keeps every decision and returns a reconciliation report
that must be accepted before saving.

### 8.3 Curation model

| Type | Fields | Rules |
| --- | --- | --- |
| `RecordingCuration` | `recording_id`, `windows`, `rois` (parent links), `marks`, `metadata`, `exclusions`, `sample_exclusions`, `rules`, `concerns`, `notes`, `reviews` | Pure value; `inclusion(window_id, roi_id) -> Inclusion`; `exclusion_mask(timebase, roi_id, readout)` |
| `Inclusion` | `included`, `exclusions` (every covering exclusion, broadest first) | Inclusion is readout-independent |
| `Concern` | `concern_id`, `scope` (any kind, including observation), `category` (`gap`, `edge_transient`, `channel_artifact`, `baseline`, `roi_hierarchy`, `metadata`, `other`), `text`, `author`, `at_utc`, `disposition` (`open`, `resolved`, `retained`), `disposition_reason` | A non-open disposition needs a reason; open concerns block completed review |
| `Note` | `note_id`, `scope`, `text`, `author`, `at_utc` | Free text |
| `InventoryRow` | `key`, `labels` (`ObservationLabels`), `included`, `exclusion_ids`, `exclusion_reasons`, `review_status` | Curation metadata for one planned observation; joins numerical results by key |

### 8.4 Drafts and undoable edits

```python
class Edit(Protocol):
    @property
    def scope(self) -> Scope: ...
    def describe(self) -> str: ...                     # "Trim w01 (all ROIs) to 72-1500 s"
    def apply(self, state: RecordingCuration, context: EditContext) -> RecordingCuration: ...

@dataclass(frozen=True, slots=True, kw_only=True)
class Draft:
    recording_id: str
    base_revision: str
    saved: RecordingCuration
    current: RecordingCuration
    undo_stack: tuple[AppliedEdit, ...] = ()           # AppliedEdit(edit, before, at_utc)
    redo_stack: tuple[AppliedEdit, ...] = ()
    def apply(self, edit: Edit, context: EditContext) -> Draft: ...
    def undo(self) -> Draft: ...
    def redo(self) -> Draft: ...
    @property
    def dirty(self) -> bool: ...
    def changes(self) -> tuple[Change, ...]: ...      # scope, field, before, after
    def affected(self) -> frozenset[ObservationKey]: ...
```

| Edit | Scope | Validation |
| --- | --- | --- |
| `SetBounds(window_id, start_s, end_s, note=None, allow_mark_crossing=False)` | window (all ROIs) | [4.6](#46-windows-and-bounds) rules; a snapped bound comes from `snap_to_sample` |
| `SetCondition`, `AcceptSeed` | window | Nonblank condition; seed exists |
| `Exclude(scope, reason)`, `Reinclude(exclusion_id, reason)` | recording, window, ROI, ROI in window | Specific reason |
| `ExcludeSamples(start_s, end_s, reason, readouts, rois)`, `RemoveSampleExclusion` | recording span | Specific reason; inside the recording |
| `AddRule(AfterGapRule)`, `RemoveRule` | recording | Specific reason |
| `AddConcern`, `DisposeConcern`, `AddNote` | any | Category, text, author; reason for a non-open disposition |
| `SetRoiParent(roi_id, parent_id, reason)` | ROI | No cycles |
| `RecordReview(review)` | review scope | Built by `make_review`; no open applicable concern |

`EditContext` supplies the time base, readouts, author, an injectable clock
and identifier source. Drafts are immutable values; `apply` pushes the prior
state and clears redo. Navigation, zoom and recomputation never create edits.
After a save the draft rebases and keeps its history; undo after a save is a
new pending change. `affected()` names the observations to recompute.

### 8.5 Reviews and their applicability

| Aspect | The signature covers | It does not cover |
| --- | --- | --- |
| `measurement` | Scope identity, window bounds, effective inclusion and reasons, the raw samples of every configured readout in the window, the exclusion mask | Settings, package release, method versions, note text |
| `processing` (one readout) | The measurement items, the readout's settings identity, and the versions of the algorithm rules that its configured methods use | Rules for methods it does not use, the package release, note text |

`Review` has `review_id`, `scope`, `aspect`, `reviewer`, `at_utc`,
`signature` (`r1:<sha256>`, or `legacy:<original>` when imported) and
`revision`. `review_status` returns `unreviewed`, `in_progress` (open
concern, or not yet saved), `reviewed`, `needs_revisit` (evidence changed)
or `legacy` (imported evidence that cannot be compared). A release that
changes a peak-detector rule therefore asks for a new processing review of
readouts that use it, while measurement reviews stay valid. Reviews need an
explicit reviewer name; the package never fills in an operating-system user
name. Loading or plotting never creates a review.

### 8.6 Saving: atomic transactions and conflict detection

`Project.save(drafts, *, actor, message="") -> Project` writes every draft in
one transaction:

1. Take the project lock (an operating-system file lock); refuse while a
   staged transaction is pending.
2. Compare the SHA-256 digest of every file each draft read with its digest
   at `base_revision`; any difference raises `ConflictError(paths)` and
   writes nothing.
3. Serialize and validate the new files.
4. Write a staged transaction with before and after bytes, digests, actor,
   time and message; flush it.
5. Replace each target atomically (temporary file, flush, `os.replace`).
6. Append to `history.jsonl`, write `revision.json`, delete the staged file.

`open_project(recover=True)` completes an interrupted transaction when every
target matches its recorded before or after digest; otherwise it raises
`RecoveryConflictError`. Readers refuse to read during a pending transaction.
Settings saves use the same path and are refused while a draft is dirty.

### 8.7 Plans, snapshots and provenance

```python
@dataclass(frozen=True, slots=True, kw_only=True, eq=False)
class ObservationPlan:
    plan_id: str                              # "p1:" + SHA-256 of the fields below except observations
    project_id: str
    project_revision: str
    input_digests: FrozenMap[str, str]        # project-relative path -> SHA-256
    population: RoiPopulation
    steps: frozenset[Step]
    rows: tuple[InventoryRow, ...]            # every planned observation, key order
    expected: FrozenMap[ObservationKey, ComputationIdentity]   # included rows only
    observations: FrozenMap[ObservationKey, Observation]       # included rows only
    issues: tuple[PlanIssue, ...]             # e.g. a channel missing for an included ROI

def plan_observations(project: Project, *, population: str = "roots",
                      readouts: Sequence[str] | None = None,
                      steps: Collection[Step] = DEFAULT_STEPS,
                      drafts: Sequence[Draft] = ()) -> ObservationPlan: ...
def export_snapshot(project: Project, name: str, *, plan: ObservationPlan,
                    results: ResultSet | None = None,
                    mode: Literal["exploratory", "reviewed"] = "exploratory",
                    actor: str, include_samples: bool = True,
                    include_history: bool = True) -> ExportInfo: ...
```

The plan is the preview that the desktop shows before export. Export binds to
it:

1. **Frozen inputs.** Export re-plans from the saved project; the new
   `plan_id` must equal `plan.plan_id`, otherwise `StalePlanError`. Plans
   built with drafts cannot be exported.
2. **Complete, matching results.** Every included row needs exactly one
   result whose identity equals `plan.expected[key]`; no other keys; a
   complete result set. Otherwise `ResultMismatchError` lists the keys. With
   `results=None`, export computes the plan's observations serially and
   checks them the same way.
3. **Separate metadata.** `inventory.csv` comes from the plan's rows
   (labels, inclusion, reasons, review status). Numerical tables come from
   the results. Neither is derived from the other.
4. **Blocking conditions.** Plan issues block export. `mode="reviewed"`
   requires `reviewed` status for every required review, including excluded
   observations through their reasons.
5. **Atomic output.** Files go to `<name>.partial/`, renamed to `<name>/`
   after the manifest is written. Names are never reused.

| File | Content |
| --- | --- |
| `manifest.json` | Schema and version, name, mode, UTC time, actor, `plan_id`, project ID and revision, settings identity per readout, algorithm identity and rule versions, package and dependency versions, Python version, platform, source-control revision when available, row grain and count of every table, counts by status, window membership rule, time unit, the statement "every planned observation appears in inventory.csv with its exclusion reasons", SHA-256 of every file |
| `inventory.csv` | One row per planned observation ([7.7](#77-feature-tables)) |
| `features.csv`, `features_wide.csv`, `data_dictionary.csv`, `events.csv.gz` | Numerical tables with identity columns |
| `settings.toml`, `settings_resolved.json` | Saved settings and the canonical form per readout |
| `project/` | `project.toml`, curation files, and `samples.csv` when `include_samples` |
| `history.jsonl` | Save history when `include_history`; it contains author names |

`open_snapshot(path)` reopens a snapshot read-only after verifying digests.
`export_results(results, directory, labels=...)` writes the same numerical
tables and manifest for scripts without projects.

### 8.8 Migration from the prototype's saved layout

The package converts the prototype's layout once into the new format
(recommendation; Open, decision 15.6). A read-only legacy project interface
is deferred.

```python
def convert_prototype_settings(document: Mapping[str, object]) -> SettingsConversion: ...
def convert_legacy_project(source: Path, destination: Path, layout: LegacyLayout, *,
                           actor: str, rule_reasons: Mapping[str, str],
                           dry_run: bool = False) -> MigrationReport: ...
```

- `LegacyLayout` is a small TOML mapping of file names, column names,
  boolean spellings, the top-level ROI flag column (checked against parent
  links, then dropped), metadata fields to keep, and the source time unit.
  The package ships the mechanism and a neutral example; a downstream project
  keeps its own layout file, so no study vocabulary enters the package.
- The converter never modifies the source, refuses an existing destination,
  and gives identical output on repeated runs.
- **Exact membership check.** For each window the converter computes the
  prototype's index range with its own comparison on minute values. Times and
  bounds then convert exactly from their decimal text (x 60, rounded once).
  The converted range must be identical. If rounding makes a boundary sample
  enter or leave, the converter moves that bound to the adjacent float
  (`math.nextafter`) that restores the original membership and records it.
- **Cadence.** The converter computes each recording's cadence with the
  prototype's rule on the minute values, converts it exactly and stores it in
  `recording.toml`, so observations keep the prototype's cadence.
- Recording, window, ROI and local exclusions become `Exclusion` records
  with their reasons; local "include" rows with text become notes. Concerns,
  notes and reviews keep their identifiers; old review signatures import as
  `legacy`. Generated protocol marks become `ProtocolMark` records.
- Settings conversion maps every prototype key or reports it dropped with a
  reason. Duplicated detector fields must agree. Display-only filters move
  to display preferences. Exclusion counts held in prototype settings become
  `AfterGapRule` records, each with a reason from `rule_reasons`.
  `baseline.split = "when_excluded"` reproduces the prototype's trend pieces.
- `MigrationReport` lists files and digests, rows mapped, values dropped,
  warnings, bound adjustments, and a membership comparison: effective
  inclusion of every recording, window and ROI, and every window's sample
  indices, before and after.

## 9. I/O

All file access lives in `pkg.io` (and `project` for transactions). In 1.0,
readers are plain functions; a public reader registry is later work.

```python
@dataclass(frozen=True, slots=True, kw_only=True)
class ImportResult:
    recording: Recording
    issues: tuple[ImportIssue, ...]        # kind, message, row (one-based), column
    suggestions: tuple[Suggestion, ...]    # seeds: windows, ROI parents, sample exclusions

def read_csv(path: Path, mapping: CsvMapping, *, recording_id: str) -> ImportResult: ...
def read_metafluor_xls(path: Path, options: MetaFluorOptions, *, recording_id: str) -> ImportResult: ...
def load_settings(path: Path) -> AnalysisSettings: ...
def save_settings(path: Path, settings: AnalysisSettings) -> None: ...
def write_samples_csv(recording: Recording, path: Path) -> None: ...
def write_table(table: FeatureTable | EventTable | Sequence[InventoryRow], path: Path) -> None: ...
def read_feature_table(path: Path) -> FeatureTable: ...
```

**Reader rules.** Readers never drop, sort, fill or move samples; a trailing
sample with an odd step stays and is reported. Times must be finite and
strictly increasing, else `ReaderError` names the row. Non-numeric signal
cells become `NaN` and are counted; infinite values raise. The source time
unit is declared, never inferred. `SourceInfo` records the reader, its
version, options and the file's SHA-256. Readers create channels, ROIs,
marks and metadata; windows, exclusions and parent links arrive only as
suggestions.

**Generic CSV.** `CsvMapping` has `time_column`, `time_unit` (required),
`channels` (channel key to a pattern such as `"{roi} W1"`, or to explicit
columns per ROI), `roi_ids` (or discovery from the patterns), `channel_units`,
`delimiter`, `decimal`, `encoding`, `missing_values`, `time_origin` and
`extra_columns` (`error` or `ignore`). Decimal time text converts to seconds
exactly. The project's normalized `samples.csv` uses `time_s` and
`<channel>|<roi>` columns and reads back without a mapping.

**MetaFluor-style XLS** (extra `xls`). The reader finds the header block and
the table header line; parses region lines into ellipse geometry; records
wavelength names as channel provenance; maps intensity and source-computed
ratio columns to channels through `MetaFluorOptions.channel_keys`; turns
marker rows (a time with a label and blank signals, or a duplicated time with
every signal blank) into protocol marks, including marks at time zero; sets
the time origin at a clock-reset marker; and converts the source minutes to
seconds. Unmapped columns are issues, not silent channels.
`suggest_roi_parents(rois, *, min_child_coverage=0.75, min_parent_overlap=0.01)`
computes ellipse overlap with numpy and returns suggestions.

**Adding a format.** Write a function that returns `ImportResult`, with tests
on manufactured files. A new acquisition format is listed as supported only
with verified channel mappings and example files.

## 10. GUI architecture over the same API

### 10.1 Layers and 1.0 scope

| Layer | Contents | Qt |
| --- | --- | --- |
| `pkg.app` | Selection, navigation, drafts, settings preview, compute requests, result acceptance, display preferences | No |
| `pkg.gui` | Main window, pyqtgraph trace and spectrum panels, dialogs, shortcuts, a bridge that delivers results on the Qt main thread | Yes |

Behavior that a test can state without pixels lives in `pkg.app`. Version
1.0 ships the single-recording inspector: open a project recording or a CSV
file; raw, corrected and detector traces; spectrum; event markers; trim,
step-to-sample, exclude, add concerns and reviews; undo and redo; save;
preview and save settings. Recording lists, review queues, cohort views and
snapshot export dialogs come later. `pkg-gui` is a `[project.gui-scripts]`
entry point of the `gui` extra.

### 10.2 Inspector view model

```python
class InspectorModel:
    """Qt-free state for one recording, from a project or an unsaved import."""
    def __init__(self, workspace: Project | UnsavedRecording, compute: ComputeService,
                 preferences: DisplayPreferences) -> None: ...
    selection: Selection                 # recording_id, window_id, roi_id, readouts
    def select(self, **changes: str | None) -> None: ...
    def navigate(self, step: Navigation) -> None: ...      # next/previous window, ROI (tree order)
    def apply(self, edit: Edit) -> None: ...               # updates the draft, requests affected results
    def undo(self) -> None: ...
    def redo(self) -> None: ...
    def preview_settings(self, settings: AnalysisSettings | None) -> None: ...
    def wanted(self) -> tuple[tuple[ObservationKey, ComputationIdentity], ...]: ...
    def accept(self, key: ObservationKey, identity: ComputationIdentity,
               result: ObservationResult) -> bool: ...
    def subscribe(self, listener: Callable[[ModelEvent], None]) -> Callable[[], None]: ...
```

### 10.3 Background computation and stale results

- **Request key.** Each request is `(ObservationKey, ComputationIdentity)`,
  computed with `computation_identity` before any work. A trim changes the
  data identity; a settings preview changes the settings identity; a changed
  cadence changes the data identity.
- **Stale rejection.** `accept` draws a result only when its key and
  identity equal a pair in `wanted()`. A late result for an old trim, ROI or
  setting is cached but not drawn. Returning to an earlier state reuses its
  cached result at once.
- **Priorities.** The selected observation, then other ROIs in the window,
  then other windows of the ROI.
- **Cancellation.** A selection change keeps only wanted requests; queued
  work is cancelled, running work finishes into the cache.
- **Distinct empty states.** Pending, failed (`ERROR` with detail),
  excluded, unavailable (status and reason) and measured with zero events
  look different.
- A thread pool with two workers computes single observations; results reach
  Qt through a queued signal.

### 10.4 Settings preview

The editor edits an `AnalysisSettings` value and calls `preview_settings`.
Results computed under a preview are labeled **Preview** and cannot be
exported or reviewed. **Save settings** writes through the project
transaction and names the readouts that change. Field metadata on the
settings dataclasses (label, unit, range, help, advanced flag) generates the
editor, so the editor, the loader and the documentation share one definition.
Values typed in the display unit convert exactly to seconds before they are
stored.

### 10.5 Display preferences

| Field | Default | Meaning |
| --- | --- | --- |
| `time_unit` | project entry unit | Axes, fields and tooltips only |
| `fit_y_on_selection`, `lock_overlay_y` | true, false | Axis behavior |
| `show_context_rois`, `show_trend`, `show_detector_input`, `show_censored` | true | Layers |
| `event_layers` | peak maxima and minima | Which detector points to draw |
| `display_lowpass_hz` | none | Drawing-only smoothing; never measured |
| `theme` | light | Colors |
| `per_recording` | empty | Time range, follow-window flag, last window and ROI |

Preferences live in the user's configuration folder, keyed by project ID.
They never enter settings, identities, curation, reviews or exports.

### 10.6 Shared plot style

`pkg.plotting.style.PlotStyle` holds named line roles (raw, trend, corrected,
detector input, context ROI, parent ROI, excluded, bridge, window, focus),
marker styles per event layer (hollow for censored points), detector colors,
explicit readout and condition colors from project display settings, and a
fallback colormap for categories without an entry. Qt panels and optional
matplotlib panels read the same style. Every color has a second cue, such as
dash pattern or marker shape. Scientific choices never live in the style.

## 11. Extension points

Version 1.0 keeps method sets closed and typed: trend methods, estimators and
detectors are the variants in [section 5](#5-settings-model). Custom readers
are plain functions returning `ImportResult`. Later, for a named need:

- `CustomMethod(name, version, parameters)` settings variants, whose name and
  version enter the settings identity;
- an immutable `MethodRegistry` value passed explicitly to `analyze` and
  `load_settings`, never a module-level registry;
- entry-point discovery only through an explicit call such as
  `MethodRegistry.from_entry_points()`.

## 12. Public API surface and stability

**Public modules:** `pkg`, `pkg.model`, `pkg.settings`, `pkg.compute`,
`pkg.results`, `pkg.features`, `pkg.batch`, `pkg.curation`, `pkg.project`,
`pkg.io`, `pkg.migrate`, `pkg.status`, `pkg.units`, `pkg.errors`,
`pkg.rules`, `pkg.testing`. Provisional until 1.0: `pkg.app`,
`pkg.plotting`. `pkg.gui` exposes only its entry point. A name is public when
it is in its module's `__all__` and the reference documentation; modules and
names starting with `_` are private.

| Convention | Examples |
| --- | --- |
| Functions are verb phrases; types are nouns | `build_observation`, `ObservationKey` |
| `StrEnum` with UPPER members and snake_case values | `Status.TOO_FEW_INTERVALS == "too_few_intervals"` |
| Times end in `_s`, frequencies in `_hz`, counts start with `n_` | `start_s`, `cutoff_hz`, `n_cycles` |
| Fractions carry no suffix; unit `"1"` | `active_fraction` |
| "Height" for trough-to-peak size, "spread" for percentile range, "segment" for a continuous run, "window" for a curated interval | `height.median`, `window_spread` |

**Documentation and typing.** numpydoc docstrings whose Notes state units,
possible statuses and operational definitions; doctested examples on
manufactured data; `py.typed`; `mypy --strict`; no `Any` in public
signatures.

**Versions.** The package follows semantic versioning (SemVer). Each file
schema (settings, project, curation tables, feature catalog, snapshot
manifest) has its own integer version; readers accept older versions and
writers write the current one. Each algorithm rule has its own version
([14.2](#142-versioned-algorithm-rules)); a change that alters numbers bumps
that rule, which changes `algorithm_id`, invalidates caches and asks for new
processing reviews where the rule applies.

**Deprecation.** `warnings.deprecated` (Python 3.13) marks deprecated names,
which keep working for two minor releases or six months, whichever is longer.

| Situation | Mechanism |
| --- | --- |
| Caller error or malformed data | Exception: `SettingsError`, `DataError`, `ReaderError`, `CurationError`, `MissingDataError` |
| Persistence or binding problem | Exception: `ConflictError`, `RecoveryConflictError`, `StalePlanError`, `ResultMismatchError`, `MigrationError` |
| Optional dependency missing | `MissingDependencyError` naming the extra |
| Cancellation | `Cancelled` from `analyze`; status `CANCELLED` in batch |
| A value the data cannot support | `Status` on the group, never an exception or warning |
| Deprecated API or migrated file | `PkgDeprecationWarning`, `SettingsMigrationWarning` |
| Import anomalies | `ImportIssue` records |

All exceptions derive from `PkgError` and all warnings from `PkgWarning`.

## 13. Testing strategy

**Unit tests** cover every rule in [14.2](#142-versioned-algorithm-rules)
with small manufactured inputs: exact window membership at boundary samples,
cadence inference, footprints and bridge widths, each trend method, fractional
correction near zero, regularization limits, Parseval's identity for the Hann
density, partial band cells, every band status, adaptive search limits, each
plateau mode with its equality rules, the absolute-mode flat exception, peak
ties and censored candidates, the unfiltered fallback without a guide,
per-segment and reference timing, reader edge cases (marker rows, clock
reset, blank cells, marks at time zero), curation edits, review applicability
and transaction recovery. The prototype's core tests and the MATLAB
refactor's scenarios port as behavior tests with neutral names.

**Property-based tests** (Hypothesis):

1. `window_slice` equals the exact rule `start_s <= t <= end_s`; no sample
   belongs to two validated windows.
2. Segments partition the retained samples. No cycle, timing interval or
   unclipped state spans a footprint. Bridge width is measured between
   retained neighbors.
3. Changing the values of excluded samples changes no measurement.
4. Affine invariance holds only in the cases listed in
   [5.2](#52-detector-thresholds-by-mode), with exactly representable
   transforms (power-of-two scales, integer offsets on integer-valued signals).
5. Shifting time by an integer multiple of the cadence on integer-valued time
   grids shifts event times and leaves everything else unchanged.
6. In every group, `status == OK` exactly when every value is set; otherwise
   every value is `None`. Counts are zero only with status `OK`.
7. `settings_id(load(dump(s, unit=u))) == settings_id(s)` for seconds and
   minutes; identities of shipped presets match pinned values on every
   platform.
8. The data identity changes when any sample, the mask, the cadence or the
   unit changes, and never when labels change.
9. Apply then undo returns an equal state; save then reopen returns an equal
   state; adding an exclusion never adds an included observation.
10. A band beyond Nyquist is unavailable while the other bands are unchanged.
11. Spectrum-guided smoothing without a guide gives the same detector results
    as `smoothing = off` on that segment.
12. Export: changing a curation file after planning raises `StalePlanError`;
    a result with another identity raises `ResultMismatchError`; every
    planned row appears once in `inventory`; long to wide to long round trips.

**Golden-reference comparisons.** Reference outputs are captured first
([16](#16-proposed-implementation-sequence)) from the prototype at a pinned
commit on manufactured traces only: sine, trapezoid with missing samples,
flat, short window, drift, alternating pulses, spike artifact, damped
transient, square wave, irregular timing, a long gap, excluded runs with and
without a bridge, and each plateau mode. Inputs and references are public-safe
and stored in this repository. Comparisons apply the normalization and
tolerances in [14.4](#144-golden-comparisons-normalization-and-tolerances).
Each intended difference ([14.3](#143-intended-differences)) has an
expected-difference test.

**Synthetic fixtures.** `pkg.testing.synthetic` generates deterministic
recordings from a seed with component ground truth (oscillation, drift,
decay, offsets, noise, transients, gaps, marker rows, ROI families). Generated
files state that they are test fixtures, not biological validation.

**Contract tests.** Importing `pkg` opens no file (checked with
`sys.addaudithook`) and loads none of PySide6, pyqtgraph, matplotlib or
pandas; import-linter enforces [section 3](#3-package-layout-and-dependencies);
arrays stay read-only after pickling; `FrozenMap` fields reject mutation;
the rule table and preset identities match pinned values.

**GUI tests** (pytest-qt, offscreen): stale results never draw; A to B to A
redraws from cache; trim and undo restore samples and markers;
step-to-sample snaps exactly; display toggles cause no computation; a save
conflict changes no file.

**Performance budgets** (current four-core laptop; nightly pytest-benchmark;
a regression above 25 % fails):

| Operation | Budget |
| --- | --- |
| `analyze`, default steps, 300 samples | median 30 ms |
| `analyze`, default steps, 20,000 samples | median 300 ms |
| `analyze_many`, 1,000 observations of 300 samples, serial | 60 s |
| Open a project of 50 recordings (lazy samples) | 1 s |
| Inspector: selection change to first drawn trace, cached / one new computation | 100 ms / 500 ms |
| Inspector: longest main-thread block during background work | 50 ms |

## 14. Porting map and prototype behavior contract

### 14.1 Module map

| Prototype modules | New modules | Main changes |
| --- | --- | --- |
| `signal_processing` | `compute.trend`, `compute.filters`, `model` (cadence) | One settings variant per trend method; trend grid defaults to the cadence; fractional zero denominators become statuses |
| `spectral_analysis` | `compute.spectrum` | Compact settings; per-band statuses; one peak search; benchmark estimators stay out |
| `event_detection`, `event_measurements` | `compute.detect`, `compute.cycles`, `compute.timing` | Shared detector-input fields; measurement groups; per-segment and reference timing |
| `observation_support` | `compute.support`, `model.footprints` | Support finalized after correction; explicit footprints |
| `oscillation_workflow`, `window_calculation` | `compute.pipeline` (`analyze`), `compute.agreement` | Typed results instead of dictionaries; explicit identity; noise, cycle-model, sweep and recurrence hooks removed |
| `waveform_recurrence` | Later (1.x) | Its peak picker merges into `compute.spectrum` |
| `recovery_policy` | `model` (`AfterGapRule`), `curation` | Counts leave settings and become curation rules with reasons |
| `config` | `settings`, `project` | No import-time loading; channels and readouts move to `project.toml`; display filter moves to preferences |
| `recording`, `windows`, `roi`, `recording_identity` | `model`, `project` | Immutable; any ROI identifier; exact membership in one function |
| `raw_xls`, `data_import` | `io.metafluor`, `project.importing` | No plotting or geometry imports; never drops samples; explicit project root |
| `feature_table`, `feature_contract`, `feature_traces`, `provenance`, `artifact_freshness` | `features`, `io.tables`, `project.snapshot` | Long canonical tables; identity columns; inventory separate; atomic folder rename |
| `curation_session`, `curation_decisions`, `curation_review`, `curation_store`, `curation_settings`, `curation_export` | `curation`, `project` | Immutable drafts with scoped edits; review applicability with rule versions; plan-bound export |
| `curation_desktop`, `curation_plots`, `curation_dialogs`, `oscillation_view`, `plotting` | `app`, `gui`, `plotting.style` | Rebuilt on the first-pass inspector; requests keyed by computation identity; report-specific style fields stay out |
| `measurement_noise`, `cycle_model`, `subregion_review`, `periodic_waveform`, `repetition_period`, `periodic_frequency`, `gaussian_components` | Later, for a named need | Explicit settings and seeds |

The first-pass rewrite contributes the inspector structure, request-based
stale rejection, read-only owned arrays and scoped undo; its detectors serve
only as a temporary test oracle. The research project keeps its data and
curation, its layout mapping file, legacy feature-bundle readers, output
currency rules, the sample-exclusion count estimator, cohort summaries,
statistical models, reports, benchmarks and report-specific plot styles.

### 14.2 Versioned algorithm rules

Version 1 of each rule reproduces the prototype. `pkg.rules.RULES` maps rule
names to versions; `algorithm_id` hashes the rules that the requested steps
use, and processing reviews cover the rules their readout uses.

| Rule | Version 1 convention |
| --- | --- |
| `window.membership` | `start_s <= t <= end_s`, exact |
| `cadence.modal` | Unique mode of positive full-recording steps rounded to 4 decimals in minutes; else none |
| `support.gap` | A step ends a segment when it exceeds `max_gap_intervals x cadence` plus a tolerance: 1e-9 min (6e-8 s) for exclusion blocks and after-gap rule expansion; `max(1e-9 min, 1e-6 x cadence)` in detector preparation and regularization |
| `support.reference` | Longest segment by native duration; the earlier wins a tie |
| `footprint` | [4.7](#47-exclusions-sample-exclusions-and-the-repair-footprint); bridge width compared with a 1e-9 min (6e-8 s) tolerance |
| `trend.*` | Polynomial least squares on centered, scaled time (degree 0 to 2); anchored Butterworth (degree-2 anchor, zero-phase order per pass, Gustafsson edges, regular grid with bounded linear interpolation); Savitzky-Golay in physical time (shift-window edges); penalized cubic spline (fixed transition, trapezoidal weights, natural edges); fractional divisor zero when `abs(trend) <= 1e-12` |
| `spectrum.grid` | Grid from the segment's first finite sample, `floor(span / cadence + 1e-9) + 1` points at the cadence, linear interpolation, at least 10 points, unused tail reported |
| `spectrum.detrend` | None, mean, or a least-squares line on the centered, scaled sample index |
| `spectrum.periodogram` | Periodic Hann (`get_window("hann", n, fftbins=True)`); `scipy.signal.periodogram`, `detrend=False`, one-sided, density scaling; `nfft = max(2048, 2**ceil(log2(n)))` |
| `spectrum.dpss` | `dpss(n, NW, Kmax=K, sym=False, norm=2)`; equal-weight mean of single-taper density periodograms at the same `nfft` |
| `spectrum.support` | Support duration `(n - 1) x cadence`; resolution `1 / support duration` |
| `spectrum.bands` | Integrate piecewise-constant density over Voronoi cells of bin centers (end cells extrapolated) by exact overlap; eligibility per [7.5](#75-spectral-availability-per-band-and-branch) |
| `spectrum.peak` | Bins with `low <= f <= high`; zero power when the sum is at most 1e-30; flat when every bin is close to the first, and tied when several are close to the maximum, with `rtol = 1e-12`, `atol = 1e-30` |
| `spectrum.adaptive` | Search range and `D` per [7.5](#75-spectral-availability-per-band-and-branch); near an edge when closer than `half_cells / D` |
| `detect.prepare` | Per segment: grid `linspace(t0, tN, round((tN - t0) / cadence) + 1)`; `butter(order, cutoff, fs=1/step, output="sos")`; `sosfiltfilt` on `x - x[0]` with SciPy's default pad length, then `+ x[0]`; mapped back by linear interpolation; a grid of at most pad length + 1 points, a cutoff at or above the grid's Nyquist frequency, or a nonfinite output gives `FILTER_UNSUPPORTED` |
| `detect.guide` | `min(multiplier x segment adaptive peak, nyquist_fraction x 0.5 / cadence)`; no peak gives unfiltered detection |
| `detect.percentiles` | `numpy.percentile`, linear method, on the segment's detector input |
| `detect.peak`, `detect.plateau` | [5.2](#52-detector-thresholds-by-mode) |
| `cycles.values` | Extrema, plateau height and slopes from the signal interpolated at cycle ends plus interior samples; slopes are adjacent differences; crossings interpolated inside the sample pair |
| `timing.edges` | Slope at the sample pair `searchsorted(t, crossing, "left")`; cycles with both crossings and nonzero slopes; medians per edge; rising on ties |
| `agreement` | [7.6](#76-timing-per-segment-aggregate-and-reference); cells use the reference segment's native duration |

### 14.3 Intended differences

| Behavior | Prototype | Version 1.0 |
| --- | --- | --- |
| Units | Minutes, cycles per minute | Seconds, hertz (normalized in comparisons) |
| Unavailable scalars | `NaN`, sometimes `False` for agreement | `None`; empty table cells unchanged |
| Near-zero fractional trend | Exception for the observation | `NaN` samples, `ZERO_DENOMINATOR`, a count |
| Trend fit cannot run (gap or support) | Exception | `FIT_FAILED` or `GAP_EXCEEDS_LIMIT`; later steps `UPSTREAM_UNAVAILABLE` |
| Fixed detector cutoff at or above Nyquist | Exception | `FILTER_UNSUPPORTED` on the detector branch only |
| Cycles crossing a footprint | Dropped, counted | Kept with `CROSSES_EXCLUSION`, excluded from summaries (summaries identical) |
| Missing readout column for an included ROI | Export fails mid-way | Plan issue before computing; export still blocked |
| Reader: odd trailing sample; mark at time zero | Sample removed; mark dropped | Both kept and reported |
| Detector-input fields | Stored per detector | One shared field; conversion requires the two to agree |
| Per-segment timing outside the reference segment | Not reported | Reported (new) |
| Status names | Mixed vocabularies | `Status` enum ([7.1](#71-availability-qualification-and-missing-values)) |

### 14.4 Golden comparisons: normalization and tolerances

| Prototype quantity | Normalization to 1.0 units |
| --- | --- |
| Times, durations, periods, widths (min) | x 60 |
| Frequencies, resolutions, cutoffs (cycles/min) | / 60 |
| PSD density (per cycles/min) | x 60 (per Hz) |
| Slopes (per min) | / 60 |
| Integrated band power, heights, levels, spreads, fractions, CV, counts | Unchanged |

| Field type | Tolerance (absolute + relative) |
| --- | --- |
| Statuses, counts, sample indices, segment and cycle membership, landmarks, booleans, matched harmonics | Exact |
| Times, durations, periods (s) | 1e-9 s + 1e-12 x value |
| Frequencies (Hz) | 1e-15 Hz + 1e-12 x value |
| PSD density, band power | 1e-12 x the case's largest value + 1e-9 x value |
| Heights, levels, spreads, slopes | 1e-12 x the signal's range + 1e-9 x value |
| Fractions, CV, error cells | 1e-12 + 1e-9 x value |

Any exact-field mismatch fails unless an expected-difference test documents
it. The padded periodogram is part of the contract: for a 300-sample sine of
0.26667 cycles/min sampled every 0.1 min, the padded estimate peaks at
0.2685546875 cycles/min, while an unpadded periodogram peaks at
0.2666666667 cycles/min. Version 1.0 must report the padded value.

## 15. Open decisions

Each recommendation is a proposal for the maintainer.

### 15.1 Time units

| Option | Benefits | Costs |
| --- | --- | --- |
| Minutes everywhere (the prototype) | No conversion of existing settings or outputs | Non-SI; SciPy expects hertz; the retired MATLAB application used seconds; `_min` collides with "minimum" |
| **Seconds canonical, declared entry unit (recommended)** | SI; one canonical unit; entry and display can still use minutes | Conversion in migration and golden comparisons ([14.4](#144-golden-comparisons-normalization-and-tolerances)) |
| Unit-aware quantities (for example pint) | Conversion errors impossible inside the package | Dependency, slower numerics, friction with `mypy --strict` |
| Unit-agnostic numbers with a unit tag | No conversion | Silent mixing of units across objects |

Concretely: arrays, results and tables use seconds and hertz (`_s`, `_hz`);
TOML files declare `time_unit` and convert exactly
([5.7](#57-exact-numbers-and-settings-identity)); the settings identity uses
the SI floats, so the entry unit cannot change it; readers require the
source unit; the display unit is a preference; canonical exports exist only
in seconds, with no converted tables; minute-based prototype constants stay
as version-1 rules (15.9).

### 15.2 Array container

| Option | Benefits | Costs |
| --- | --- | --- |
| **numpy arrays in frozen dataclasses, `FrozenMap` mappings (recommended)** | Minimal dependencies, precise types, read-only arrays | Small table code; pandas only as an optional output |
| xarray | Labeled dimensions and attributes | Pulls in pandas; ragged windows fit poorly; weak static typing |
| pandas | Familiar tables | Mutable, weakly typed, heavy import |

### 15.3 Window bounds

| Option | Benefits | Costs |
| --- | --- | --- |
| **Closed bounds, exact comparison, explicit snapping (recommended)** | Identical membership to the prototype; no hidden tolerance | A rule against shared samples; a typed bound can miss a displayed sample by rounding unless snapped |
| Closed bounds with a tolerance | Forgiving entry | Not prototype-equivalent: it adds boundary samples |
| Half-open with the final stop included (MATLAB refactor) | Partitions compose | A special case; converted bounds on a sample lose it |
| Half-open | Simplest arithmetic | Cannot end at the last sample |

The converter's membership check and one-float bound adjustment
([8.8](#88-migration-from-the-prototypes-saved-layout)) keep exact
comparisons safe across the unit change.

### 15.4 Project file format

| Option | Benefits | Costs |
| --- | --- | --- |
| **Directory of TOML, CSV and JSON files with a save journal (recommended)** | Diffable, readable in spreadsheets and R, recoverable by hand, proven in the prototype | Many small files; CSV samples load slower than binary |
| SQLite | Real transactions | Opaque to version control and spreadsheet users |
| HDF5 or NetCDF | Efficient arrays | Heavy dependency; awkward for small edits |
| Zip container | One file | Rewritten on every save |

If CSV loading becomes slow, add a disposable `samples.npz` cache keyed by
digest.

### 15.5 Settings format and identity

| Option | Benefits | Costs |
| --- | --- | --- |
| **TOML, integer schema version, exact decimal reading, `float.hex` canonical form, `tomlkit` writes (recommended)** | Comments, readable, lossless identity, comment-preserving edits | One extra pure-Python dependency |
| Exact rationals stored in settings objects | Lossless for any entry unit | Awkward public types (`Fraction` fields) |
| JSON | Universal | No comments |
| YAML | Expressive | Implicit typing pitfalls, extra dependency |

### 15.6 Prototype saved projects

| Option | Benefits | Costs |
| --- | --- | --- |
| **Convert once, with a dry run and an exact membership check (recommended)** | One writable format; prototype quirks isolated in one module; verifiable | Two copies during the transition; rerun after any prototype edit |
| Also a read-only legacy interface | Side-by-side inspection | More surface; deferred to 1.x |
| Read the prototype layout as a supported format | No conversion | Ties the package to prototype files and vocabulary |

### 15.7 Facade naming

| Option | Benefits | Costs |
| --- | --- | --- |
| **`analyze`, `analyze_many` (recommended)** | Stateless, picklable, mirrors the steps | Generic verb |
| `measure`, `measure_many` | Domain word | Less common |
| `Analyzer(settings)` class | Groups state | A second home for settings |
| `calculate_readout` | Familiar to prototype users | Names a readout, not an observation |

### 15.8 Dependencies

Core: numpy, scipy, `tomlkit`. Extras: `gui` (PySide6, pyqtgraph), `xls`
(xlrd), `plot` (matplotlib), `tables` (pandas for `to_pandas`). Parquet
output and its `pyarrow` extra come later.

### 15.9 Minute-based prototype constants

The prototype rounds steps to four decimal minutes when inferring the cadence
and uses absolute tolerances of 1e-9 min. **Recommendation:** keep them as
version-1 rules for equivalence, then replace them with relative rules in a
later rule version once the research project has adopted 1.0. Alternative:
change them now and accept golden differences.

### 15.10 Intended differences

**Recommendation:** approve the list in [14.3](#143-intended-differences).
The consequential items are statuses instead of exceptions for near-zero
fractional trends, trend-fit failures and a fixed cutoff above Nyquist, and
keeping rejected cycles visible.

### 15.11 Smaller decisions

| Decision | Recommendation | Alternative |
| --- | --- | --- |
| Default trend method | `none`, recorded explicitly; new-project setup asks per readout | No default (the prototype required one) |
| Display preferences location | User configuration folder keyed by project ID | Ignored folder inside the project |
| Readout-specific exclusion | A sample exclusion over the window (inclusion stays readout-independent) | Readout-scoped `Exclusion` |
| Author names | Explicit actor for saves and reviews; `include_history=False` for exports leaving the lab | Store operating-system user names |
| First-pass detectors | Temporary test oracle, deleted once golden tests cover their cases | Delete now |

## 16. Proposed implementation sequence

The sequence builds an early vertical slice and starts private equivalence
checks as soon as it works.

| Stage | Deliverables | Stop rule |
| --- | --- | --- |
| S0. Capture references (in the research project) | Manufactured trace suite; prototype outputs at a pinned commit for every case; normalization script; inputs and references copied to this repository | Every case has inputs, settings and references, and a rerun reproduces them |
| S1. Skeleton | `pyproject.toml` (Python 3.13+, MIT, src layout, extras), `py.typed`, ruff, `mypy --strict`, pytest, import-linter, contract tests, CI on Windows and Linux | CI passes; `import pkg` opens no file and loads no optional dependency |
| S2. Vertical slice | `model` (time base, cadence, readouts, windows, exclusions, footprints, observation, identities, labels); `settings` (schema, TOML, identity); `compute` (trend, support, spectra, detectors, summaries, timing, agreement); serial `analyze_many`; `export_results`; a minimal view-only inspector for one CSV recording | Every golden case matches within [14.4](#144-golden-comparisons-normalization-and-tolerances) or has an expected-difference test; exported tables reload; rule and identity tests pass |
| S3. Private equivalence (in the research project) | A thin adapter runs the slice on the project's saved observations and compares with its current outputs | Every difference is fixed or documented as intended; the comparison reruns on each slice change |
| S4. Curation and projects | Curation model, edits, drafts, reviews, project layout, transactions, plans, snapshots, importing, MetaFluor reader, converter | Crash-injection tests recover every interrupted save; conflicts are detected; a manufactured prototype-format project converts with identical membership; plan binding tests pass |
| S5. Inspector editing | Trim, step-to-sample, exclude, concerns, reviews, undo and redo, save, settings preview | pytest-qt scenarios pass; a new user completes the trim-exclude-save task on the synthetic project |
| S6. Release 1.0 | User guide, method notes, examples, changelog | Every 1.0 item in [section 1](#1-purpose-users-and-scope) is done, budgets are met, and the research project's private comparison passes |
| Later | Parallel batch, sweeps, recurrence, disk cache, plug-in registries, project-wide desktop views | Each starts with a named need |
