# OscAr Python API design

Purpose: specify the data model, numerical behavior and interfaces for the port.
Read when: implementing a package feature or checking its result against a reference.
Update when: a supported workflow, calculation rule or interface changes.

The [installed Python interface](../../src/oscarkit/__init__.py) and the
[starter script](../../src/oscarkit/example/measure.py) show what runs today.
The [delivery order](../project.md#delivery-order) identifies the next task.
The signatures, schemas and test cases below describe the intended design
unless a section identifies a working implementation.

## Status of this design

Build only what the next slice needs. The sections below fall into three
groups. A deferred feature needs its trigger, not just its description here.

| Status | Sections |
| --- | --- |
| Implemented, in a first form | 4.2 sampling interval; 4.6 windows; 4.7 masks, footprints and bridges; 6.2 the spectrum step; 8 the single-recording project; 9 readers; 13 method checks; 14 rules, differences and tolerances |
| Next, in slices R1 and R2 | 6.1 one composition with a shared support result; 6.2 detector preparation separate from detection; 7.1 statuses; 7.2–7.4 detector-neutral records and groups; 5.1 settings sections and schema version; a settings identity from 5.7; complete settings for each readout instead of the overrides in 5.3; a column dictionary from 7.7; sample exclusions from 8.3 |
| Deferred until a trigger | Data and computation identity (4.8, 6.3) until background computation or caching; exact decimal settings, entry units and comment-preserving rewriting (5.6–5.7) until a user must edit settings in minutes; `ResultSet`, caching and cancellation (6.5) until batch or background work; the `Edit` protocol (8.4) until an edit history view; plans and snapshots (8.7) until project-wide export; the inspector view model (10.2–10.3) until the desktop rebuild; extension points (11); `FrozenMap` (4.1) until a hashed record needs a mapping; ROI trees (4.4) and computed ratios (4.3) until a project needs them |

The [vocabulary proposal](vocabulary.md) may rename terms used below. The
[reproduction target](reproduction.md) lists which prototype measurements
are covered.

The package replaces the retired MATLAB application. Scripts, batch jobs and
an optional desktop application call one API. The design draws on a working
Python prototype written inside a research project ("the prototype"), a small
first-pass rewrite and a retired MATLAB refactor. Examples use manufactured
data only: readouts `signal_a` and `signal_b`, ROIs `R1` to `R3`, windows
`w01` and `w02`.

## Central choices at a glance

1. **One computation path in a fixed order.** Build the observation from the
   selected window samples. `oscarkit.analyze(observation, settings)` fits the
   trend, corrects the signal and determines measurement support. Spectra and
   both detectors use that support. [Pipeline order](#61-pipeline-order)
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
   rules, concerns and notes are curation records. A snapshot exports a
   frozen observation plan and requires complete, identity-matched results.
9. **A small first delivery.** Open a workbook, measure one trace, display its
   events and export the same result. Add saved sessions before the remaining
   numerical methods. [Delivery order](../project.md#delivery-order)

## Terms

| Term | Meaning in this API |
| --- | --- |
| Recording | One acquisition: one time axis, one or more channels, many ROIs |
| Channel | A source column per ROI, such as an acquired intensity or a ratio already calculated by the instrument |
| Readout | A signal analyzed per ROI, defined pointwise from channels |
| ROI | Region of interest; ROIs form a tree of parents and children |
| Window | A curated closed time interval of one recording with a condition label |
| Observation | One readout of one ROI in one window; key (recording, window, ROI, readout) |
| Sampling interval (`cadence_s`) | The nominal time between acquired samples. Cycle cadence describes the interval between matching event landmarks. |
| Segment | A maximal run of usable samples; missing values, long steps and unbridged exclusions end it |
| Support | The segments, samples, cycles or intervals behind a value |
| Exclusion | A curated decision with a reason that removes a recording, window, ROI or ROI-in-window |
| Sample exclusion | A curated time span, with a reason, whose samples are not observations for named readouts and ROIs |
| Footprint | The time span an excluded run removes from measurement, bounded by its native neighbors ([4.7](#47-exclusions-sample-exclusions-and-the-repair-footprint)) |
| Bridge | Bounded linear interpolation across a short excluded run, used only inside regular-grid steps |
| Concern | A recorded problem at a scope; it does not exclude data |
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
| Script author | Open a workbook or CSV, measure a trace and export | `read_workbook` or `read_csv`, `analyze`, `export_results` |
| Desktop user | Open a recording, inspect the same result, trim, save and resume | The optional desktop calls the headless functions |
| Batch user | Measure saved observations and export them with their settings | `open_project`, `plan_observations`, `analyze_many`, `export_snapshot` |

**Planned for version 1.0** are Excel and CSV import, explicit settings, spectra,
both event detectors, cycle measurements and serial batch. One researcher
can inspect a recording, edit a saved project and export results with their
sample membership, units, settings and exclusion reasons. The starter
project is part of the installation. [Starter design](workflow.md#the-starter-project)

**Later, for a named need** are waveform recurrence, settings sweeps,
parallel workers, project-wide desktop views, plug-in discovery, and a
one-way converter for an existing project. Scientific and technical records
from an older application remain readable at their original revision.

**Out of scope:** image processing and ROI segmentation, acquisition control,
group statistics and mixed-effects models, automatic rhythm or detection
labels, recommended biological presets, multi-user editing, study-specific
reports.

## 2. Design principles

| Principle | Consequence for the API |
| --- | --- |
| One computation path | `analyze` is the only composition of steps. Batch, export and the desktop consume its results. |
| Explicit inputs | Every computing function receives its settings as an argument; the cadence travels in the observation. No defaults read files or environment variables. |
| No import-time effects | `import oscarkit` reads no project data or settings and loads no optional library. |
| Immutable values | Frozen dataclasses, read-only arrays, `FrozenMap` mappings. Edits return new values. |
| Native samples are the record | Steps never sort, drop or move observed samples. Regular-grid steps may interpolate within bounded limits and report how many values they filled. |
| Identity covers every numerical input | Data identity includes the cadence and the exclusion mask; settings identity covers every scientific choice; algorithm identity covers every versioned rule. |
| Descriptive labels stay separate | Renaming a condition or ROI role preserves the values on a fixed observation. An exclusion can change eligibility. A sample mask changes the input to the calculation. |
| Unavailable is not zero | Every value has an availability status. Unavailable scalars are `None`. |
| Qualification is not availability | Support tiers and "supported cadence" describe how well a measured value is supported; they never remove it. |
| Curation is data | Exclusions and rules carry their scope and reason. Settings contain no recording identities. |
| Methods stay separate | Spectra and detectors are separate measurements; their agreement is descriptive. |
| Seeds are not decisions | Generated candidates (window bounds, ROI parents, sample anomalies) are suggestions until accepted. |
| Errors for misuse, statuses for data | Invalid settings or malformed files raise. A value the data cannot support returns a status. |

## 3. Package layout and dependencies

Start with six responsibilities under `src/oscarkit`. Add a module when its
first caller exists. Private files within a responsibility can separate a
large numerical method or file reader as the port grows.

| Component | Responsibility | Dependencies inside the package |
| --- | --- | --- |
| `model` | Recording, window, region, observation, result, units and availability types | None |
| `settings` | Validated method choices, TOML text and settings identity | Value types in `model` |
| `compute` | One `analyze` pipeline and serial `analyze_many`. Port trend, spectrum and event routines as each is needed. | `model` and `settings` |
| `io` | Decode Excel and CSV, apply the same recording mapping, and serialize settings and existing numerical results. | `model` and `settings` |
| `project` | Saved decisions, drafts, resume, atomic saves, observation plans and named exports. | The headless components above |
| `desktop` | Selection, background requests, plots and editing. Keep state that can be tested without widgets in a Qt-free file here. | The headless API. Only the widget and launcher code imports Qt. |

`oscarkit.__init__` exposes the documented calls. A script can analyze arrays or
open one recording without creating a project. The inspector calls the same
reader and calculation, then draws their returned arrays. A writer consumes
the result and its recorded settings. Compare one exported event with its
plotted coordinates to exercise these boundaries.

The core installs NumPy and SciPy. The `excel` extra supplies the workbook
readers. The `gui` extra includes both readers, Qt and pyqtgraph.
Load optional engines at the point of use. Test the installed headless
package with Qt absent. Keep caches, rule tables, synthetic generators and
plot styles with their first consumer. Public extensions and additional
packages can follow a demonstrated second use.

## 4. Data model

### 4.1 Conventions

- Value classes are `@dataclass(frozen=True, slots=True, kw_only=True)`.
  Classes that hold arrays set `eq=False` and compare by identity; their
  keys and identities carry equality.
- `freeze(values)` copies caller data into immutable backing storage, such
  as a bytes buffer, and exposes a read-only NumPy view. An owning array
  with its write flag cleared can enable writes again. Unpickling restores
  immutable backing so a cached identity still describes the exposed values.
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
| `ProtocolMark` | `time_s`, `label`, `source` (`reader` or `user`), optional `source_row` and `source_time_s` | An imported mark retains its source row, source timestamp and label when present. `time_s` uses the recording's analysis origin. |
| `SourceInfo` | `source_name`, `path` (project-relative when saved), `sha256`, `reader`, `reader_version`, `options` (`FrozenMap`), `notes` (tuple) | An unsaved recording carries its source name, digest and import options in memory. |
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

def window_slice(time_s: FloatArray, start_s: float, end_s: float) -> slice: ...
def snap_to_sample(timebase: TimeBase, value_s: float,
                   direction: Literal["nearest", "previous", "next"]) -> float: ...
```

**Membership is exact** (rule `window.membership@1`): a sample belongs to a
window when `start_s <= t <= end_s`, with no tolerance, exactly as the
prototype compares. `model.window_slice` accepts a recording time array and
returns the half-open index slice of those samples. `TimeBase.index_range`
will delegate to it when the recording model lands. Dragged bounds keep their
raw values. Moving a bound onto a sample time is an explicit editing action
(`snap_to_sample`), used by the desktop's step-to-sample command.

Validation: `start_s < end_s`; both inside the recording span; at least one
sample; no sample in two windows of one recording; no window across a
protocol mark unless the edit records `allow_mark_crossing=True` with a note.

For adjacent exposures, show which window contains the sample at the mark.
On a 30 s grid, if 60 s starts the second exposure, the first can end at
30 s and the second start at 60 s. Entering 60 s for both bounds would count
the sample twice. Show the conflict and let the researcher step either bound.

### 4.7 Exclusions, sample exclusions and the repair footprint

| Type | Fields (type) | Rules |
| --- | --- | --- |
| `Scope` | `recording_id`, `window_id`, `roi_id`, `readout` (each str or None) | Kind follows the fields: recording, window, ROI, ROI in window, observation |
| `Exclusion` | `exclusion_id`, `scope`, `reason` | Scope is recording, window, ROI or ROI in window; never readout-specific |
| `SampleExclusion` | `exclusion_id`, `recording_id`, `start_s`, `end_s` (closed), `readouts`, `rois` (frozensets or None = all), `reason`, `rule_id` | Time-based, so it can start before a window and end inside it |
| `AfterGapRule` | `rule_id`, `recording_id`, `samples` (int), `gap_intervals` (float = 1.5), `readouts`, `rois`, `reason` | Expands on the full recording: offsets 0 to `samples - 1` after every step above `gap_intervals` x cadence |

- Effective inclusion of (recording, window, ROI) is true when no
  `Exclusion` covers it. It is the same for every readout. A narrower scope
  never re-includes what a broader scope excludes.
- Every exclusion and rule needs a specific nonblank reason.
- A readout-specific problem is a sample exclusion for that readout. If it
  covers a whole window, the observation reports `ALL_EXCLUDED`.
  Its saved times stay fixed when a window moves. Extending the window can
  therefore admit new samples of that readout. [Product decisions](../project.md#product-decisions)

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

def build_observation(recording: Recording, window: Window | None, roi_id: str,
                      readout: ReadoutSpec, *,
                      sample_exclusions: Sequence[SampleExclusion] = (),
                      rules: Sequence[AfterGapRule] = ()) -> Observation: ...
def observation_labels(recording: Recording, window: Window, roi_id: str,
                       readout: ReadoutSpec) -> ObservationLabels: ...
```

Passing `window=None` selects the entire recording, including a recording
with one sample. Its raw value and original row remain available for inspection.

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
| | `minimum_range` (float >= 0, default 0) | A measured segment at or below this literal floor contributes zero events. The floor uses the detector signal's units. |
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

The working fixed filter uses `[detector_input].lowpass_cutoff_hz` and
has order two per pass (`detect.fixed_lowpass@1`). Omitting the cutoff
keeps smoothing off. Spectra always use the unsmoothed corrected signal.
The settings table above also describes proposed methods. The prototype's
spectrum-guided cutoff comes in slice R6 as an explicit option, never a
default. [Detector filter guide](../../docs/peaks.md#smooth-only-the-detector-input)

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
schema = "oscarkit.settings"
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

Build the observation in step 1. `analyze` performs the remaining steps in
order. The prototype fits the trend on the window and determines measurement
support after correction.

1. **Window samples.** Build the observation once with `window_slice` and
   the exclusion mask. Derive footprint bounds from native indices in that
   mask. Keep the links to exclusion reasons with curation.
2. **Trend-fit support.** Retained samples (finite and not excluded). With
   `baseline.split = "never"`, one fit spans the whole window, so it can span
   measurement breaks: a step longer than `max_gap_intervals` that the trend
   method's own `max_interpolation_gap_s` still allows. With `"at_breaks"`,
   separate pieces are fitted on the blocks that the gap and bridge rules
   define on the uncorrected signal. `"when_excluded"` reproduces the
   prototype: pieces only when the observation has excluded samples. A piece
   with fewer samples than its method needs gets no trend.
   The anchored Butterworth fit needs at least `max(5, 2 * order + 1)`
   retained samples and as many internal grid points. Its direct-form filter
   must have stable poles. Before filtering, its single-pass gains at zero
   and the cutoff must match 1 and $1/\sqrt{2}$ within $10^{-6}$ relative
   error. An unsupported filter leaves the fit unavailable. The returned
   grid interval, count and unused tail describe the successful fit.
3. **Correction.** Corrected values are `NaN` at missing, excluded, untrended
   and zero-denominator samples.
4. **Measurement support.** Resolve each footprint's bridgeability on the
   corrected values with the current gap and bridge settings. Record that
   decision in `SupportResult`. Changing the bridge limit reuses the
   observation and recomputes support. The policy selects measured segments.
   The longest native duration determines the reference segment, with the
   earlier segment winning a tie.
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

The standalone Hann step is available as
`estimate_spectrum(observation, settings, *, detrend="constant", segment=None)`.
It uses the same trend and stretch selection as peak analysis. It runs
without the detector, a saved project or a cohort. The [spectrum guide](../../docs/spectrum.md)
gives its units, measured support and a known example.
Its `band_power(low_hz, high_hz, minimum_cycles=2)` method reports
power in a supported positive-frequency band. Bands above Nyquist or too
short at their lower edge return a reason. Each call uses the existing
spectrum and requires no choice of spectral peak.

Steps live in `oscarkit.compute`, take model and result objects, and return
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

For an executable example today, run the [packaged measurement script](../../src/oscarkit/example/measure.py).
For saving and reopening one recording today, use the [project and draft methods](#8-projects-and-curation).
The examples below show the proposed batch workflow and additional project interfaces.

```python
# Intended public names as their implementations become available
analyze, analyze_many, computation_identity, build_observation, observation_labels,
read_workbook, read_csv, create_example, open_project, create_project,
plan_observations, export_results, export_snapshot,
load_settings, save_settings, infer_cadence, Status
```

```python
from pathlib import Path
import oscarkit
from oscarkit.io import ColumnMapping
from oscarkit.model import FromChannel, ReadoutSpec, Window

# This headerless sheet uses minutes. Column 2 holds one region's saved ratio.
mapping = ColumnMapping(header=False, time_column=1, time_unit="min",
                        channels={"ratio": {"R1": 2}})
imported = oscarkit.read_workbook(Path("rec01.xlsx"), mapping, recording_id="rec01")
recording = imported.recording
readouts = (ReadoutSpec(key="ratio", label="Calcium ratio",
                        expr=FromChannel("ratio"), unit="ratio"),)
windows = (Window(window_id="w01", start_s=60.0, end_s=1500.0, condition="A"),
           Window(window_id="w02", start_s=1740.0, end_s=1830.0, condition="B"))
settings = oscarkit.load_settings(Path("settings.toml"))          # 2. explicit settings file

observations = [oscarkit.build_observation(recording, w, roi.roi_id, r)   # 3. every top-level ROI
                for w in windows for roi in recording.rois.roots() for r in readouts]
results = oscarkit.analyze_many(observations, settings)           # 4. serial batch

first = results.get(observations[0].key)                     # 5. statuses, not zeros
cadence = first.timing["peak"].aggregate.selected.level
print(cadence.status, cadence.mean_s, first.timing["peak"].cadence_supported)

labels = [oscarkit.observation_labels(recording, w, roi.roi_id, r)
          for w in windows for roi in recording.rois.roots() for r in readouts]
oscarkit.export_results(results, Path("out"), labels=labels)      # 6. tables, settings, manifest
```

The project route plans, analyzes and exports one frozen plan:

```python
project = oscarkit.open_project(Path("my-project"))
plan = oscarkit.plan_observations(project, population="roots")
results = oscarkit.analyze_many(plan.observations.values(), project.settings,
                           steps=plan.steps, cache=project.memory_cache())
oscarkit.export_snapshot(project, "first-look", plan=plan, results=results)
```

### 6.5 Batch, caching, progress and cancellation

```python
def analyze_many(items: Iterable[Observation], settings: AnalysisSettings, *,
                 steps: Collection[Step] = DEFAULT_STEPS, cache: ResultCache | None = None,
                 progress: Callable[[Progress], None] | None = None,
                 cancel: CancelToken | None = None,
                 on_error: Literal["record", "raise"] = "record") -> ResultSet: ...

@dataclass(frozen=True, slots=True, kw_only=True, eq=False)
class ResultSet:
    results: FrozenMap[ObservationKey, ObservationResult]   # key order
    settings: AnalysisSettings           # frozen settings used for this batch and its export
    complete: bool                     # False after cancellation
    def get(self, key: ObservationKey) -> ObservationResult: ...
    def features(self, catalog: FeatureCatalog = DEFAULT_CATALOG) -> FeatureTable: ...
    def events(self) -> EventTable: ...
```

- **Serial in 1.0.** Batch accepts observations from a script or the
  included observations of a saved plan. The project supplies the plan's
  requested steps. With
  `on_error="record"`, an unexpected exception becomes status `ERROR` with
  its text; other observations continue.
- **Caching.** `ResultCache.get(key, identity)` and `put(key, identity,
  result)` use `(ObservationKey, ComputationIdentity)`. `MemoryCache` is a
  least-recently-used (LRU) cache. A disk cache is later work and never
  authoritative.
- **Duplicate keys.** Reject a repeated observation key before assembling
  the result set. Otherwise a later value could overwrite its neighbor.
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
| `SupportResult` | `status`, `policy`, footprints with their resolved bridgeability, `segments` (index range, times, `n_retained`, bridged spans), `measured`, `reference`, `retained` (array), `observed_duration_s` |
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
| `inventory` | Planned observation, including exclusions | key, labels, `included`, `exclusion_ids`, `exclusion_reasons`, expected identity |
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

The first slice uses `Draft.start(recording, settings)`, `set_window(Window(...))`,
`exclude(window_id, roi_id, reason)`, `set_settings`, `undo` and `redo`.
`draft.observation(window_id, roi_id, channel)` builds the native observation
for `analyze`. Exclusions at this scope return status `excluded` and carry the
reason in the feature export. A window note records the reason for a trim.
`Project.create(path, draft)` and `Project.open(path)` expose the saved `draft`.
`project.save(draft)` returns the rebased draft. The first schema writes
`project.toml`, `settings.toml`, and one fixed `recordings/recording/` folder
with `recording.toml`, `samples.csv`, `marks.csv`, `windows.csv` and
`exclusions.csv`. The fixed path keeps source file names out of project paths.
Region and column metadata live in the recording file.

`draft.preview_reimport(recording)` reports added, missing and ambiguous
regions. `draft.reimport_recording` stages a replacement as an undoable edit.
Supply an old-to-new match for uncertain regions. A region with an exclusion
needs a replacement to carry that reason. Confirm any row overrides on the
replacement when its digest differs. Existing row overrides are never copied
into the replacement reader.

### 8.1 Three artifact tiers

| Tier | Examples | Rules |
| --- | --- | --- |
| Source | Acquisition exports; normalized samples written once at import | Read-only; never renamed or cleaned. Re-import is an explicit operation with a reconciliation report. |
| Curated decisions | Windows, ROI parents, exclusions, sample exclusions, rules, concerns, notes, settings | A save commits changes atomically. Seeds become decisions only when accepted. |
| Generated outputs | Snapshots, tables, caches, figures | Reproducible from the tiers above; never read back as inputs, except a snapshot opened read-only. |

### 8.2 On-disk layout

Version 1 uses the single-recording files listed in [Projects and curation](#8-projects-and-curation).
The layout below also shows files proposed for later features.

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
        concerns.csv  notes.csv
    outputs/snapshots/<name>/     generated exports
    .oscarkit/                    lock, revision.json, temporary save journal
```

Text files diff in version control and open in spreadsheets and R. Curation
files live beside their recording, so one recording's save touches few files.
Display preferences live outside the project ([10.5](#105-display-preferences)).
Nothing overwrites curation by default: `create_project` refuses an existing
folder, `import_recording` refuses an existing recording ID, and
`reimport_recording` previews changes by stable ROI and channel identifiers.
Reordering columns preserves their decisions. Added, missing or ambiguous
identifiers appear in the report. Conflicting or unmapped decisions remain
available with their original identities until the researcher resolves them.
Save the new recording only after the researcher accepts the reconciliation.

The reader stores both the requested selection and the resolved one-based
columns with the source digest. A reordered named header can identify the
same region. Positional selections and the local `R1` assigned to a sole
unlabeled ratio need an explicit match when the source digest changes.
The same constraint applies to overrides that refer to individual source rows.

### 8.3 Curation model

| Type | Fields | Rules |
| --- | --- | --- |
| `RecordingCuration` | `recording_id`, `windows`, `rois` (parent links), `marks`, `metadata`, `exclusions`, `sample_exclusions`, `rules`, `concerns`, `notes` | Pure value; `inclusion(window_id, roi_id) -> Inclusion`; `exclusion_mask(timebase, roi_id, readout)` |
| `Inclusion` | `included`, `exclusions` (every covering exclusion, broadest first) | Inclusion is readout-independent |
| `Concern` | `concern_id`, `scope`, `category`, `text` | An optional observation about the data. It can coexist with inclusion and export. |
| `Note` | `note_id`, `scope`, `text` | Free text |
| `InventoryRow` | `key`, `labels` (`ObservationLabels`), `included`, `exclusion_ids`, `exclusion_reasons` | Curation metadata for one planned observation; joins numerical results by key |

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
    undo_stack: tuple[AppliedEdit, ...] = ()           # AppliedEdit(edit, before)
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
| `AddConcern`, `AddNote` | any | Scope and text |
| `SetRoiParent(roi_id, parent_id, reason)` | ROI | No cycles |

`EditContext` supplies the time base, readouts and identifier source. Drafts are immutable values; `apply` pushes the prior
state and clears redo. Navigation, zoom and recomputation never create edits.
After a save the draft rebases and keeps its history; undo after a save is a
new pending change. `affected()` names the observations to recompute.

### 8.5 Resuming a session

Opening a workbook starts an in-memory session. **Save as project** writes
the source identity, mapping, normalized samples, settings and current
curation into a writable folder. Opening that folder reconstructs the
recording and windows even when the original workbook has moved.
Opening an existing project reads its saved state. A dirty session offers
Save, Discard and Cancel on close. A failed save keeps the draft available.

Restore the last region, window, readout and zoom from local display
preferences when they still exist. A project opened on another machine
starts with its saved decisions and fits the trace to the screen.
The current single-user product decision is recorded in
[project context](../project.md#product-decisions).

### 8.6 Saving a project

`project.save(draft)` commits one coherent revision. In the first lab
session a researcher can trim a window, save it, close the application and
open it from Python. Both entry points must select the same native samples.

1. Take a short project lock. Compare the input file digests with the
   revision the editor opened. If someone changed a CSV in Excel, identify
   the file and keep the pending edit for reconciliation.
2. Validate all changes before writing. Stage the new files on the same
   filesystem and flush them. Use atomic replacement for an individual CSV.
3. When a save touches several files, keep a temporary journal of their
   before and after digests and replacement data. Include the revision in
   the transaction. OscAr readers use the same lock and open a complete revision.
4. On reopen, finish an interrupted save when the files match its before or
   after versions. If a file differs from both, preserve it and report the
   conflict. Remove the journal after a successful commit.

Settings and curation use the same save path. Keep undo in the editing
session. Checksums identify file contents and detect an interrupted or
conflicting save. The [session tests](../../tests/test_project.py) terminate a
writer after the first replacement and check that reopening completes the
commit. A conflict keeps the external bytes and the pending draft. A conflict
during recovery also keeps the journal. A researcher can save an open draft
to a new folder for reconciliation.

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
                    results: ResultSet,
                    include_samples: bool = True) -> ExportInfo: ...
```

The plan is the preview that the desktop shows before export. Export binds to
it:

1. **Frozen inputs.** Export re-plans from the saved project; the new
   `plan_id` must equal `plan.plan_id`, otherwise `StalePlanError`. Plans
   built with drafts cannot be exported.
2. **Complete, matching results.** Every included row needs exactly one
   result whose identity equals `plan.expected[key]`; no other keys; a
   complete result set. Otherwise `ResultMismatchError` lists the keys.
   Calculate missing results through `analyze_many` before calling export.
   Writing a snapshot consumes the supplied results and their recorded settings.
3. **Separate metadata.** `inventory.csv` comes from the plan's rows
   (labels, inclusion and reasons). Numerical tables come from
   the results. Neither is derived from the other.
4. **Input issues.** Report unresolved input mappings before writing the
   snapshot. Keep excluded observations and unavailable measurements visible.
5. **Atomic output.** Files go to `<name>.partial/`, renamed to `<name>/`
   after the manifest is written. Names are never reused.

| File | Content |
| --- | --- |
| `manifest.json` | Schema and version, name, UTC export time, `plan_id`, project ID and revision, settings identity per readout, algorithm identity and rule versions, package and dependency versions, Python version, platform, source-control revision when available, row grain and count of every table, counts by status, window membership rule, time unit, the statement "every planned observation appears in inventory.csv with its exclusion reasons", SHA-256 of every file |
| `inventory.csv` | One row per planned observation ([7.7](#77-feature-tables)) |
| `features.csv`, `features_wide.csv`, `data_dictionary.csv`, `events.csv.gz` | Numerical tables with identity columns |
| `settings.toml`, `settings_resolved.json` | Saved settings and the canonical form per readout |
| `project/` | `project.toml`, curation files, and `samples.csv` when `include_samples` |

The working `export_results(results, directory)` accepts one stored result
or several distinct observations. It publishes `features.csv`, `events.csv`
and `manifest.json` together in a new run folder. The manifest records the
settings used for each result. The script and inspector share this exporter.
The planned project snapshot adds curation and revision information.
`open_snapshot(path)` will verify its digests before opening it read-only.

### 8.8 Migration from the prototype's saved layout

An adopter can convert a copy of an older project once its required
features exist. Start with a mapping in the adopting project. A shared
converter can follow when another project needs the same operation.
The following checks apply at that point.

```python
def convert_prototype_settings(document: Mapping[str, object]) -> SettingsConversion: ...
def convert_legacy_project(source: Path, destination: Path, layout: LegacyLayout, *,
                           rule_reasons: Mapping[str, str],
                           dry_run: bool = False) -> MigrationReport: ...
```

- `LegacyLayout` is a small TOML mapping of file names, column names,
  boolean spellings, the top-level ROI flag column (checked against parent
  links, then dropped), metadata fields to keep, and the source time unit.
  Keep the source-specific layout and historical records with the adopter.
- The converter never modifies the source, refuses an existing destination,
  and gives identical output on repeated runs.
- **Exact membership check.** For each window the converter computes the
  prototype's index range with its own comparison on minute values. Times and
  bounds then convert exactly from their decimal text (x 60, rounded once).
  The converted range must be identical. If rounding makes a boundary sample
  enter or leave, the converter moves that bound to the adjacent float
  (`math.nextafter`) only if the resulting window passes validation and
  preserves every sample index. Report an unresolved window in the dry run
  and stop conversion if exact membership cannot be represented.
- **Cadence.** The converter computes each recording's cadence with the
  prototype's rule on the minute values, converts it exactly and stores it in
  `recording.toml`, so observations keep the prototype's cadence.
- Recording, window, ROI and local exclusions become `Exclusion` records
  with their reasons. Local "include" rows with text become notes. Concerns
  and notes keep their identifiers. Preserve any historical inspection records
  in the source archive with their original meaning. Generated protocol marks
  become `ProtocolMark` records.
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

The working readers and TOML loaders live in `oscarkit.io`. The
[results writer](../../src/oscarkit/_exports.py) consumes stored observations
and settings. Project transactions own saved edits. The signatures below
include the planned project-file operations.

```python
@dataclass(frozen=True, slots=True, kw_only=True)
class ImportResult:
    recording: Recording
    issues: tuple[ImportIssue, ...]        # kind, message, row (one-based), column
    suggestions: tuple[Suggestion, ...]    # seeds: windows, ROI parents, sample exclusions

def read_workbook(path: Path, mapping: ColumnMapping | MetaFluorOptions | None = None, *,
                  sheet: str | None = None, recording_id: str) -> ImportResult: ...
def read_csv(path: Path, mapping: ColumnMapping, *, recording_id: str) -> ImportResult: ...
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

**Excel files.** `read_workbook` opens both first-trial inputs without an
Excel installation. Use `xlrd` for binary Excel (`.xls`) and `openpyxl`
for Office Open XML (`.xlsx`). Choose the decoder by file format and
the recording mapping by sheet contents. Use the sole matching sheet or
let the researcher select one. A recognizable MetaFluor header supplies
its mapping. A sheet beginning with `Time (min)` and named ROI ratio
columns also supplies its mapping without any acquisition preamble.

**Edited sheets.** A colleague may keep only time, one ratio per remaining
ROI and the protocol marks. Use surviving labels. If the first row contains
numbers, include it as data and apply a positional mapping. Support two columns.
`ColumnMapping` accepts header names or one-based column positions, a
header-present flag, time units and the ROI associated with each signal
column. The mapping can also declare signal units and missing-value text.
Treat an already calculated ratio as one input signal. A researcher can
give a remaining column a local ROI label when its original name is gone.
Preserve its source column. No original wavelengths or ROI geometry are required.

A time and one numeric ratio are an ordinary sample in the two-column layout.
Edited exports can represent a mark with a time and every signal cell blank,
even at a unique time. A missing measurement can have the same shape. Use
the saved sheet convention to recognize time-only marks. When the convention
is unknown, show the candidate rows together and allow a per-row exception.
A script supplies the same convention or row roles. Other missing samples
keep their timestamps and missing values. Save sheet, column and row mappings,
the declared time unit and source digest for reopening.

Keep source mark times on the same clock as source samples. Use that clock
by default on an edited sheet and store the offset for an elapsed-time view.
Preserve a mark coincident with a measurement and preserve distinct nearby
marks. A grouped boundary suggestion can refer back to its source rows. A
blank label leaves the condition unspecified. A separately supplied protocol
command retains its own time and source.

**CSV fallback.** `read_csv` uses the same column mapping and result type,
with options for delimiter, decimal separator and encoding. For the starter,
use exactly representable or consistently rounded sample values. Check that
its Excel file and CSV select the same samples and produce matching results.
Saved projects store normalized samples in `samples.csv`. Its first column is
`time_s`, followed by one `<channel>|<roi>` column for each signal.

**MetaFluor acquisition layout.** The reader finds the table header, retains
the region description lines and records the wavelength names. It maps
intensities and stored ratios through `MetaFluorOptions.channel_keys`.
Resolved protocol marks retain their source rows, including marks at zero.
A clock reset supplies the elapsed-time origin. The reader converts the
declared time unit to seconds and reports unmapped columns.
Classify a marker using the source layout before selecting readouts. One
populated numeric cell can be a measurement with missing neighbors. When it
could also be a marker label, preserve the source row and report the ambiguity.
Resolve its role before accepting the import. A recognized marker at the
same time as a sample keeps its own identity.

The implemented reader exposes all ambiguous source cells together.
For a sheet with numeric mark labels, `numeric_marker` sets one convention
and `row_roles` records individual exceptions. This also applies when a
script selects only some acquisition columns. [Import guide](../../docs/import.md)
Parsing ellipse geometry and suggesting ROI parents remain later work.

**Adding a format.** Write a function that returns `ImportResult`, with tests
on manufactured files. A new acquisition format is listed as supported only
with verified channel mappings and example files.

## 10. GUI architecture over the same API

### 10.1 Desktop and headless responsibilities

`oscarkit-inspect` opens one recording and measures the selected channel
through the headless API. The current widget runs the calculation
synchronously. It draws the result and exports its stored settings.
The inspector edits a [headless draft](../../src/oscarkit/session.py) and calls
the [same save and reopen operations](../../src/oscarkit/project.py) as a script.
Introduce background requests and result matching when the desktop needs
them. The view model below describes that later interface.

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
- **Failed rerun.** Clear derived curves, markers and values for the
  superseded request as soon as the active input changes. If the new
  calculation fails, show its reason beside the raw samples. Returning to
  the previous settings can display their matching result again.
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
Label results computed under temporary settings **Preview**. Build project
snapshots from saved settings. **Save settings** writes through the project
transaction and names the readouts that change. Field metadata on the
settings dataclasses (label, unit, range, help, advanced flag) generates the
editor, so the editor, the loader and the documentation share one definition.
Values typed in the display unit convert exactly to seconds before they are
stored.

### 10.5 Display preferences

| Field | Default | Meaning |
| --- | --- | --- |
| `time_unit` | project entry unit or the unsaved recording's declared source unit | Axes, fields and tooltips only |
| `fit_y_on_selection`, `lock_overlay_y` | true, false | Axis behavior |
| `show_context_rois`, `show_trend`, `show_detector_input`, `show_censored` | true | Layers |
| `event_layers` | peak maxima and minima | Which detector points to draw |
| `display_lowpass_hz` | none | Drawing-only smoothing; never measured |
| `theme` | light | Colors |
| `per_recording` | empty | Time range, follow-window flag, last window and ROI |

Preferences live in the user's configuration folder, keyed by project ID.
An unsaved recording keeps its selection and zoom in memory. Preferences
stay outside scientific settings, identities, curation and exports.

### 10.6 Shared plot style

`PlotStyle` in the desktop holds named line roles (raw, trend, corrected,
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

The first public interface consists of the documented recording, settings,
analysis, save/open and export calls. Re-export them from `oscarkit` as they
land. Keep numerical helpers, cache details, the desktop model and workbook
engines internal unless a script needs to call them directly. Include a name
in both `__all__` and the public reference when it is supported.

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
that rule. The new `algorithm_id` identifies results and cache entries for
the changed calculation.

**Deprecation.** `warnings.deprecated` (Python 3.13) marks deprecated names,
which keep working for two minor releases or six months, whichever is longer.

| Situation | Mechanism |
| --- | --- |
| Caller error or malformed data | Exception: `SettingsError`, `DataError`, `ReaderError`, `CurationError`, `MissingDataError` |
| Persistence or binding problem | Exception: `ConflictError`, `RecoveryConflictError`, `StalePlanError`, `ResultMismatchError`, `MigrationError` |
| Optional dependency missing | `MissingDependencyError` naming the extra |
| Cancellation | `Cancelled` from `analyze`; status `CANCELLED` in batch |
| A value the data cannot support | `Status` on the group, never an exception or warning |
| Deprecated API or migrated file | `OscarKitDeprecationWarning`, `SettingsMigrationWarning` |
| Import anomalies | `ImportIssue` records |

All exceptions derive from `OscarKitError` and all warnings from `OscarKitWarning`.

## 13. Testing strategy

### Checking a numerical port

Start with one quantity that a script should return. Keep its mathematical
definition and boundary rules with the [method specification](#142-versioned-algorithm-rules).
Put the examples that distinguish those rules in executable tests.

| Question | How to answer it |
| --- | --- |
| Does the code implement the definition? | State the input, units, eligible samples and expected output or reason it is unavailable. Calculate a small answer by hand, from an identity, or with an independent reference. A known polynomial checks a fit. For a Hann power spectrum, the sum of the density bins times their frequency spacing must equal the input mean square weighted by the squared window. Include an edge case where plausible implementations give different answers. [SciPy spectral analysis](https://docs.scipy.org/doc/scipy/tutorial/signal.html#spectral-analysis) |
| Does the port preserve the intended behavior? | Where the prototype measures the same quantity, run its pinned version and the installed package on identical observations and explicit settings. Check indices, counts and statuses exactly. Use the [field-specific tolerances](#144-golden-comparisons-normalization-and-tolerances) for floating-point values. Reduce a discrepancy to a small case and resolve it against the definition before updating a reference. Version an intentional change so an earlier result can still be explained. |
| Is the measurement accurate enough for its proposed use? | Set acceptable error from the intended use when possible. For a pulse detector, measure missed and extra events as well as timing error in seconds across relevant sampling intervals, drift and noise levels. Include a no-pulse control. Report the tested range and limits. A downstream study can compare representative recordings before relying on a preset. |

Verification checks a calculation against its definition. Validation for a
scientific use needs evidence about the signals and conditions the method
will encounter. [NASA overview of verification and validation](https://www.grc.nasa.gov/www/wind/valid/tutorial/overview.html)

Run each port through `analyze`. Return the effective settings, units,
native sample membership, values and reasons an output is unavailable.
For multiple stretches, expose each measured span and identify the reference
span separately. A single start and end could otherwise imply measurements
inside a gap. Record the method version and input provenance with each export.
A desktop view can draw and explain the same result directly.

### Cases by method

For each method as it moves, **unit tests** should cover its rules in [14.2](#142-versioned-algorithm-rules)
with small manufactured inputs: exact window membership at boundary samples,
cadence inference, footprints and bridge widths, each trend method, fractional
correction near zero, regularization limits, Parseval's identity for the Hann
density, partial band cells, every band status, adaptive search limits, each
plateau mode with its equality rules, the absolute-mode flat exception, peak
ties and censored candidates, the unfiltered fallback without a guide,
per-segment and reference timing, reader edge cases (clock resets, labeled
and time-only marks, missing samples, distinct nearby marks, marks at zero,
and source versus elapsed times), curation edits, session reopening
and transaction recovery. The prototype's core tests and the MATLAB
refactor's scenarios port as behavior tests with neutral names.

**Property-based tests** (Hypothesis):

1. `window_slice` equals the exact rule `start_s <= t <= end_s`; no sample
   belongs to two validated windows.
2. Segments partition the retained samples. Cycles crossing a footprint
   carry `CROSSES_EXCLUSION` and contribute to no summary. Timing intervals
   and clipped states stay on their own side. Measure bridge width between
   retained neighbors.
3. Changing the values of excluded samples changes no measurement.
   With the same observation, raising the bridge limit across a hole's
   width changes its bridgeability and settings identity. Its data identity
   stays the same.
4. Affine invariance holds only in the cases listed in
   [5.2](#52-detector-thresholds-by-mode), with exactly representable
   transforms (power-of-two scales, integer offsets on integer-valued signals).
5. Shift the sample times and window bounds together by a whole number of
   steps on an integer-valued time grid. Landmark and confirmation times
   shift by the same amount. Sample indices, heights, durations and
   within-stretch intervals retain their values.
6. Check availability for each group separately. A measured count can be
   zero when the detector reports `below_minimum_range`. An unanalyzable
   trace has an unavailable count. [Current peak cases](../../tests/test_compute.py)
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

**Golden-reference comparisons.** Capture each method’s references from the
pinned prototype as the method moves. Build up the manufactured suite through
the [delivery stages](../project.md#delivery-order). Cases include sine, trapezoid with missing samples,
flat, short window, drift, alternating pulses, spike artifact, damped
transient, square wave, irregular timing, a long gap, excluded runs with and
without a bridge, and each plateau mode. Inputs and references are public-safe
and stored in this repository. Comparisons apply the normalization and
tolerances in [14.4](#144-golden-comparisons-normalization-and-tolerances).
Each intended difference ([14.3](#143-intended-differences)) has an
expected-difference test.

#### First peak reference

The [manufactured reference](../../tests/fixtures/peak_reference.json) stores the
full time axis in seconds, two signals in arbitrary intensity units and one
set of settings. The baseline subtracts a fitted constant from each window.
The detector uses the unsmoothed result and the same absolute range floor
for every case.

| Case | What the port must reproduce |
| --- | --- |
| Full periodic trace | Three complete trough-to-trough cycles and two successive rising half-height intervals give a period of 120 s. The maximum on the final sample is censored because the recording ends before a reversal confirms it. |
| Short window on that trace | Moving both bounds just beyond their respective samples leaves one complete pulse of height 7. Its half-height span is measurable. There are zero intervals between successive rising crossings, so cadence is unavailable. |
| Drift and noise | The signal stays below the range floor. The event count is zero. Height and timing each carry their own reason for a missing value. |

Each event keeps its zero-based sample index in the full recording.
An interpolated crossing also keeps its time and the sample time that
confirmed it. Missed and extra maxima compare uncensored maxima with peaks
of the manufactured periodic component inside the selected window.
The [reference tests](../../tests/test_peak_reference.py) check the analytic
waveform and compare every saved event with the headless calculation.
The working subset of `analyze` accepts one source-channel observation and
explicit settings for unsmoothed peaks. Its result retains the observation,
settings, baseline, support and timing intervals. [Peak guide](../../docs/peaks.md)

#### Two pulses separated by a gap

The [two-pulse case](../../tests/test_peak_reference.py) has two equal-duration
stretches separated by a 90 s acquisition gap. Each contains a confirmed
trough, peak and trough. The complete pulses peak at native indices 2 and 7,
at 30 s and 180 s. Each has height 4 and a trough-to-trough duration of 30 s.
Each supplies one rising crossing. There are zero within-stretch intervals
between successive rising crossings, so their mean is unavailable.

The default policy measures the earlier pulse on the joined trace.
With `support.policy = "all_segments"`, one call to `analyze` returns both
pulses and the crossing interval stays unavailable. Each entry in
`peak.segments` holds its half-open native index range, events, cycles and
timing. Cycle numbers start at zero within each stretch. The index
`peak.reference_segment` selects the reference, and `peak.sample_slice`
gives its native bounds. The earlier stretch wins the duration tie.
The export manifest records each measured range and the peak rules used
for gaps, reference selection, detection and crossing timing.
The [edge timing tests](../../tests/test_compute.py) also exercise differing
edge choices for the combined result and its reference. Reconstruction
across explicitly excluded samples needs its own [repair case](#47-exclusions-sample-exclusions-and-the-repair-footprint).

#### Additional reference cases

**Synthetic fixtures.** The starter and numerical tests share deterministic
recordings from a seed with component ground truth (oscillation, drift,
decay, offsets, noise, transients, gaps, marker rows, ROI families). Generated
files state that they are test fixtures, not biological validation.
Pair a known periodic trace with a drift-and-noise control that has no
periodic component. Run both with the same saved settings, including the
detector floor. Record missed and extra events alongside recovered periods.

Generate a genuine MetaFluor-style binary `.xls` in the test workspace and
an edited `.xlsx` starting with time and ratio column labels. Exercise the
shipping decoders on both. From the same manufactured recording, test a
one-region file with both column labels removed. Match retained sample
times, ratio values, source marks and event coordinates. Include a nonzero
first sample and check the reported offset. Use a development-only writer
for the binary test file. The installed starter creates its `.xlsx` and CSV
from packaged values in the researcher's chosen folder.

**Contract tests.** Importing `oscarkit` reads no project data or settings and
loads none of PySide6, pyqtgraph, matplotlib or pandas. A focused import test checks the [package boundaries](#3-package-layout-and-dependencies). Mutating a caller's
array leaves an observation intact. Re-enabling writes on an exposed array
fails before and after pickling. `FrozenMap` fields reject mutation. Rule
versions and preset identities match their pinned values.

The [current Qt tests](../../tests/test_inspector.py) exercise a successful
run followed by a failed preview. They check the source trace, removal of old
markers and agreement with script exports. As editing arrives, check that
trim and undo restore sample membership, snapping selects an original sample,
and a save conflict preserves the draft and the externally edited file.
Exercise stale replies and cache reuse when background calculation arrives.

**Proposed performance targets.** After the numerical checks pass, time the
verified code on fixed short and long traces and a representative serial batch.
Measure file reading, computation and drawing separately. Record the machine,
library versions, workload, median wall time and peak memory when it matters.
Profile the requested steps. Reuse prepared data when repeated work dominates.
Compare a faster implementation with the checked version on the same cases
and tolerances. The budgets below are proposed targets for a named lab
machine. [Wilson et al., Best Practices for Scientific Computing](https://doi.org/10.1371/journal.pbio.1001745)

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

| Prototype responsibility | Destination and first use |
| --- | --- |
| Recording, windows, regions and observation identity | `model` defines stable keys, units and exact sample selection. |
| Configuration | `settings` accepts explicit choices and serializes the resolved settings. |
| Trend, filtering, spectra, detectors, support, timing and agreement | `compute` ports one method at a time. Use the rule table below to compare each result. |
| Workbook import, scalar tables, event records and provenance | `io` reads recordings and writes existing results. Preserve row grain, units and missing-value reasons. |
| Bounds, inclusion, drafts, saves and export membership | `project` persists current decisions and reconstructs the inputs for a measurement. |
| Navigation, plotting and background requests | `desktop` owns display state and requests measurements from the headless API. |
| Sweeps, recurrence, optional models and spatial comparisons | Defer each until an adopter needs it. |

#### How to use the earlier implementations

Use the current Python reference for units, sample membership, numerical
values and unavailable results. The MATLAB redesign supplies failure cases
and the reasons they matter. A deliberate numerical change needs a named
example and an entry in the [intended differences](#143-intended-differences).

| Decision for the port | Evidence available in this checkout |
| --- | --- |
| Keep exact closed bounds. A sample on a shared edge belongs to both separate selections. The project editor must identify that conflict when saving two included windows. | [On-sample, just-off-sample and final bounds](../../tests/test_model.py) |
| Keep the first sample of a tied extremum and require a reversal strictly larger than the threshold. Count a complete pulse separately from the intervals needed for timing. | [Ties and threshold equality](../../tests/test_compute.py) and [periodic, short and control traces at identical settings](../../tests/test_peak_reference.py) |
| Preserve source samples, clock and ambiguous mark rows. Match a named region after its column moves. A changed sheet can require a fresh mapping. | [Reader cases](../../tests/test_readers.py) and the [saved-session exercise](workflow.md#saving-decisions) |
| A failed rerun clears its old markers. Export the settings and coordinates belonging to the selected stored result. | [Inspector failure case](../../tests/test_inspector.py) and [script export](../../tests/test_starter.py) |

For the later method ports, keep cycle height, same-direction crossing
intervals, time above a plateau threshold and spectral power distinct.
The working peak detector can combine events from every measured stretch.
Use the returned reference stretch and its own timing for an event–spectrum comparison.
When gap recovery arrives, exercise a clean cycle on each side and reject
one that crosses the repair. A fitted or spectral peak can be a harmonic of a longer repeating
pattern. The first port needs no fitted rhythm classification or generic
biological presets. [Measurement definitions](../../docs/glossary.md) and
[numerical rules](#142-versioned-algorithm-rules)

### 14.2 Versioned algorithm rules

Version 1 follows the prototype except for the [listed differences](#143-intended-differences).
A table beside the calculations maps rules to versions. `algorithm_id`
hashes the rules that the requested steps use.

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
| Two nearby protocol marks | The prototype can group them into one saved time | Preserve both source rows and associate any suggested common boundary with those rows |
| Ambiguous workbook row with only its first signal cell populated | A numeric value in the marker position can be consumed as a label | Preserve the row and resolve its role when both interpretations fit the source layout |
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

## 15. Working interface choices

The [product decisions](../project.md#product-decisions) record what a lab
user can rely on. The [delivery order](../project.md#delivery-order) gives
the stopping point for the first workbook and saved-session trials.

| Choice | Rationale and check |
| --- | --- |
| Seconds and hertz internally, declared units for entry and display | Check that minute and second inputs select the same indices. Scale spectral density with frequency and preserve integrated band power. [Comparison rules](#144-golden-comparisons-normalization-and-tolerances) |
| Exact closed windows and explicit snapping | Show the conflicting sample when two windows claim it. [Window editing](#46-windows-and-bounds) |
| NumPy arrays, immutable results and resolved TOML settings | A calculation retains its inputs after the researcher changes a preview. Hash the canonical scientific settings. [Settings identity](#57-exact-numbers-and-settings-identity) |
| Local folder of TOML and CSV, single writer and recoverable replacement | A researcher can reopen the same sample selection and read the window table in a spreadsheet. [Saving](#86-saving-a-project) |
| Fixed sample spans for a readout-specific artifact | The other readout remains usable. Extending the window can admit samples beyond the mask. [Exclusions](#47-exclusions-sample-exclusions-and-the-repair-footprint) |
| Preserve original cadence rounding and tolerances in the first port | A change to the rounding rule can change native segment membership. [Versioned numerical rules](#142-versioned-algorithm-rules) |
| Data-dependent limitations return a reason on the affected measurement | Other measurements of the observation can still be available. [Intended differences](#143-intended-differences) |
