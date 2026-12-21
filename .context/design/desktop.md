# Desktop design

Purpose: define what the desktop shows, how a researcher navigates and edits, and how the desktop uses the library.
Read when: changing the inspector's views, controls, navigation, drawing or background computation.
Update when: a desktop view, interaction or its use of the library changes.

The desktop displays results returned by the library and edits the project
through the same draft as a script. It never computes a measurement or
interprets a setting itself. The
[architecture](architecture.md#what-the-desktop-needs-from-the-library) lists
what the library provides for it. The [roadmap](../roadmap.md#desktop) orders
the slices, and the [researcher workflow](workflow.md) describes the tasks
they serve.

## Goal

A researcher who opens one recording should be able to answer "what happened
here?" on the first screen. A researcher who measures many recordings should
use the same screen to explain any row of the exported feature table. The
interface should suit recordings with different readouts, conditions and
biological units. Start with the prototype's interaction for the same task. Use the
[inspection examples](../../tests/desktop/README.md) to show what a change
improves. A control in an earlier inspector needs a task that justifies it.

## Working now

`oscarkit-inspect` opens one Excel file, CSV or saved project. It asks for the
sampling interval when a file's time steps have no single most common value.
[Open recording folders](workflow.md#opening-a-recording) starts a cohort.
[Add recording](../../docs/import.md#add-a-recording) extends the draft.
The [Cohort tab](../../docs/import.md#check-a-cohort) shows recordings
and compares condition counts by recording field or protocol in the current draft.
[Diagnostics and Features](#project-views) link a saved mean crossing
interval to its support, contributing observations and trace.
[Edit metadata](../../docs/import.md#enter-recording-metadata) opens a grid with
recording IDs down the side. The overview keeps its trace navigation.
The [ROI map](#optional-roi-map) follows the selection when the workbook
supplies matching boxes. The inspector shows the selected ROI across
windows on linked raw and corrected plots
for each readout. [Segments](../../docs/peaks.md#check-an-interruption)
show which samples supply the detectors. The detector input can also have its own panel. The inspector adds
windows and trims either edge by dragging, typing or stepping a sample.
It edits inclusion and notes at all four scopes, undoes and
redoes, saves and reopens, re-imports a changed source and exports the
chosen result or the saved project. The [display controls](../../docs/peaks.md#follow-one-roi-across-windows)
include a two-readout overlay, both detectors' event layers, optional
[plateau states](../../docs/peaks.md#inspect-plateau-states), tooltips,
keyboard navigation and local preferences. The optional
[reference spectrum](../../docs/spectrum.md#check-the-selected-window)
shows the selected window's search range, named bands and spectral peak.
Its frequency axes share zoom independently of source time.
[Measurement settings](../../docs/peaks.md#change-measurement-settings)
previews shared settings and each readout's processing. **Apply to draft**
creates one undoable edit. **Save project** lists changes from `Draft.pending_changes()`.
The modal review names the destination and shows each scope, field and
both values. New projects list available input files. Cancel preserves
the draft. On confirmation a worker verifies and writes the reviewed
snapshot. The modal dialog keeps its target fixed while the event loop
continues. Install the rebased draft on the GUI thread only on success.
The [model](../../src/oscarkit/desktop/model.py)
schedules trace measurements on one worker. The
[desktop tests](../../tests/desktop/) check late results and navigation.
The [inspector comparison](../../tests/integration/test_inspector_export.py)
matches plotted events to the script export and checks failed recalculation.

## Lessons from the prototype

The prototype's desktop served one research project with two readouts and
ROI families.

| What the prototype does | Consequence here |
| --- | --- |
| It opens an imported project with one or two readouts | Open a workbook directly. Use the full width for one readout and aligned time axes for two. |
| Its opening view gives space to review fields and progress counts | Give that space to native samples, the selected ROI, window bounds and the active settings. Offer **Open example…** beside **Open recording…**. |
| Its event markers identify their window, including windows outside the selection | Let a researcher follow an ROI across exposures and check each event against its native time |
| Its desktop and batch calculations produce the same records | Draw the returned coordinates and export the same stored result. A failed preview clears its superseded overlays. |
| A save first lists the exact scopes and the values before and after | **Save project** shows the pending changes before writing |
| Its settings form stores the detectors' shared controls twice for each readout | Give each shared setting one field ([controls](#which-controls-belong-together)) |
| Previewed settings are visibly temporary and never exported | Label results under temporary settings **Preview**; export only saved settings |
| One main-window class of about 2,000 lines holds the selection, results, jobs and widgets | Keep that state in a Qt-free view model, so navigation and stale-result rules are tested without widgets |
| Review notes, spatial correlations, an oscillation check, a noise reference and a cycle-model tab serve the study | Leave them in the prototype ([parts to leave](#parts-to-lift-and-parts-to-leave)) |

## Architecture

### A view model without Qt

The inspector model owns the draft, navigation and measurement requests.
It delegates result retention to a Qt-free cache. The widgets render the
model and forward input.

```python
class InspectorModel:
    """Qt-free state for one draft, saved as a project or not yet."""
    def __init__(self, draft: Draft, project: Project | None, compute: ComputeService,
                 preferences: DisplayPreferences) -> None: ...
    selection: Selection                 # recording, window, ROI
    def select(self, **changes: str) -> None: ...
    def navigate(self, step: Navigation) -> None: ...      # next or previous window, ROI, recording
    def apply(self, edit: Callable[[Draft], Draft]) -> None: ...  # one draft edit
    def undo(self) -> None: ...
    def redo(self) -> None: ...
    def preview_settings(self, settings: ProjectSettings | None) -> None: ...
    def wanted(self) -> tuple[RequestKey, ...]: ...
    def accept(self, key: RequestKey, measurement: ProjectMeasurement) -> bool: ...
    def subscribe(self, listener: Callable[[ModelEvent], None]) -> Callable[[], None]: ...
```

An unsaved recording is a draft from `Draft.start` with no project.
`ComputeService` measures a request, and a synchronous version serves the
tests. `Selection`, `Navigation`, `ModelEvent` and `DisplayPreferences` are
desktop types. A `ProjectMeasurement` already tells excluded, failed and
measured results apart.

### Library calls

The desktop uses only the public API. These calls serve its main actions.

| Action | Library call |
| --- | --- |
| Open the example | `create_example(folder)` writes `recording.xlsx`, `mapping.toml` and `settings.toml`. Read the workbook with `load_column_mapping` on the mapping, and start the draft with `load_settings` on the settings. |
| Open a workbook or CSV | `read_workbook` or `read_csv`, with `LayoutOptions` or a `ColumnMapping`. If the interval cannot be inferred, the reader raises `DataError`. The desktop then asks for the interval and reads the file again with `sampling_interval_s`. |
| Start, open or save | `Draft.start(recording, settings)` for an unsaved recording. `Project.open`, `Project.create(path, draft)`, and `project.save(draft)`, which returns the rebased draft. |
| Add or re-import a recording | `draft.add_recording` with [shared channel names](workflow.md#opening-a-recording). Read a replacement source with `LayoutOptions(channel_keys=reimport_channel_keys(draft.recording))` and the declared interval, then call `draft.preview_reimport` and `draft.reimport_recording`. |
| List what can be measured | `draft.select_recording`, `draft.windows`, `draft.current.rois` and `draft.readouts`. For each observation of the project, `draft.planned()` yields the draft with its recording selected, and the window, ROI and readout records. Call `request_key` and `measure` on that draft. |
| Measure | `draft.request_key(window_id, roi_id, readout)` names the result. A worker calls `draft.measure(window_id, roi_id, readout, capture_error=True)` on the same draft. |
| Preview settings | `draft.set_settings(candidate)` gives a preview draft that is never saved. For each readout, `check_settings(candidate.for_readout(key), sampling_interval_s)` lists the frequency settings that the recording's sampling interval rules out. |
| Settings files | `load_settings` and `save_settings` |
| Edit curation | `set_window`, `exclude`, `set_window_roi`, `set_roi`, `set_recording`, `edit_metadata`, `undo` and `redo`. Each returns a new draft. Sample exclusion rules are editable in Python with `set_sample_exclusions`. |
| Export | `project.export(folder, include_spectra=…)`; `export_results` for an unsaved recording |
| Labels and help | `SETTING_FIELDS`, `column_catalog` and each `Status` description |

### Background computation and stale results

The prototype's mechanism works and is simple. Keep it, with a fuller key.

- **Request key.** Each request is keyed by the library's
  [request key](architecture.md#what-the-desktop-needs-from-the-library).
  A trim changes the bounds. A settings preview changes the settings identity.
  A sample exclusion changes the exclusion digest.
- **Fixed inputs.** A worker measures the draft that produced its key. Drafts
  are immutable, so a later edit never changes a running calculation.
- **Stale results are never drawn.** Match the current request key and the
  imported source. A rename can change export provenance while preserving
  every sample. Restore the current settings notes and preset name on reuse.
- **Retention.** The [trace cache](../../src/oscarkit/desktop/trace_cache.py)
  keeps all requested measurements. Promote the next selection before
  retiring the old one. Retire the foreground last to favor immediate undo.
  Keep at most 32 inactive measurements and 16 MiB of their native,
  baseline, detector input and spectral arrays. The count limits short
  traces and the array budget limits long traces. Skip an oversized entry.
  These are working defaults for reuse. Python records, active results,
  plot data and the draft's undo history have separate lifetimes.
  Before tuning the limits, compare repeated visits to windows and
  recordings at different budgets. Measure cache hits, navigation delays
  and memory together. A single traversal measures retention alone.
- **Recalculation.** An evicted result takes the ordinary pending path.
  Navigating or undoing an edit must reproduce the returned records.
  A dispatched export keeps its own inputs. See the
  [eviction checks](../../tests/desktop/test_trace_cache.py) and
  [retention workload](../../tests/desktop/benchmark.md#workload).
- **Failed recalculation.** Clear the derived curves, markers and values as
  soon as their input changes. If the new calculation fails, show its reason
  beside the raw samples.
- **Priorities.** First the selected observation, then its comparison ROIs
  in the window, then the other windows of the selected ROI.
- **Cancellation.** Replace queued work on each selection change. A late
  completion can enter recent history. Only a current request triggers a draw.
- **Distinct empty states.** Pending, failed, excluded, unavailable with its
  reason, and measured with zero events each look different.
- **Previews.** While a bound moves, show its exact native sample range.
  Recalculate on release so a drag makes one undoable edit. Debounce typed
  settings changes to avoid recalculating after each keystroke.
- **Threads.** A Qt thread pool runs one trace calculation at a time, as in
  the prototype. Saves run in the background. A separate pool writes one
  export from the saved revision or captured single result. Navigation
  can replace queued trace requests without changing an export. Wait for
  the queued completion signal before saving, switching projects or closing
  to protect the source revision and report any failure in the same session.

### Parts to lift and parts to leave

`.local/reference.md` names the prototype's files and line ranges.

| Lift from the prototype, with small changes | Leave in the prototype |
| --- | --- |
| A wide invisible hit area around each draggable boundary | The review queue and review notes |
| Plot titles that wrap when the window narrows | Spatial time courses, correlation matrices and ROI scatter plots |
| Trace display that breaks lines at gaps, and detector traces that never join segments | The oscillation check tab |
| Event tooltips with window, ROI, time, units, threshold and cycle | The noise reference and the background-plus-cycle model |
| A bundle of plot items for each readout, and the dual-axis overlay | Settings forms tied to the study's configuration |
| The event-point dialog kept in step with the **View** menu | Matplotlib report renderers |
| A compact numeric field that keeps full precision while editing | |
| The background job and signal pattern for calculations and exports | |
| Navigation, view-state capture and restore, axis fit and link commands, and keyboard shortcuts | |
| The Qt line roles and palettes of the shared plot style | |
| The latency benchmark for loading, navigation, saving and export | |
| The generic desktop tests | |

### Settings preview

Live preview is how a researcher judges the effect of a setting during an
inspection session, until formal sensitivity evidence exists. A changed
baseline, detector-input or detector setting recalculates the selected
observation at once and redraws it on the same axes, within the
[budgets](architecture.md#performance-budgets). The other windows of the ROI
follow in the background. Keep the foreground readouts from the start of
the preview available for immediate cancellation, even across many changes.
Reverting restores the draft with any earlier unsaved edits.

The [Settings menu](../../src/oscarkit/desktop/settings_menu.py) owns
per-readout shortcuts and the editor's lifetime. The inspector finishes
pending window edits before opening the dialog and handles action availability.
The model owns the preview and remembered baseline settings. Replacing the
session releases the old shortcuts and their measurement references.

The settings editor is generated from the settings field metadata, so the
editor, the loader and the guides share one definition. Values typed in a
display unit convert to seconds and hertz before they are stored. The editor
edits a candidate value and calls `preview_settings`. The model then measures
on a preview draft, which is never saved. Its request keys carry the
candidate's settings identity, so preview and saved results share one cache
without mixing. Results under a candidate are labelled **Preview**.
**Apply to draft** names the affected readouts and recording count. Keep
one save path for settings and curation. During a preview, allow navigation
but suspend edits. Only a clean project can export its saved settings.
An unsaved recording must apply or cancel before exporting.

### Display preferences

| Preference | Default | Meaning |
| --- | --- | --- |
| Time unit | The source file's time unit | Axes, fields and tooltips only |
| Fit the vertical axis on selection; lock overlay scales | On; off | Axis behavior |
| Context ROIs, baseline, detector input, censored points | Shown | Layers |
| Event layers | Peak-detector maxima and minima | Which detector points to draw |
| Segment strip, excluded sample markers and plateau states | Hidden | Independent trace annotations in the View menu |
| Reference spectrum | Hidden | Compare readouts in the selected window on separate or overlaid plots. Share the frequency axis and keep the density scales independent. |
| Smooth line edges | On | Anti-aliasing changes the drawing only |
| Plot theme | Light | The controls follow the system theme |
| Per recording | Empty | Time range, whether the view follows the window, last window and ROI |

Preferences live in the user's configuration folder, keyed by project. An
unsaved recording keeps its selection and zoom in memory. Preferences stay out
of settings, identities, curation and exports. A project opened on another
computer starts from its saved decisions and fits the trace to the screen.

### Plot style

One style object holds named line roles: raw, baseline, corrected, detector
input, context ROI, parent ROI, excluded, bridge, window and focus. It also
holds marker styles for each event layer, with hollow markers for censored
points, detector colors, and readout and condition colors from the project.
A fallback color map covers categories without an entry. Qt views and any
static panels read the same style. Every color has a second cue, such as a
line pattern or marker shape. Scientific choices never live in the style.

Use solid foreground lines on separate readout plots. Reserve a second
line pattern for the overlay. Enlarge the sample dots only when they
separate on screen. Keep a small time margin in the full view so neither
edge cuts through a censored marker.

## Layout

The [explorer](../../src/oscarkit/desktop/explorer.py) follows the
prototype's recording list, chronological window list and ROI tree.
It occupies the left side from the menu down. Resize each list independently.
Changing recordings restores that recording's last selection. Changing
windows keeps the ROI. A single recording needs no metadata or project setup.

The inspector shows every readout and its summary together. Choose a
readout at the action that needs it, such as a settings tab, a baseline
shortcut or exporting a single result. A project export uses all readouts.

The raw trace and marks give context before and after the windows. Draw
baselines, corrected signals, detector landmarks and feature values only for
intervals that occur in the project plan. **Fit all** changes the axes.
Settings previews stay labelled until applied or discarded. Excluded rows
show their reasons. Keep raw context and comparison traces visually distinct.

The selected recording has two independent selections. Repeating each ROI
under every window would hide which edit affects every ROI. Link the lists
by stable IDs, including when two exposures have the same condition or
two recordings use the same ROI labels. Keep exclusions accessible and
distinguish a local exclusion from one that spans a recording.

- **Explorer** hides the lists for more plot width. Keep the selection
  visible above the traces then. Keep it in the window title even when a
  parent is collapsed or the selected row scrolls out of sight.
- Give each task one primary control in the view where the researcher needs
  it. Keep menu routes to the same actions. Use short labels and help near
  the control so routine work needs no separate instructions.
- Keep view commands over the plots. Follow with **Add window**, **Condition**,
  **Allow mark crossing** on marked recordings, both bounds with sample arrows,
  then **Inclusion and notes**. Wrap before the bounds on narrow screens.
  Keep both edges draggable on the raw trace. An existing window needs
  no second form. [Window controls](../../docs/peaks.md#edit-a-window)
- The [inclusion menu](../../docs/peaks.md#exclude-or-restore-measurements)
  lists all four decisions from the draft. Restore a saved exclusion at its
  own scope without undo history. Keep narrower decisions and notes when
  excluding a window. Name the
  target in a modal editor so navigation cannot redirect a pending edit.
  Keep notes separate from reasons. Show the other exclusions that
  still apply to the selection and identify each scope in the summary.
- **Settings** groups the project measurement dialog and baseline shortcut
  separately from event point visibility. Give the often used dialogs a
  toolbar action too. Keep saving and export under **File**.

### Trace controls

**Measurement settings…** sits beside the tabs because it affects the project.
The same action appears as **Settings…** in the toolbar when a file has no
tabs. Keep it in the **Settings** menu in both layouts.
[Adding a recording](../../docs/import.md#add-a-recording) reveals the tabs.

Group **Fit all** with **Fit window** so both commands name the same action.
Follow with overlay and panel choices, then **Show points** and **Point types…**.
Keep the display row above the window edits. A visibility choice can change
the marker count above a trace. The summary below still counts complete cycles.

### Selecting samples to exclude

The [sample editor](../../docs/peaks.md#exclude-or-restore-samples) uses
a separate raw plot so a drag cannot change a window. Each accepted change
replaces one recording's rules through `Draft.set_sample_exclusions` in
one undoable edit. Readout and ROI scope are fixed for existing rules.
Keep exact endpoints from scripts until a user moves one. Resolve overlaps
and after-gap rules with the same full-clock mask as measurement. Report
every affected window even when its measurements are excluded.

### Project views

**Traces** opens first. Saved projects and sessions with multiple recordings
share the explorer and selection with **Cohort**. Keep a standalone file
on the trace without a tab bar. A saved project also has **Diagnostics**
and **Features**. Both read the same saved observations on demand.

The [cohort summary](../../src/oscarkit/desktop/cohort.py) reads the draft.
The unit field is a display choice for the open session. The prototype
used a study-specific field. Here a metadata column can just as easily
describe a batch, so leave the choice blank at first. Count known IDs
exactly and report missing IDs separately. See the
[guide](../../docs/import.md#compare-groups) for the counting rules.
Use a matrix for comparing one count across groups. Retain the compact
table of all counts when no grouping is selected. Inspecting a cell shows
its windows without moving the explorer. **?** explains the protocol and
denominators on demand. Keep the source of a derived field visible even
when the researcher never opens help.

Switching to a table clears queued trace jobs. A running job can
populate its cache. Restoring **Traces** requests measurements for the
current selection and restores that recording's view.

| View | Main question and scope | Task |
| --- | --- | --- |
| **Cohort** | Does the experimental design match the plan? | Enter recording metadata. Inspect the [protocol](workflow.md#protocol-order-in-recording-metadata), gaps in the design, repeated exposures and unit counts before measuring. Select a recording to inspect its raw trace. |
| **Traces** | Which samples and settings produced one observation? | Open here, including for a single file. Keep raw samples and marks above corrected signals. Fit or overlay readouts and show the detector input and spectrum independently. Keep sample diagnostics, acquired channels and parent comparisons close to the trace. |
| **Diagnostics** | Which observations support a comparison? | Count outcomes by condition for one readout, detector and ROI level. Count distinct and paired IDs separately. Each nonzero count opens its contributing observations. |
| **Features** | What did the detector measure? | Show the mean crossing interval, cycles, intervals, longest run and result. Explain a missing value or exclusion beside the row. Show sample support and the baseline and reference spectrum status below it. Open its trace and return to the same filtered row. |

The [worked example](../../tests/desktop/README.md#check-a-saved-mean)
separates having a mean from meeting the minimum. The
[counting rules](../../docs/peaks.md#check-crossing-intervals-across-recordings)
apply within one ROI level. Pair by recording and ROI together unless the
researcher chose a biological unit in **Cohort**. Count each known ID once
if it contributes to both conditions. Keep all qualifying exposures.
Matching IDs alone establishes neither independence nor a statistical model.

The [Qt-free results model](../../src/oscarkit/desktop/results_model.py)
uses `Draft.planned()` and `Draft.measure()` on a saved snapshot. It keeps
scalar values, keys, reasons and metadata. One [worker](../../src/oscarkit/desktop/results_jobs.py)
per inspector measures the requested readout and ROI level. It caches both
detectors together for the opened revision. Changing scope cancels pending
work between observations. Discard late deliveries by request identity.
Keep full trace arrays in the trace workflow alone.

The [browser](../../src/oscarkit/desktop/results_view.py) shares controls
across the two tables. It shows only complete results, hides them during
previews and unsaved edits, and releases old rows on save or project change.
Selecting a row leaves the explorer alone until **Show trace**. Disable
edits to the explorer target here because it can differ from the row.
The [export](architecture.md#exports) reads the saved project independently.

### Choosing features and diagnostics

Keep measurement settings, visible columns and export membership separate.
The [column catalog](../../src/oscarkit/_columns.py) owns names, definitions,
units and availability. Use those definitions for help. Choose a small set
of companion columns for each task. Test the next set on a feature with
different support before building a general column chooser.

| Display option | Benefit | Cost |
| --- | --- | --- |
| Show every export column | Easy to locate a named column | Horizontal scrolling separates a value from its evidence and identity |
| Let each user choose columns individually | Fits specialist tasks | Requires setup and makes it easy to hide units, support or reasons |
| Start with groups for common questions | A value travels with its relevant checks | New groups require a deliberate choice of useful companions |

Prefer the third option. Offer optional extra columns once repeated tasks
show which combinations people need. Keep the following distinctions.

- A feature's own evidence belongs beside its value. For example, one
  interval supplies a mean. A run length qualifies that mean. A second
  feature such as cycle amplitude needs its own support.
- Sampling, exclusions, baseline and the reference spectrum can affect
  several features. Explain each on **Traces** and give the status on a
  selected row. A future **Diagnostics** overview can group recurring
  problems across recordings. A spectrum status alone cannot disqualify
  an interval. Apply only the library's feature-specific availability rules.
- Keep the full CSV and optional matching workbook as the reproducible
  export. A future smaller table for a named downstream task should be
  additional and explicit. Keep observation keys, metadata, units, settings
  identity, revision, exclusions, support and reasons with the chosen values.
  Display filters must never silently change the exported population.

**Proposed next group**: raw mean and corrected window P95–P5. These
describe level and variation even when no complete cycle survives. Count
availability for the selected value alone. A zero divisor in fractional
change can leave a measured raw mean and no corrected spread. Show each
value's unit and reason separately. Keep the detector choice with the
measures that use it.

| Question | Candidate | What to show beside it |
| --- | --- | --- |
| What was the average raw level? | Raw mean | Raw status and retained sample count. Each sample gets equal weight. Inspect irregular spacing and drift. |
| How much did it vary? | Corrected window P95–P5 | Corrected status, usable samples before segment selection and segment count. Show signal range in details because an excursion occupying less than 5% of samples can disappear from the spread. |
| Is the reference segment representative? | Reference P95–P5 and centered RMS variation | Reference bounds, runs and native sample count. Check for shifts between segments. These values require no spectrum. |
| How large were the pulses? | Mean cycle amplitude from one detector | Accepted and rejected cycles, cycle status and analyzed duration. One accepted cycle can supply amplitude without a crossing interval. |
| What fraction of known time was high? | High-state occupancy | Known and unknown duration, occupancy bounds and resolved thresholds. Clipped states can supply known time. Complete state widths and cycle fractions have different denominators. |
| How much power did the reference spectrum contain? | Total power in squared corrected units | Spectrum status, coverage, detrending and native versus grid sampling. Distinguish adjusted timestamps from inserted points. Hann weighting gives a brief pulse near an edge less influence than one in the middle. |

For a timescale question, inspect the [search or band limits](methods.md#spectrum-availability)
with the result. A unique spectral maximum can occur in noise. Agreement
at a harmonic can accompany different event and spectral periods.

For baseline diagnostics, distinguish successful processing from the
availability of a fitted baseline. With fitting off, the processing step
can return `ok` while the fit summary reports `not_requested`.

**Condition switches.** Keep the protocol mark, any measured solution
arrival and the trimmed window start distinct. An onset or recovery
measurement needs a named time reference, a response definition and a
rule for incomplete observation. A fitted baseline within a window cannot
supply an earlier exposure's level.

**Plots to try after several groups.** Start with individual values in
exposure order. In A → B → A, two ROIs can each contribute to the A versus B
count while only one contributes to the first switch. Identify the window
occurrence before filtering. Break lines at missing values. For a scatter
plot across readouts, match recording, ROI and window, check overlapping
support and count missing pairs. Keep the [biological unit](workflow.md#cohort-results-and-models)
visible. Follow each point to the same observation and trace as a table row.

### Optional ROI map

Start with top-level ROIs. Expand a parent to choose a child. The shortcut
then stays among siblings. Top-level means no parent has been assigned.
It does not establish that the ROI covers a whole biological unit.
Keep each ROI's measurement and inclusion independent. Separate top-level
and child rows in summaries, and carry the parent link into comparisons
before deciding how to pool measurements.

Like the prototype, fit the ROI positions at equal pixel scales, with
y increasing downward. Use the extent of the matched boxes for a compact
view. The image dimensions need not be known. The [source rules](architecture.md#bringing-in-roi-geometry)
determine which ROIs have a box.

The resizable map below the tree follows selection. Label the map
**Approximate** for ellipses based on boxes and **Recorded** for polygons.
Draw each recorded vertex at its pixel centre. Attach or remove outlines
for one recording as an undoable edit. Draw the selected shape last with a stronger stroke and fill. For a selected child, show
its assigned parent dashed and its siblings in context. Keep the selected
ID in the heading when names would crowd the shapes. Show a missing match
explicitly, and give the space to the lists when no boxes match.
Clicking a shape and choosing a tree entry both select by ROI ID.
Test the drawn paths, including shapes too small to label. Ask which ROI
to select when a point lies inside several shapes. Neither draw order
nor relative size establishes which signal a researcher meant.

## Navigation and drawing

Keep controls with the same effect together. Display choices change the
view immediately. Measurement settings change the calculation and can be
previewed. Curation changes the selected recording's windows or inclusion.
Keep the last two kinds of edits undoable. A display change must preserve
the edit target and any preview.

| Keys | Moves to |
| --- | --- |
| Ctrl+Left, Ctrl+Right | Previous or next window in time |
| Ctrl+Up, Ctrl+Down | Previous or next ROI with the same parent, including top-level ROIs |
| Alt+Left, Alt+Right | Previous or next recording |

Pan, zoom and fit change only the view. Disable generic plot transforms
because they can change the signal under a marker while keeping its units.
Break all traces at a step over 1.5 sampling intervals, or the analysis gap
limit if smaller. The visual break leaves the measured segments alone.

Select a window from the list or by clicking its shading in either raw
view. Shade every window, with faint edges for unselected windows.
Put protocol mark labels in tooltips to keep the signal visible.
Center the condition over its interval on the raw plot in both layouts.
Use the top axis to keep peaks clear. Hide text that would cross a boundary
or leave the visible range. The explorer keeps the full label.
Only the selected window has grips. Both edges move on the source
clock, with a 24-pixel target. Keep the time axis still while trimming.
Stepping chooses an actual sample time. Dragging retains off-sample times.
Hide the affected results until the edit is either measured or canceled.

Reserve Alt+Up and Alt+Down in the explorer so a focused list cannot
interpret either as navigation. Text and numeric fields keep their own
editing keys. Try this arrangement with
a new user who follows one ROI across repeated exposures.

Draw these layers in order on the corrected panel. When the detector
input has its own panel, move the last two layers there together.

1. Window shading, gaps and muted comparison ROIs.
2. The selected ROI's corrected samples.
3. The detector input. When filtered, draw a thinner, darker line over
   the wider, fainter corrected signal. In a separate panel draw the
   detector input even when smoothing is off.
4. The enabled event markers. Keep a hovered point legible where
   lines cross.

Every calculated window shows the selected ROI's enabled markers and detector
input, also when a child ROI is selected. Each marker identifies its window.
Inspect a point by hovering. Keep the selected window and ROI as the edit targets. **Show points** controls visibility. **Point types…**
chooses which markers to draw, even while hidden. Apply choices live on
both layouts. The prototype opens the separate readouts for this dialog.
Here, preserve the layout and zoom so a researcher can compare the same
interval with and without markers. In the overlay, color links each point
to its vertical axis. Shape distinguishes detector and event kind.

The prototype offers plateau event points. The inspector also shows
the intervals between them on request. Put **Plateau states** under
**View** to keep the toolbar compact. A state is an interval, so it
remains visible when the researcher hides the points. Keep it below the
last time plot and give each readout its own row in the overlay.

Use returned state times and censoring flags. Connect only consecutive
uncensored edges within a segment. An unknown interval, an excluded span
and a missing result have different meanings. Clip the drawing at the
viewport, leaving state widths and boundaries intact.
[Check a bridge and an unknown state](../../tests/desktop/README.md#inspect-plateau-states).

After an edit, clear the affected layers and restore them from calculations that
match the edit. Explain an empty window where it appears: pending, failed, or
measured with zero events.

Compare a child ROI with its parent and siblings. Compare top-level ROIs
only on the raw trace. Each corrected comparison covers the active window.
**Fit window** follows the selected window in each recording and scales
to the selected trace there. **Fit all** includes the visible comparisons
without changing the selection. Center the overlay's baseline corrections
on zero. Explicit fit commands override the scale lock.

The prototype breaks lines at skipped acquisitions.
The [segment display](../../src/oscarkit/desktop/segments.py) also uses the
selected runs and excluded spans returned for each window. A visual break can
fall within one selected run. Only joins between runs of a selected segment
show a bridge. An exclusion after a gap can start before the window.
Resolve its reason with the library's full-clock mask. A changed reason can reuse a
calculation with an identical mask.

Keep the segment strip and excluded sample markers independent under
**View**, both initially off. Keep the exclusion count visible and leave
event points independent. Show the selected window's peak counts and
crossing interval below the plots. Give both detectors' counts and reasons
on hover. Keep readouts aligned and give each its own row in the overlay.
Preserve the strip height during a drag and
clear the moving window's results. Scroll the plot stack when the axes
and captions need more height. The controls stay visible.
[Check the samples and export](../../tests/desktop/README.md#inspect-an-interruption)

For comparisons across exposures, consider matched vertical scales.
Label a magnified view with its units and range.

## Which controls belong together

Offer one control when the meaning, units and usual scope are the same. The
selected ROI can preview a setting. Saving it applies it to every recording
that uses that readout.

| Scope | Normal controls | Detail when needed |
| --- | --- | --- |
| Question and spectrum | Target period range, in the display unit. Label the band used for each displayed peak. | The equivalent frequency range, named bands, the estimator and the minimum number of cycles. Sampling and gap limits. A 1–10 min target corresponds to 0.1–1 cycles/min. |
| Baseline for one readout | The method, fit scope, correction and output units together. The fitted baseline over the raw samples. Corrected traces at matched scale. | Only the parameters of the chosen method, such as degree, transition frequency, and gap and edge treatment |
| Detector input for one readout | One **Detector input** section holding the smoothing mode (off, fixed or spectrum-guided) and the settings both detectors share | The minimum range, range percentiles and crossing interpolation. The filter parameters of the chosen mode. For guided smoothing, the cutoff applied in the selected segment. |
| Individual detector | Peak reversal under the peak detector. Up and down thresholds under the plateau detector. The active values when someone inspects an event. | The minimum reversal and the span level with the peak detector. The span level sets the crossing level as a fraction of each cycle's amplitude. The threshold method with the plateau detector. |
| Display | Scale lock, magnification, which points to draw, plot style | Local display preferences. They change how a trace looks, never a value. |

**Shared controls.** The minimum range applies to a segment's percentile
range, in the corrected signal's units. A segment at or below it is not
analyzed. Crossing interpolation places a crossing between its two samples.
The gap limit decides which samples can be used together. These controls
apply even when the low-pass filter is off. Keep separate settings for each
readout, because readouts can have different units. To test the design,
change one shared value and compare both detector inputs with the exported
settings.

**Baseline choices.** The shortcut keeps one applied custom fit for each
readout in the open session.
Keep the saved split rule when returning to **None**.
A canceled preview cannot replace these settings. Show
the full active processing for each readout. Give
each offered method its own controls, and keep specialist choices under
**Advanced**. Choose a recommended method only by comparing performance on the
target signals.

**Comparing settings.** Preview the saved and candidate settings on the same
samples and axes. Include a short or interrupted window beside clearer
examples. Show slow waves absorbed by the baseline, edge excursions, shifts in
event timing and lost measurements. Distinguish display smoothing, detector
smoothing and the baseline fit. When comparing spectra, state which input each
used. **Apply to draft** names the affected readouts and recording count.

## Color and figure panels

Keep readout and condition colors stable across subsets of the data, and give
each color a second cue. On a laptop screen, try a dense two-readout trace, a
nearly flat trace and a child ROI against its parent. Check them in grayscale
and under simulated color-vision deficiencies. Ask a reader to identify the two
readouts, the detector input, the event type and a censored edge without
relying on hue. Let that task guide the palette.

Figure-panel export is a later option. A first candidate is one ROI across two
exposures at matched scales. Export the plotted values with window identities,
units, axes and the applied style. A panel of a magnified interval carries
that range.

## Ideas to keep open

- **Case links and paired family views.** A report could open a specific
  recording, window and ROI. A view could show a parent and selected children
  across both readouts on linked time axes.
- **ROI comparisons.** The prototype compares simultaneous samples of ROIs in
  one window with a correlation matrix and scatter plots. These are
  descriptive, and correlation from shared drift is not synchrony.
- **Further feature inspection.** Feature plots as in the MATLAB
  toolbox, and mixed-effects model results
  ([scoped later](decisions.md#questions-with-a-later-trigger),
  [workflow](workflow.md#cohort-results-and-models)).
