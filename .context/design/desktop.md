# Desktop design

Purpose: state what each view is for, the interaction rules that protect measurements and the reasons behind them.
Read when: changing the inspector's views, controls, navigation, drawing or background computation.
Update when: a view's purpose, an interaction rule or a reason changes. Control names and steps live in the guides.

A researcher who opens one recording should see what happened on the first
screen. One who measures many should use the same screen to explain any row
of the exported table. The [guide](../../docs/README.md#work-in-the-inspector) describes the
controls and the [inspection tasks](../../tests/desktop/README.md) check them.

## What each view answers

| View | Question | Reads |
| --- | --- | --- |
| **Traces** | Which samples and settings produced this observation? | The draft |
| **Cohort** | Does the experimental design match the plan? | The draft |
| **Features** | What did each observation supply, and how do they compare? | The saved revision |
| **Diagnostics** | Which observations support a comparison? | The saved revision |

- **Keep four tabs.** Each answers a different question, and a required
  sequence would interrupt a return to the recording. A single file opens on
  **Traces** with no tab bar.
- **Saved results never mix with a draft.** Hide them during a preview or
  unsaved edits. Earlier values beside changed traces would mislead.
- **Give each task one primary control** in the view where it is needed, with
  a menu route to the same action. Keep help beside the control.
- **Before adding a control or view,** name the task that is hard today.
  Check it at laptop size.

## Rules that protect a measurement

- **The desktop consumes results.** Measurement and the interpretation of
  settings stay in the library. The [view model](../../src/oscarkit/desktop/model.py)
  imports no Qt, so navigation, undo and preview can be tested alone.
- **Three kinds of change stay apart.** A display choice changes the view at
  once and is remembered locally. A measurement setting is previewed, then
  applied. Curation edits the draft. The last two are undoable. A display
  change preserves the edit target and any preview.
- **Show only results that match the current request.** Clear derived curves,
  markers and values as soon as their input changes. If the new calculation
  fails, show its reason beside the raw samples.
- **Empty states look different:** pending, failed, excluded, unavailable
  with its reason, and measured with zero events.
- **Name the target and scope of an edit** before it is accepted. Use a modal
  editor where navigation could redirect it.
- **Draw from the library's arrays, never from a plot item.** A plot item's
  `getData()` returns its clipped display dataset, not the values it was
  given. The overlay and the vertical fit still read it, so a flat ROI
  changes what the next trace shows
  ([known issue](../known-issues.md#breaks-in-the-route)). A saved figure
  must draw from library arrays too.
- **An edit is a function of the current draft.** Re-import builds its draft
  from a copy taken before its file dialog and replaces the draft
  whole. Rebase such an edit on the current draft, and commit typed text first.

### Command availability

The [command rules](../../src/oscarkit/desktop/commands.py) decide what is
available in one place for menus, buttons and shortcuts. Test a new
combination without Qt.

- An unfinished drag has no entry in the undo history. Undo, redo, opening
  and saving wait for release. Changing the selection cancels the drag.
- A result row can refer to a different region of interest (ROI) from the
  explorer. Selection edits and explorer shortcuts wait on the results tabs.
  Metadata stays editable.
- A preview can coexist with a saved revision, and only a clean project can
  export then. A single file needs applied settings.
- A running export has captured its inputs. Editing continues. Saving, opening
  another session and a second export wait.

### Settings preview

Preview is how a researcher judges a setting until sensitivity evidence
exists. It recalculates the selected observation on the same axes, then the
ROI's other windows. Results are labelled **Preview** and carry the
candidate's settings identity, so they never mix with saved ones. Keep the
starting results for an immediate cancel. **Apply to draft** names the
affected readouts and recordings.

The editor is generated from the settings catalog. A readout's tab holds its
baseline and detectors. **Shared** holds sampling, support, spectrum and
agreement. Offer one control when the meaning, units and scope are the same:
both detectors share a readout's smoothing, range and crossing interpolation.
When choosing a baseline, compare slow waves absorbed, edge excursions, moved
events and lost measurements.

### Background computation and stale results

- Drafts are immutable. A worker measures the draft that produced its request
  key, so a later edit cannot change a running calculation.
- Measure the selection first, then its comparison ROIs, then its other windows.
  A selection change replaces queued work. A late result can enter the cache
  and triggers a draw only if it is still current.
- The [trace cache](../../src/oscarkit/desktop/trace_cache.py) keeps current
  requests and a bounded history. Its limits are working defaults. An evicted
  result must recalculate to the same records.
- Recalculate on release of a dragged bound and after a pause in typing.
- Traces, saves and exports run on workers. Only the main thread installs a
  rebased draft, and only after a successful save. Opening a project,
  reading a source file and drawing a trace run on the main thread, so a long
  trace pauses the window ([measured](../known-issues.md#performance)).
  Test a worker's result with a real event loop, never a polling loop of
  `QTest.qWait`.

## Traces

- **Raw samples and marks give context. Derived values appear only for
  windows.** Comparison ROIs are visually distinct and never change the selection.
- **The recording has two independent selections,** a window and an ROI.
  Listing every ROI under every window would hide which edit affects all ROIs.
- **Break lines at skipped acquisitions.** This is a visual rule. The segment
  strip shows which runs the detectors used. A visual break can fall inside
  one measured segment.
- **Show the signal the detectors received.** Draw smoothed input as a thinner
  solid line over the corrected signal. Reserve dashes on the raw plot for
  fitted baselines, so a second readout is never mistaken for a fit.
- **Markers are points and plateau states are intervals.** They toggle
  separately. Hiding points changes no count.
- **Draw a censored edge differently,** and connect states only across
  uncensored edges within a segment. An unknown state, an excluded span and a
  missing result differ.
- **Disable generic plot transforms.** They change a signal under its marker
  while keeping its units.
- **Keep the time axis still while trimming.** Dragging keeps off-sample
  times. Stepping lands on a sample.
- **An overlay scales each readout on its own axis** and matches colors to the axis.
- **Give color a second cue.** Test dense, flat and child traces in grayscale
  and with simulated color-vision deficiency.

## Features and Diagnostics

Both read one [results model](../../src/oscarkit/desktop/results_model.py) of
the saved observations, so their rows, values and reasons match the export.
[Which evidence stays beside a value](comparison.md#which-evidence-stays-beside-a-value)
decides what the details show.

- **Three choices stay separate:** the visible columns, the feature being
  explained and the selected observation. Resolve the observation by key
  across sorting, a visit to **Traces** and a change of view.
- **Column counts and scales use the full readout and ROI level,** whatever is filtered.
- **Window positions come from the plan** before sorting or filtering. A
  missing window keeps its place, so a line never crosses it.
- **A plot can hide rows.** Show omissions beside it and keep them selectable.
  Keep overlapping points selectable.
- **A followed count stays visible in the caption,** with its ID count and, for
  two conditions, **any repeat**. Clear it when the rows it describes no longer apply.
- **Outcomes partition the planned observations** into excluded, failed,
  unavailable and available. A measured zero is available. A support flag
  qualifies a value.
- **Pair by recording and ROI together** unless the researcher chose a
  biological unit in **Cohort**. Count each known ID once.
- **One group's status cannot explain another's blank.** In a [short window](../../tests/desktop/test_results.py)
  timing is available while every spectrum is unavailable. A baseline can fit
  while fractional correction fails on a zero divisor.

## ROI map and parents

- **Top-level means that no parent is assigned.** It does not establish that
  an ROI covers a whole cell. Parent and child keep independent measurements
  and inclusion.
- **Neither overlap, draw order nor size establishes a parent.** Ask which ROI
  to select where shapes overlap.
- **A small unassigned ROI waits for review.** The library withholds its rows
  from feature tables and records no exclusion. The [size check](../../src/oscarkit/_curation.py)
  is independent of whether an ellipse suggests a parent, because an ellipse can
  fit poorly. An ROI with no recorded box is never checked. The size thresholds
  and the [suggestion thresholds](../../src/oscarkit/desktop/subregions.py) are provisional.
- **Suggest a parent only when one candidate is unambiguous.** Leave partial
  overlaps, similar sizes and nested families unselected. Resolve an outer ROI
  first, because a link to an inner one can silently clear the outer's review.
- **Prefer recorded outlines.** The centre of an L falls inside its ellipse and
  outside its true shape. Label a map **Approximate** or **Recorded**.
- **Review the included recordings together in one undoable edit.** One at a
  time proved tedious.

These rules have [geometry checks](../../tests/desktop/test_roi_review.py) and
no check against independently known families.

## What trials have shown

- A folder trial found readout order, overlay fits, window adjustment, ROI
  highlighting and parent review usable. It was easy to miss baseline
  shortcuts under **Settings**, so they moved to the toolbar.
- A first table of timing alone required switching views to compare timing with
  level. The project trial favored related values with details on demand.
- Moving between results and traces felt responsive in that trial.
- These trials were internal. [First use](../../tests/desktop/README.md#watch-a-first-use)
  by someone else remains open.
