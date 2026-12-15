# Desktop application design

Purpose: define the single-recording desktop workflow and its acceptance checks.
Read when: implementing file opening, navigation, editing or saved sessions.
Update when: a desktop task or its relationship to the headless API changes.

The desktop displays the results returned by the library. The [delivery order](../project.md#delivery-order)
places each task. The [trace inspector](trace-inspector.md) specifies controls
and drawing behavior. [Researcher workflow](workflow.md) covers the starter
project and the scope of edits.

## Design goal

A researcher who opens one recording should be able to answer “what happened here?” on the first screen. A researcher who measures a cohort should use that same screen to explain any row of the exported feature table.

The package is for measuring oscillations in fluorescence imaging time series. The interface should work for recordings with different readouts, condition names and biological units. Choose the controls, project files and analysis API for the researcher's task.

A prototype convention needs a reason to carry forward. For example, keep event coordinates tied to observed samples, and give each shared detector setting a single field.

## Lessons from the prototype

The prototype is a desktop application built with the Qt toolkit for one research project. That project was its only user. The prototype detects events with two time-domain detectors, one for peaks and one for plateaus. Each row below pairs what the prototype does with the consequence for this design.

| What the prototype does | Design consequence |
| --- | --- |
| The prototype opens an imported project with one or two readouts. | Open a supported workbook directly. Use the full trace width for one readout and aligned time axes for two. |
| Its opening view gives space to reviewer fields and progress counts. | Give that space to native samples, the selected region, window bounds and active settings. Offer **Open example** next to **Open recording**. |
| Its event markers identify their window, including windows outside the current selection. | Let a researcher follow a region across exposures and check each event against its native time. |
| Its desktop and batch calculation produce the same numerical records. | Use the returned coordinates in the inspector and the saved-result writer. A failed preview clears its superseded overlays. |

## Implementation priorities

1. **Open and measure.** The installed inspector opens both Excel
   layouts and CSV. The script and inspector export the same samples, landmarks
   and stored settings for a selection. A failed recalculation clears the
   earlier markers, leaves the raw trace visible and disables export for that
   selection. [Inspector checks](../../tests/test_inspector.py)
2. **Save and resume.** The inspector uses the Python draft to add and trim
   windows, exclude a region with a reason, and undo or redo an edit. Reopen
   the project with its last valid selection of window, region and channel,
   and its zoom, on the
   current computer. The [inspector test](../../tests/test_inspector.py)
   compares results before and after reopen and checks a reordered source.

The following steps order desktop work. The library has its own
[numerical delivery order](../project.md#delivery-order). When a result changes,
check that the plot and export identify the same samples, events and settings.
The project API continues to handle drafts, undo and atomic saves.

3. **Follow one ROI across exposures.** Keep the ratio-only example full width.
   Add a paired example with two named readouts, two ROIs and two saved windows.
   If the file contains extra acquisition channels, choose the readouts once.
   Select one ROI for both plots. Link their time axes and label each with
   its own signal units. Keep the time zoom when browsing. Show marks and
   bounds on the same clock. Check both windows' plotted samples against a
   script. A missing signal should say which readout is unavailable.
4. **Trim while looking at the recording.** Add draggable bounds and a
   one-sample nudge alongside exact numeric entry. Show the selected ROI's
   events across calculated windows. Selecting a window chooses what to edit.
   Trim one edge, undo, redo, save and reopen. The edited window's sample indices
   must match Python. The other window must keep its events. Clear affected
   markers as soon as their inputs change. [Navigation and drawing](trace-inspector.md#navigation-and-drawing)
5. **Explain what processing did to a peak.** When the library supplies a
   fitted baseline, show the raw samples with their
   fitted trend, the corrected trace and the resulting events. Preview and
   revert a change on the same axes. Save settings with their readout and units.
   Give a setting shared by two detectors one editable value per readout.
   Compare the saved result and its settings with the script export.
   [Processing controls](trace-inspector.md#which-controls-belong-together)
6. **Compare measurements, then recordings.** Draw the stretches and cycles
   returned by the library. Show an allowed processing bridge distinctly
   from observed samples. Explain why an interval is unavailable. Show
   plateau events and spectra as those results become available. A first
   cohort task is to open a measured or unavailable row
   from a saved snapshot at its exact recording, window, ROI and readout.
   [Porting examples](api.md#how-to-use-the-earlier-implementations) and
   [cohort workflow](workflow.md#cohort-results-and-models)

The [starter walkthrough](workflow.md#the-starter-project) tests installation
and saving. For the next inspector trial, ask a researcher to follow the same
ROI through two exposures and explain one event from the trace. Observe where
they lose the ROI, the time scale or the event's window.

## Ideas to keep open

- **Case links and paired family views.** Let a report open a specific recording, window and ROI. Show a parent and selected children across both readouts on linked time axes. Both ideas help a report demonstrate specific cases, and both are general enough to belong in the package.
- **Mixed-effects models.** These regression models account for repeated measurements within groups, such as biological units. Start with cohort feature inspection. A later model view could show an existing fit beside the observations, groups and missing values behind it. See [Cohort results and models](workflow.md#cohort-results-and-models).
- **Figure panels.** First try the shared visual style on dense traces, weak signals and child ROIs. Choose a panel format when someone names a figure they want to reuse. See [Plot style and panel export](trace-inspector.md#plot-style-and-panel-export).
