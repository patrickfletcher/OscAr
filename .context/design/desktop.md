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

1. **Open and measure.** In a fresh installation, open the original-style
   MetaFluor file and its edited, ratio-only counterpart. Use surviving column
   labels or the same positional mapping available to a script. Find the retained
   marks and a periodic region's event in each. Compare that event with the
   script's export. Select the control and see its measured count or reason
   for an unavailable period. Begin with a read-only view.
2. **Save and resume.** Trim a window, exclude a region in that window with
   a reason, and undo the edit. Save a change, close the application, reopen
   the project and compare its result to a new Python process. Restore the
   last valid selection and zoom locally.
3. **Expand the measurements.** Add the other detector and spectral display
   as the matching library methods land. Give each common detector setting
   one stored value and keep draft previews visible until saved.
4. **Add cohort navigation for a named task.** A future cohort view can open
   the same inspector on an exported observation, including a missing value.

The [starter walkthrough](workflow.md#the-starter-project) is the first lab trial.

## Ideas to keep open

- **Case links and paired family views.** Let a report open a specific recording, window and ROI. Show a parent and selected children across both readouts on linked time axes. Both ideas help a report demonstrate specific cases, and both are general enough to belong in the package.
- **Mixed-effects models.** These regression models account for repeated measurements within groups, such as biological units. Start with cohort feature inspection. A later model view could show an existing fit beside the observations, groups and missing values behind it. See [Cohort results and models](workflow.md#cohort-results-and-models).
- **Figure panels.** First try the shared visual style on dense traces, weak signals and child ROIs. Choose a panel format when someone names a figure they want to reuse. See [Plot style and panel export](trace-inspector.md#plot-style-and-panel-export).
