# Desktop application design

This page states the design goal of the desktop application, the lessons from its prototype and the order in which to build it. It is for researchers deciding how they want to work and for developers choosing what to build.

The desktop application is the graphical interface to the package, the Python successor to the MATLAB toolbox OscAr. It should request results from the package's analysis code through an application programming interface (API). This page is a working design. Statements about the prototype describe that earlier application. All other statements are proposals.

| Design question | Where to look |
| --- | --- |
| Where do metadata, window edits, exclusions, measurement support and cohort results belong? | [Workflow and data scope](workflow.md) |
| What should a new user see first? Which settings are shared? How should traces, markers and shortcuts work? | [Trace inspector and settings](trace-inspector.md) |
| What should we build first, and how do we try each step with a researcher? | [Implementation priorities](#implementation-priorities) |
| How does the desktop application request results and settings from the analysis code? | [Analysis API](api.md) |
| What do readout, window, observation and the other shared words mean? | [Glossary](../glossary.md) |

## Design goal

A researcher who opens one recording should be able to answer “what happened here?” on the first screen. A researcher who measures a cohort should use that same screen to explain any row of the exported feature table.

The package is for measuring oscillations in fluorescence imaging time series. The interface should work for recordings with different readouts, condition names and biological units. Choose the controls, project files and analysis API for the researcher's task.

A prototype convention needs a reason to carry forward. For example, keep event coordinates tied to observed samples, and give each shared detector setting a single field.

## Lessons from the prototype

The prototype is a desktop application built with the Qt toolkit for one research project. That project was its only user. The prototype detects events with two time-domain detectors, one for peaks and one for plateaus. Each row below pairs what the prototype does with the consequence for this design.

| What the prototype does | Design consequence |
| --- | --- |
| It opens an imported project with one or two configured readouts. A project with one readout already gets a full-width trace. Its launcher accepts a project folder. | Reuse the inspector to open one supported recording directly. Add project setup when someone wants to organize recordings or save project-wide choices. See [Opening one recording](workflow.md#opening-one-recording). |
| Its opening view places review commands, a reviewer field, a review filter and progress counts beside the trace. A manufactured recording without grouping metadata still showed a count of zero known biological units. | Give that space to the trace, the window bounds, the measurement settings and the consequence of the current edit. Show grouping fields only when the project uses them. See [First view](trace-inspector.md#first-view). |
| A child ROI can be reviewed on its own, and its label shows that status. The progress count, **Next unreviewed** and the group review action cover only top-level ROIs. | Name the ROI population wherever progress appears. Keep a child's inspection history available from that child. See [How much review is useful](workflow.md#how-much-review-is-useful). |
| The corrected trace shows event markers and the detector input in every calculated window of the selected ROI. Each marker identifies its source window. | Select a child ROI and try moving between windows. A researcher should be able to follow the sequence of events while selecting a different window to edit. See [Navigation and drawing](trace-inspector.md#navigation-and-drawing). |
| Its desktop and batch analysis share one window calculation. A snapshot records features, settings, membership and inspection history. The research project built its cohort feature browser and availability report outside the prototype. | Build cohort inspection and export on the same results and identifiers. See [Cohort results and models](workflow.md#cohort-results-and-models). |

## Implementation priorities

The first row lists prototype behavior to keep. Build the package's desktop application in the order of the numbered rows. Each row ends with a check to try with a researcher. [Measuring a cohort](workflow.md#measuring-a-cohort) gives the order of decisions inside the application.

| Priority | Change | Try it with a researcher |
| --- | --- | --- |
| **Carry over from the prototype** | Draw event markers in all calculated windows. Start with a small marker set. Navigate with two modifier keys. | Follow one child ROI across two windows and identify an event in each. Trim the second window, then undo the trim. Check both markers against their recorded times. |
| **1. Open one recording** | Build a minimal inspector around one recording, with its time axis, readouts and ROIs. Keep the trace, the window bounds and a scoped exclusion within reach. | Open one supported recording without cohort metadata. Follow a window, trim a transient and explain what remains measurable. Repeat with two readouts. |
| **2. Choose a common analysis** | Make the baseline visible. Give each shared detector setting of a readout one source, which both the peak and plateau detectors read. | Preview a baseline on a drifting trace and on a quiet one. Change one range setting. Check that both detectors and the exported settings agree. |
| **3. Add a project and cohort curation** | Put metadata and channel mapping in project setup. Show how a window edit changes measurement coverage. | Map two readouts, shorten one window and exclude one ROI in that window. Check the affected membership and duration counts. |
| **4. Inspect cohort features and export** | Open any feature row in the inspector, including a row with an unavailable value. Show the saved settings and membership at export. | Follow a missing period to its trace. Compare a measurable feature and its units with the named snapshot. Reopen the snapshot and recover the same identities and settings. |

Give each draft edit an explicit scope. Let the inspector request results for the selected recording, window, ROI and readout. The cohort view can group those results and link back through the same identifiers. See the [analysis API](api.md).

Try step 1 with someone new to the desktop application. Use manufactured recordings with one or two readouts, a flat trace, a short window and a parent ROI with children. Add a real inspection task, such as following one ROI across repeated exposures.

## Ideas to keep open

- **Case links and paired family views.** Let a report open a specific recording, window and ROI. Show a parent and selected children across both readouts on linked time axes. Both ideas help a report demonstrate specific cases, and both are general enough to belong in the package.
- **Mixed-effects models.** These regression models account for repeated measurements within groups, such as biological units. Start with cohort feature inspection. A later model view could show an existing fit beside the observations, groups and missing values behind it. See [Cohort results and models](workflow.md#cohort-results-and-models).
- **Figure panels.** First try the shared visual style on dense traces, weak signals and child ROIs. Choose a panel format when someone names a figure they want to reuse. See [Plot style and panel export](trace-inspector.md#plot-style-and-panel-export).
