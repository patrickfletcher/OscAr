# Workflow and data scope

This page describes how a researcher moves from a quick look at one recording to a measured cohort. It also says where each kind of data and each decision belongs.

This page is a working design. Statements about the prototype describe that earlier application. All other statements are proposals. [Desktop application design](desktop.md) gives the design goal and the build order. The [glossary](../glossary.md) defines the terms used here. [Trace inspector and settings](trace-inspector.md) describes the main view and its controls.

The desktop application has one trace inspector with two ways in. **Open recording** is for a quick look. **Open project** adds shared analysis settings, curation, comparisons and export. A project may contain just one recording.

## Opening one recording

The prototype opens project folders in its own normalized layout. It can inspect an otherwise readable recording whose metadata are missing. Saving curation requires a suitable project. Opening a file directly and a graphical metadata editor are proposed additions.

Start direct opening with a file format that the importer already reads. Use the importer's known time and signal mappings. Ask for a time column, time units or signal identity only when the mapping is ambiguous. Show the original samples on a time axis fitted to the recording. For a file without saved windows or settings, preview the recorded span with a labeled measurement preset.

Let the researcher zoom, select a region of interest (ROI), try a baseline and see event markers. Cohort metadata can wait. **Save as project** should carry the confirmed mappings. It should also offer to keep the chosen bounds and settings.

## Where things belong

| Scope | What it describes | Where to act on it |
| --- | --- | --- |
| Project | Source-channel mappings, one or two analysis readouts, display names, units, target periods, shared settings and metadata fields. | **Project setup** defines these once. An acquired intensity and a derived readout can have different sources and units. For example, show a ratio of two excitation channels and a single-channel reporter with their recorded source identities. |
| Biological unit and recording | A recording holds one acquisition, with its time axis, sample gaps and protocol marks. Metadata can link several recordings to one biological unit, such as one donor or one cell culture. | In the project's recording table, edit common metadata in bulk and show missing values. Select a recording to inspect its actual exposure order and raw channels. |
| Window | One interval in a recording, with its condition, inclusive bounds and boundary note. | Edit the bounds once on the recording timeline. All ROIs share those bounds. Show the commanded exposure and the trimmed interval together. |
| ROI and family | A recording can contain several ROIs. A child ROI can have a named parent. The same ROI can occur in several windows. | Use one ROI tree throughout the inspector. Show a child's parent and, optionally, its siblings. Keep counts of top-level ROIs and child ROIs distinct. |
| Observation | A recording, window, ROI and readout identify one measurement. A local inclusion decision covers the ROI and window across all configured readouts. | Show the selected readout's trace, events, support and reasons for unavailable values. Keep readout-specific sample exclusions and concerns visible at their own scope. |
| Cohort and export | A cohort view combines observations from the project. A named snapshot records one saved membership and recipe. | Filter and compare measurements here. Carry each observation's identity back to its trace. Show the export population even when the browser is filtered. |

The commanded exposure is the interval in which the protocol applied the window's condition. Window and ROI are two ways to select data within a recording. Moving a window edge affects every ROI in that window. Excluding one ROI in that window can leave its other windows and its siblings usable.

## Measuring a cohort

These are the decisions in their usual order. A researcher can return to the trace at any step.

1. **Define the question and inputs.** Enter the target period range in minutes, for example 1–10 min. Map each readout to its source columns, and set its label, units and order. Preview the mapping on one recording. Add the recording, condition and biological-unit metadata that the intended comparison needs.
2. **Inspect and trim.** See the full recording, acquisition gaps and protocol marks while adjusting window edges. When you trim a transient, save a short scientific reason at the window. Record a local or broader exclusion where the acquisition warrants it.
3. **Choose a baseline for each readout.** Compare the saved treatment with a temporary alternative on typical, weak, drifting and interrupted traces. Use matched scales to see whether the trend follows a slow wave or introduces edge excursions.
4. **Tune the measurement if needed.** Start from the saved detector and spectral settings. Inspect the detector input, event landmarks and measured intervals beside the corrected signal. Preview the same settings on other windows before saving them for the project.
5. **Inspect the features and export.** Check values, units, reasons for unavailable values and biological-unit counts. Export a named snapshot from the saved bounds, decisions and settings. Include feature and event tables, provenance and the exclusion inventory.

[Which controls belong together](trace-inspector.md#which-controls-belong-together) describes the controls for steps 3 and 4.

## How much review is useful

Match the interaction to the decision the researcher is making.

| Researcher's decision | Proposed interaction |
| --- | --- |
| “I looked at this trace” or “I want to try another setting” | Browse or preview freely. Keep the selected scope and any unsaved edit visible. Looking, navigating and recomputing do not record an inspection. |
| “Keep it, but record what bothers me” | Add a concern at the relevant scope or readout. A weak signal or an unavailable period can stay in the cohort. |
| “These data are unsuitable” | Choose **Exclude** and record one specific reason. Offer four scopes: **this ROI in this window**, **this ROI throughout the recording**, **this window** and **this recording**. Show the affected identities before saving. Show the reason inherited from a broader exclusion. |
| “Someone will rely on knowing what I inspected” | At handoff, identify the observations, samples and settings that person needs documented. Try a compact inspection summary if a lab needs one. Let that use determine its fields and interaction. |

The prototype exports a snapshot in one of two modes. Both modes cover every saved window of every top-level ROI, and both keep exclusions in an inventory. **Exploratory** export permits incomplete inspection. **Completed inspection** checks the applicable records, including the reasons for exclusions.

A project can require more before a publication handoff. For example, it can require inspection of identities, bounds, artifacts and processed traces. A future export of child ROIs should name its population explicitly.

Consider a movement artifact in ROI `B2` during the second exposure. It can justify **Exclude `B2` in this window**. Its parent `B` and its siblings keep their own decisions. To record an inspection of a child in the prototype, select that child and choose **Selected ROI in this window**. A future family action should list each member it will mark.

## What can be measured after an edit

A window edit changes which periods the data can measure. Show duration support beside the boundary grips. Duration support says whether the usable data last long enough for a measurement.

Take a 1–10 min target and a recipe that requires two periods. The slow end then needs 20 usable minutes. In the prototype, a window's reference segment is its longest continuous stretch of usable samples. That segment supplies the window's spectrum. Trimming it from 22 to 18 min lowers its longest measurable period from 11 to 9 min.

The fast end of the target, 1 min, has its own sampling requirement. Let a researcher keep the scientifically appropriate trim even when it costs slow-period coverage. State what each count tests. For example, a count of reference segments lasting at least 20 min tests duration alone. Detector and sampling rules can still leave a value unavailable.

| When | What to show |
| --- | --- |
| While dragging | Show tentative bounds, the number of original samples, interruptions and the span of usable data for each readout. Label estimates as previews. A long gap can divide one long window into two short stretches. |
| On release | Update the draft totals for full, partial and unavailable period coverage. Recalculate the affected observations in the background. Use the same reference-segment, gap, sampling and sample-exclusion rules as the calculation. Show the difference from the saved cohort. |
| After calculation | Show which features have values. Distinguish complete-cycle height, crossing intervals and supported cadence. A trace can supply a height but too few intervals for cadence. Keep excluded, pending, failed and measured-but-unsupported cases distinguishable. |

Cadence is the interval between matching landmarks in adjacent cycles. A supported cadence meets the recipe's support rules.

At cohort scale, show the denominator and readout with each count. Offer condition and biological-unit breakdowns when metadata exist. Selecting a count should open its contributing windows, including those missing a measurement.

## Cohort results and models

Make **Cohort** a project view. Start with one chosen feature and readout, with units, individual values, grouping and missing values. Keep repeated windows connected to their ROI, recording and biological unit. Selecting a point or an unavailable row should open the matching trace, window and settings. Use the same observation identifiers in the inspector, the cohort view and the package's application programming interface ([API](api.md)).

Treat **Models** as an optional later view within **Cohort**. A first version could open an existing mixed-effects fit for a named snapshot. A mixed-effects model is a regression that accounts for repeated measurements within groups. Show the formula, contrast, estimate, confidence interval and fitting warnings. Display the observations and distinct biological units used for that outcome.

Link unavailable outcomes to their reasons. A reusable interface can take grouping variables from project metadata. Each project supplies its own contrasts and model-fitting code.
