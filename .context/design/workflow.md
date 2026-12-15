# Workflow and data scope

Purpose: define the first lab exercise, session persistence and the scope of project edits.
Read when: designing the installed example, file mapping, reopening or cohort export.
Update when: the lab exercise, supported input layout or meaning of a saved edit changes.

## Opening one recording

**Open recording** reads an Excel file or CSV into memory. **Open
project** resumes a saved analysis. Use the same readers for both scripts
and the desktop. An original MetaFluor export supplies its acquisition header.
An edited sheet can start at the column labels, with time and just the saved
calcium ratio for the remaining regions. Read its declared unit and use the
ratio values directly. If the first row contains data, preview that row and
map by position. Ask for the time unit when it is missing. Show source mark
times and preserve their relationship to the sample clock.
Display raw samples, marks and gaps. With no saved settings show **Baseline** set to **None**.
For an unmarked recording preview its full span. When marks divide it,
preview one candidate exposure while keeping the whole recording visible.

**Save as project** persists the source mapping, normalized samples,
settings and accepted bounds in a folder chosen by the researcher. Cohort
metadata are optional. [Save and resume](api.md#85-resuming-a-session)

## The starter project

A lab member should be able to complete this exercise with an installed
package, a writable folder and no source checkout or Excel installation.

1. Choose **Open example** or call the proposed `oscarkit.create_example(destination)`
   from Python. Both create the same writable example in a new folder. Generate
   a genuine Excel file (`.xlsx`) starting with a time label in minutes
   and a named ratio column for each of two regions. Include a time-only
   protocol mark and declare that row convention. Include an equivalent CSV,
   the column mapping, the settings and a short runnable script with relative paths.
   Leave an existing example intact when the researcher requests a fresh copy.
2. Open the Excel file, select the periodic region and locate one event.
   Locate a protocol mark on the timeline. Inspect the drift-and-noise
   control with the same settings. Compare the event time and status on
   screen with the script's CSV export.
3. Trim a window and save the project. Close and reopen it. Run the script
   on that saved folder. It must recover the edited bounds, original sample
   indices and the same feature value or reason for its absence.

For the first lab trial, also supply a manufactured original-style
MetaFluor `.xls` with the same retained ratios and marks. Open both files
through the shipping reader. Repeat with just one region and its time
column. Also remove the column labels and map the two columns by position.
The first numeric row must remain a sample. [Reader rules](api.md#9-io)

Use the same installed wheel and relative-path instructions on Windows,
macOS and Linux. For the script, install the Excel extra in an environment
without Qt. Exercise desktop opening with the GUI extra on all three systems.
Try the interactive walkthrough on a clean Windows lab machine first. If
installing Python is the obstacle, test a bundled launcher before extending
the desktop. Publish the quickstart with the working example.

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

## Saving decisions

Browsing, zooming and changing a preview need no project setup. Save bounds,
settings, notes and exclusions when a researcher wants to resume or share
the measurements. An exclusion needs one specific reason and one scope.
Show which data the action affects before saving. The saved state supplies
the export inventory.

For example, movement in region `B2` during the second exposure can justify
excluding that region in that window. Its parent, siblings and earlier
exposure retain their own decisions. A note can record uncertainty while
keeping the observation included. [Product decisions](../project.md#product-decisions)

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
