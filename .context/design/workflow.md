# Researcher workflow and data scope

Purpose: describe the researcher's path from one recording to an export of many, what each saved decision means and at which scope it acts.
Read when: designing the starter, file mapping, adding recordings, saving, the measurability preview or the cohort view.
Update when: the starter, a supported input layout, the meaning or scope of a saved decision, or the order of the researcher's steps changes.

## Opening a recording

**Open recording…** reads one Excel file or CSV into memory. The inspector
fits the entire clock and shows every readout of the selected ROI. It
measures the initial windows and selects the first one. **Baseline** starts at **None** unless
settings were supplied. Scripts and the desktop use the same reader.
[Import guide](../../docs/import.md)

**Open recording folders…** starts a new draft from the selected folder
and its immediate subfolders. One confirmed workbook per folder lets the
recording ID come from the folder even if filenames repeat. Ask the
researcher to choose between different files. Show byte-identical ROI
files once. Accept **Workbook only** for any recording. Build the draft
only after all choices and [outline checks](architecture.md#bringing-in-roi-geometry)
succeed. Report import issues by folder before replacing the session. A
clock reset can discard early rows, even if the remaining samples look
complete. `Draft.start` accepts additional recordings without creating undo
history. Require the same channels for automatic readouts so a channel
found only in a later recording cannot disappear.

**Save project** writes [protected raw files](architecture.md#projects-and-curation),
the source mapping, normalized samples, optional outlines, settings and
decisions into a folder the researcher chooses.
**Open project** reopens it even after the source files have moved.
Adding recordings to an existing project remains a Python operation.

### Windows from protocol marks

The prototype initializes windows on import. Do that once in the library
for each new recording. A researcher can start measuring immediately
and trim, label or exclude windows after inspecting the protocol.
[Exact sample assignment](methods.md#sampling-interval-windows-and-segments)

Each interval starts included with an ID and an empty condition. A mark
can describe an observation within an exposure, so keep the original mark
and avoid interpreting its text as a condition. For a known protocol a
script can supply the curated windows when starting or adding a recording.
Keep these decisions intact on reopening and re-import. A replacement
clock must support all saved bounds. If it ends too early, trim first.

Without interior marks, open one editable window for every source type.
This gives an immediate measurement and preserves a common unit of analysis.
Trimming and adding a window suits disjoint time ranges. For adjacent
ranges, consider a **Split window** action when revisiting window editing.
Let the researcher specify the first sample of the second window and end
the first on its predecessor. Preview both ranges and make one undoable
edit. Keep the original protocol marks. Decide how to handle existing
conditions, notes and exclusions before splitting curated windows.

**Fit all** shows the full recording. Keep measurements tied to the same
windows across the inspector, the script and the project export.
[Window controls](../../docs/peaks.md#edit-a-window)

## The starter project

The [public walkthrough](../../docs/getting-started.md) takes a lab member
from **Open example…** to the peak in the exported event table. Both the
desktop and `create_example(destination)` make a new writable copy. A script
can measure it from any working folder with the `excel` extra.

For the original-style file used in development, run
`uv run python tests/make_original_example.py <example-folder>`. It writes a
genuine binary MetaFluor-style `.xls` with the starter's ratios and mark. The
inspector tests also exercise positional mapping with the column labels
removed.

The [saved-session walkthrough](../../docs/getting-started.md#save-and-reopen-your-edits)
adds a trim, an exclusion, undo and a save. Reopening in a fresh Python
process recovers the edited bounds, the native sample indices, and the peak
result or the reason for an exclusion
([session tests](../../tests/contracts/test_project.py)). The walkthrough waits for a
clean Windows lab machine, and the same wheel for macOS and Linux. A bundled
installer depends on what stops a colleague from installing the wheel.

## Where things belong

| Scope | What it describes | Where to act on it |
| --- | --- | --- |
| Project | Readout declarations with source channels, labels and units; settings for each readout; declared metadata fields | **Project setup** defines these once. An acquired intensity and a derived readout can have different sources and units. For example, show a ratio of two excitation channels and a single-channel reporter with their recorded source identities. |
| Biological unit and recording | A recording holds one acquisition, with its time axis, gaps and protocol marks. Metadata can link several recordings to one biological unit, such as one donor or one cell culture. | The project's recording table edits common metadata in bulk and shows missing values. Selecting a recording shows its actual exposure order and raw channels. |
| Window | One interval of a recording, with its condition, inclusive bounds and notes | Edit the bounds once on the recording timeline. All ROIs share them. Show the commanded exposure and the trimmed interval together. |
| ROI and family | A recording contains several ROIs. A child ROI can have a named parent. The same ROI occurs in several windows. | Use the same ROI tree for every window. Show a child's parent and, optionally, its siblings. Count top-level and child ROIs separately. |
| Observation | A recording, window, ROI and readout identify one measurement. Inclusion of an ROI in a window covers every readout. | Show each readout's trace, events, segments and reasons for unavailable values. Keep sample exclusions visible for the readout they affect. |
| Export | A table of observations from the saved project, with the inclusion and reasons of every planned observation | Filter and compare in the cohort view. Carry each observation's identity back to its trace. Show the export population even when the view is filtered. |

The commanded exposure is the interval in which the protocol applied the
window's condition. Windows and ROIs are two ways to select data within a
recording. Moving a window edge affects every ROI in that window. Excluding one
ROI in that window can leave its other windows and its siblings usable.

## Measuring many recordings

Treat this as a route through the proposed [views](desktop.md#layout).
The [working inspector](desktop.md#working-now) already covers the trace
tasks. A researcher can start with one recording, revisit any decision or
resume a saved project without exporting.

1. **Check the inputs.** Start on a raw trace. Confirm the clock, source
   channels, units, gaps and protocol marks. For a project, check the
   recordings together. Enter metadata as it becomes available. Tabulate
   recordings, biological units, conditions and missing fields before
   measuring. Count repeated exposures separately from distinct units.
2. **Set the windows.** Keep the full protocol visible. Compare commanded
   exposures with the included samples. Trim once for all ROIs. Explain
   a removed transient in the window note. Follow one ROI across repeated
   exposures and compare neighboring ROIs within one exposure.
3. **Choose the project settings.** Define the target period range and
   compare the same candidate on typical, weak, drifting and interrupted
   traces. Check whether the baseline absorbs slow waves or creates edge
   excursions. Check detector input, landmarks, timing and the reference
   spectrum. [Setting scopes](desktop.md#which-controls-belong-together)
4. **Reconcile results with the recording.** Follow a feature row or a
   missing value back to its window, ROI, readout and source samples. Check
   the reason before changing an exclusion, a window or a shared setting.
   Return to the same row and filters. Identify results awaiting recalculation.
5. **Save and resume.** Save at any step. Reopen the project with the same
   samples, decisions and settings. Restore navigation locally where the
   identifiers still exist. Export a saved revision when a table or handoff
   is needed. Show which observations the export covers.

An interruption discovered in the feature table may send the researcher
back to the raw recording. A new recording added later may need only its
mapping, metadata and windows checked against existing project settings.
Neither route requires marking every ROI as inspected.

### Protocol order in recording metadata

For the future cohort table, suggest condition labels already used in the
project when a researcher names a window. Allow a new label. A window's ID
keeps edits and results attached to the right interval when its condition
changes.

Show the conditions in time order, for example **Low → High → Low**.
Keep both occurrences of **Low**. Show a blank label as **Unlabelled**
and flag the gap. Keep an excluded window in sequence and indicate its
exclusion. The protocol still happened.

Derive this display from the windows each time. A second editable string
could disagree with the individual labels. Compare ordered labels across
recordings and show where they differ. Offer corrections without silently
changing another recording. The sequence describes the analyst's windows.
One exposure can have several windows and a mark can be an annotation.
Check these cases before using the sequence to group protocols.

## Saving decisions

Browsing, zooming and previewing need no project. Save bounds, settings,
notes and exclusions when a researcher wants to resume or share the
measurements. An exclusion needs one specific reason and one scope. Show which
data an action affects before saving. The inspector lists the differences
across recordings since the last save or the start of the draft.
Accept them together to keep settings and curation on one revision.
The saved state supplies the export's inventory.

For example, movement in ROI `B2` during the second exposure can justify
excluding that ROI in that window. Its parent, its siblings and its earlier
exposure keep their own decisions. A note can record uncertainty while the
observation stays included.

The first saved-session check works now on the starter:

1. Check the two initial windows. Trim the first and exclude `R2`
   there with a reason.
2. Undo the exclusion, verify its scope, then reapply it and save.
3. In a fresh Python process, reproduce the native sample indices and the peak
   result for `R1` in the trimmed window. Recover the reason for `R2`, and the
   measurements in the other window.
4. Interrupt a save between two file replacements and recover the complete
   revision. An external edit made in Excel is kept beside the pending draft.

Re-import the two named ROIs with their columns exchanged. The saved reason
belongs to `R2` after it moves. A removed, renamed or ambiguous ROI needs
reconciliation. If the changed sheet has only positions, or a locally assigned
ROI name, ask the researcher to map the affected ROI. Row overrides stay tied
to the version of the source that supplied those rows. The
[reader tests](../../tests/contracts/test_readers.py) exercise these identities and
changed files.

## What can be measured after an edit

A window edit changes which periods the data can measure. Show duration
support beside the boundary grips. Duration support says whether the usable
data last long enough for a measurement.

Take a 1–10 min target and settings that require two cycles at the lower edge.
The slow end then needs 20 usable minutes. A window's reference segment is its
longest segment, and it supplies the window's spectrum. Trimming it from 22 to
18 min lowers its longest measurable period from 11 to 9 min.

The fast end of the target, 1 min, has its own sampling requirement. Let a
researcher keep the scientifically appropriate trim even when it costs
slow-period coverage. State what each count tests. A count of reference
segments lasting at least 20 min tests duration alone. Detector and sampling
rules can still leave a value unavailable.

| When | What to show |
| --- | --- |
| While dragging | Tentative bounds, the number of native samples, interruptions and the span of usable data for each readout. Label estimates as previews. A long gap can split one long window into two short segments. |
| On release | Updated totals for full, partial and unavailable period coverage. Recalculate the affected observations in the background with the same segment, gap, sampling and exclusion rules as the calculation. Show the difference from the saved project. |
| After calculation | Which features have values. Distinguish cycle amplitude, crossing intervals and enough adjacent intervals: a trace can supply an amplitude but too few intervals for a period. Keep excluded, pending, failed and measured-but-unsupported cases distinguishable. |

At project scale, show the denominator and the readout with each count. Offer
condition and biological-unit breakdowns when metadata exist. Selecting a
count opens its contributing windows, including those missing a measurement.

## Cohort results and models

These ideas are [scoped later](decisions.md#questions-with-a-later-trigger).
The MATLAB toolbox also plotted features against each other.

Start with the [proposed recording and observation tables](desktop.md#layout).
For a later comparison plot, choose one feature and readout. Include units,
individual values, grouping and missing values. Keep repeated windows
connected to their ROI, recording and biological unit. Use the same
observation identifiers in the inspector, tables and Python API.

**Models** can be a later view inside **Cohort**. A first version could open
an existing mixed-effects fit for a saved export. A mixed-effects model is a
regression that accounts for repeated measurements within groups. Show the
formula, contrast, estimate, confidence interval and fitting warnings, and the
observations and distinct biological units used for that outcome. Link
unavailable outcomes to their reasons. Grouping variables come from project
metadata. Each project supplies its own contrasts and fitting code.
