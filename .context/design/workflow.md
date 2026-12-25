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

**New project…** treats each selected Excel file as a recording.
**New project from acquisition folders…** uses the selected folder
and its immediate subfolders. One confirmed workbook per folder lets the
recording ID come from the folder even if filenames repeat. Ask the
researcher to choose between different files. Show byte-identical ROI
files once. Accept **Workbook only** for any recording. Build the draft
only after all choices and [outline checks](architecture.md#bringing-in-roi-geometry)
succeed. Review [uncertain rows](../../docs/import.md#keep-the-protocol-marks-you-made-during-acquisition)
once across the selection. The folder trial found repeated mark confirmations
tedious. Keep the sample choice because a blank row can be a missed measurement.
Scope each override to its workbook and source row.

**Create project** combines input review and the first save so researchers
can see saved results as soon as the traces open. Suggest a new sibling of
the input folder. Show a short [import summary](../../docs/import.md#read-the-import-report)
with clock resets first because a reset can discard earlier samples.
Keep the full issue list available after reopening. Replace the session
only after the new project is saved. Keep single-file inspection and
incremental additions available without requiring a project up front.

**Readout selection belongs at import.** Show every source channel,
including one found only in a later recording. Choose the measured subset
once across files with compatible units. Keep the full source columns.
Save the checked rows in the order the researcher chooses. File order can
put the primary signal on the wrong axis. Start with ordering because it
also sets the default colors. Revisit independent colors if the lab needs
consistent channel colors across projects with different readout sets.
The [import guide](../../docs/import.md#choose-readouts) describes the choices.
Changing this set later would also affect settings, sample exclusions and
observation keys. Try reopening the files first. If people need to revise
the selection after curation, design explicit checks for those dependencies.
Toggling a feature column affects only the display.

**Save project** writes [protected raw files](architecture.md#projects-and-curation),
the source mapping, normalized samples, optional outlines, settings and
decisions into a folder the researcher chooses.
**Open project** reopens it even after the source files have moved.
[Add recording](../../docs/import.md#add-a-recording) uses the current
project's readout declarations. Reuse the saved source channel names.
Ask which mapping applies when recordings disagree. Check for missing channels before
calling `Draft.add_recording`. Warn about unused channels, identical files
and import issues before applying one edit. Matching a source channel
does not require the same ROI labels across recordings.

### Windows from protocol marks

The prototype initializes windows on import. Do that once in the library
for each new recording. A researcher can start measuring immediately
and trim, label or exclude windows after inspecting the protocol.
[Exact sample assignment](methods.md#sampling-interval-windows-and-segments)

Each interval starts included with an ID and an empty condition. A mark
can describe an observation within an exposure, so keep the original mark
and avoid interpreting its text as a condition. [Label windows beside
the trace](../../docs/import.md#when-to-enter-metadata) after checking
the actual protocol. This keeps the path to inspecting samples short.
For a known protocol a
script can supply the curated windows when starting or adding a recording.
Keep these decisions intact on reopening and re-import. A replacement
clock must support all saved bounds. If it ends too early, trim first.

Without interior marks, open one editable window for every source type.
This gives an immediate measurement and preserves a common unit of analysis.
Trimming inward frees samples for disjoint time ranges. Extending into a
neighbor [moves both edges together](../../docs/peaks.md#edit-a-window).
Keep samples unique across windows. Consider overlapping windows only
for a concrete question that needs the same samples twice, with a way
to identify that reuse in comparisons. For adjacent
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
| Project | Readout declarations with source channels, labels and units; settings for each readout; declared metadata fields | Import establishes the readouts. **Edit metadata** declares recording fields. **Settings** applies across recordings. |
| Biological unit and recording | A recording holds one acquisition, with its time axis, gaps and protocol marks. Metadata can link several recordings to one biological unit, such as one donor or one cell culture. | [Enter recording metadata](../../docs/import.md#enter-recording-metadata) for one or more recordings. Check missing values in the recording table. |
| Window | One interval of a recording, with its condition, inclusive bounds and notes | Edit the bounds once on the recording timeline. All ROIs share them. Show the commanded exposure and the trimmed interval together. |
| ROI and family | A recording contains several ROIs. A child ROI can have a named parent. The same ROI occurs in several windows. | Use the same ROI tree for every window. Show a child's parent and, optionally, its siblings. Count top-level and child ROIs separately. |
| Observation | A recording, window, ROI and readout identify one measurement. Inclusion of an ROI in a window covers every readout. | Show each readout's trace, events, segments and reasons for unavailable values. Keep sample exclusions visible for the readout they affect. |
| Export | The [saved project tables](architecture.md#exports), including the inventory of pending ROIs | Follow a count to **Features** and a row to **Traces**. A display filter leaves the project export complete. |

The commanded exposure is the interval in which the protocol applied the
window's condition. Windows and ROIs are two ways to select data within a
recording. Moving a window edge affects every ROI in that window. Excluding one
ROI in that window can leave its other windows and its siblings usable.

## Measuring many recordings

The [working inspector](desktop.md#working-now) covers the trace tasks
and recording metadata. [Diagnostics and Features](desktop.md#project-views)
let a researcher inspect saved level, variation and timing. A researcher can start
with one recording, revisit any decision or resume a saved project
without exporting.

1. **Check the inputs.** Start on a raw trace. Confirm the clock, source
   channels, units, gaps and protocol marks. For a project, check the
   recordings together. Enter metadata as it becomes available. Tabulate
   recordings, biological units, conditions and missing fields before
   measuring. Count repeated exposures separately from distinct units.
2. **Set the windows.** Keep the full protocol visible. Compare commanded
   exposures with the included samples. Trim once for all ROIs. Use
   a window note when useful. Follow one ROI across repeated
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

**Condition** on the trace suggests labels from across the project
and accepts a new label. A window's ID
keeps edits and results attached to the right interval when its condition
changes.

Both recording tables derive **Protocol** from the windows. A second
editable string could drift. [Group by Protocol](../../docs/import.md#compare-groups)
compares ordered tuples of conditions. Preserve repeats and blank positions.
The displayed arrows and exclusion annotations have no role in the key.
The protocol still happened.

The sequence describes the analyst's windows. One exposure can have several
windows and a mark can be an annotation. Verify these cases against recording
notes before treating the sequence as an experimental predictor. Missing
labels at the same positions do not establish identical exposures.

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

Dragging a boundary previews the bounds and native sample count.
On release, the inspector requests measurements for the edited window.
The [segment display](../../docs/peaks.md#check-an-interruption) then shows
which runs the detectors can use.

The proposed next check is duration support. A window edit changes which
periods the data can measure. Show whether the usable data last long
enough for a measurement beside the boundary grips.

Take a 1–10 min target and settings that require two cycles at the lower edge.
The slow end then needs 20 usable minutes. A window's reference segment is its
longest segment, and it supplies the window's spectrum. Trimming it from 22 to
18 min lowers its longest measurable period from 11 to 9 min.

The fast end of the target, 1 min, has its own sampling requirement. Let a
researcher keep the scientifically appropriate trim even when it costs
slow-period coverage. State what each count tests. A count of reference
segments lasting at least 20 min tests duration alone. Detector and sampling
rules can still leave a value unavailable.

| When | Proposed display |
| --- | --- |
| While dragging | Tentative bounds, the number of native samples, interruptions and the span of usable data for each readout. Label estimates as previews. A long gap can split one long window into two short segments. |
| On release | Updated totals for full, partial and unavailable period coverage. Recalculate the affected observations in the background with the same segment, gap, sampling and exclusion rules as the calculation. Show the difference from the saved project. |
| After calculation | Which features have values. Distinguish cycle amplitude, crossing intervals and enough adjacent intervals: a trace can supply an amplitude but too few intervals for a period. Keep excluded, pending, failed and measured-but-unsupported cases distinguishable. |

At project scale, show the denominator and the readout with each count. Offer
condition and biological-unit breakdowns when metadata exist. Selecting a
count opens its contributing windows, including those missing a measurement.

## Cohort results and models

A recording table answers what was acquired. The condition table counts
what happened. Keep both available before calculation. In the prototype,
different outcomes could use different observations from the same design.
Use that distinction to organize the [project views](desktop.md#project-views).

| Researcher's question | Where to look | What belongs there |
| --- | --- | --- |
| Which groups did I record? | **Cohort**, recordings | IDs and recording metadata, for example donor, batch and treatment group. Record one fact per field at the level where it varies. |
| Which conditions did they experience? | **Cohort**, counts | Compare conditions by recording field or protocol. Keep missing groups and excluded exposures visible. Inspect the recording and window IDs behind a count. |
| What did I measure? | **Features** | Inspect [related columns](../../docs/peaks.md#choose-a-bundle) with units and separate availability counts. |
| Which data can support this comparison? | **Diagnostics** | For one feature, readout and ROI level, compare planned observations with availability and support. Count distinct and paired ROIs or biological units. Follow a count to its rows. |
| How do observations vary across conditions? | [**By condition**](../../docs/peaks.md#compare-observations-by-condition) | Plot each ROI and window. Highlight repeats from the same ROI. Count contributing IDs separately. Keep each missing observation selectable. |
| Do two measures agree in each window? | [**Relationship**](../../docs/peaks.md#compare-two-features) | Compare two features on the same row. Check the samples and processing behind matches, mismatches and one-sided values. |
| Why is a value suspect or missing? | **Traces** and the affected feature row | Show gaps, exclusions, processing, support and calculation failures where the decision can change. |

An experimental parameter that stays constant across a recording can be
a recording field, for example `temperature_C`. A solution that changes
during recording belongs to the window. Keep simultaneous interventions
separate when defining future window fields. A control group is a level
of a factor. A baseline fit is a processing choice. Avoid encoding all
three in a single condition name.

For example, one donor supplies two recordings. Each has two top-level
ROIs and a **Low → High → Low** sequence. For one readout that gives
12 planned observations, four recording-specific ROIs, six shared
recording windows and one known donor. A missing value for the first
**High** ROI leaves three paired ROIs for a comparison between the first
two windows. The design counts still include both **High** windows.

For a later mixed-effects analysis, choose a feature such as amplitude
as the response. Condition and treatment could be predictors. Retain
donor and recording IDs and use (recording, ROI) and (recording, window)
as separate keys. The same ROI recurs across windows and several ROIs
share a window. Reusing `R1` in another recording creates a different
ROI. Preserve exposure order before filtering. Check which combinations
occur and whether condition can be separated from order or batch.
An ID count alone cannot identify the experimental unit or establish
independent replication.

Choose fixed effects, random effects and contrasts for a specific question.
A field has no permanent model role. Try reading an existing fit from a
downstream script when a researcher needs it. Let the researcher choose
the response and contrast to inspect. Show the estimate, units, interval
and warnings. Keep the formula, weighting, code identity, source revision
and contributing or omitted observations with the fit. A different revision
needs an explicit indication that the fit describes earlier data.

One row of estimates can describe many observations. Keep that result
separate from [selected features](feature-scope.md#what-should-a-selection-change).
Use the fitted rows to highlight contributors. Sorting or filtering the
display cannot change the fit. [Scope](decisions.md#questions-with-a-later-trigger)

### Entering recording metadata

Use one grid for editing a set of recordings. Keep the recording ID visible
and make only its metadata editable. A separate form per recording keeps
the trace visible but makes differences between neighbors hard to check.
Editing the overview directly competes with opening a trace and mixes
counts with inputs. Use the [editing dialog](../../docs/import.md#enter-recording-metadata). Test whether
switching between the dialog and traces costs more than it saves.

Offer values already used in the same field as soon as one exists.
Use a case-insensitive prefix to find candidates. Require a choice to
replace text. Preserve exact IDs, including case and leading zeros. Do
not suggest values from another field, prefill the next row or combine
near matches. Reusing a misspelling can spread it. Try a distinct-value
review before imposing a fixed list.

Keep metadata as text while the main task is comparing exact values.
Before a numeric summary, unit conversion or model import needs typed
fields, test a small column dictionary with an identifier, a category
and a measured number with units. For example, keep `001` distinct
from `1` for donor IDs and validate the unit of a temperature. Let the
researcher declare each kind. Carry definitions into the export dictionary
alongside the exact source values. Keep fixed and random effects with the
model formula. A numeric code alone cannot distinguish these cases.

Distinguish hiding a column locally from removing a field and its data
across the project. Make removal explicit, reviewable and undoable.
Blank values allow work to resume later. Never infer metadata or a
biological unit from filenames.

### Evidence for these choices

A targeted web search in December 2026 covered experimental units,
crossed and nested effects, spreadsheet consistency and validation,
and autocomplete selection and timing. The following sources inform
the design. None establishes a best threshold for this desktop.

- [Lazic, Clarke-Williams and Munafò, PLOS Biology (2018)](https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.2005282).
  The published text on units distinguishes what is studied, assigned
  and measured. Use that distinction when labelling counts.
- [Schielzeth and Nakagawa, Methods in Ecology and Evolution (2013)](https://doi.org/10.1111/j.2041-210x.2012.00251.x).
  The sections on design and coding distinguish nesting and crossing
  from how effects are fitted. Preserve IDs before choosing the model.
- Broman's spreadsheet guidance on [consistent codes](https://kbroman.org/dataorg/pages/consistency.html)
  and [column validation](https://kbroman.org/dataorg/pages/validation.html)
  suggests checking values within a field. These pages offer practice
  advice. They do not compare user interfaces.
- [W3C combobox pattern](https://www.w3.org/WAI/ARIA/apg/patterns/combobox/).
  Adapt the documented manual selection and Escape behavior to Qt.
- [Quinn and Zhai, CHI (2016)](https://research.google/pubs/a-costbenefit-study-of-text-entry-suggestion-interaction/),
  [DOI](https://doi.org/10.1145/2858036.2858305). The abstract reports
  fewer keyboard actions but slower average entry with more assertive
  suggestions in mobile transcription. Test corrections and completion
  time on recording metadata before claiming a benefit.
- [Chen, Hellerstein and Parikh, UIST (2010)](https://doi.org/10.1145/1866029.1866068).
  The [study of six clerks](https://research.represent.org/publications/papers/uist10-adaptive_entry.pdf#page=7)
  compared adaptive feedback on several kinds of fields. The accuracy
  improvements on radio buttons did not generalize reliably to autocomplete
  (Table 4). Keep alphabetical suggestions and test before ranking them.
