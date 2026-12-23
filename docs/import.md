# Open a recording

Choose the **File** command that matches how you stored the recordings.

| What you have | Command |
| --- | --- |
| One Excel file or CSV | **Open recording…** (Ctrl+O on Windows) |
| Several Excel workbooks together | [**New project…**](#start-a-project-from-excel-workbooks) |
| A separate folder for each acquisition, with optional region outlines | [**New project from acquisition folders…**](#open-metafluor-recording-folders) |
| A saved OscarKit folder containing `project.toml` | **Open project…** |

If several sheets match, choose the one with the recording times and
signal values. OscarKit reads the source file. An export goes into a new
folder you choose.

**Open recording…** uses the filename without its extension as the recording ID.
It removes trailing spaces and periods from this ID so the project can
use it as a folder name. The project keeps the original source filename.

## Start a project from Excel workbooks

1. Choose **File → New project…**. Select the folder containing your `.xls` or `.xlsx` files.
2. Check the workbooks to open. For a small subset, choose **Clear all** first.
   Each checked file becomes one recording. The list shows its recording ID.
   OscarKit reads the region of interest (ROI) labels and available locations from the workbook.
3. Choose **OK**. Check any [uncertain rows](#keep-the-protocol-marks-you-made-during-acquisition) together, then [choose the readouts](#choose-readouts).
4. In **Create project**, check the source files and [import summary](#read-the-import-report).
   OscarKit suggests a new folder beside the input folder. Choose **Change folder…** to name a different destination.
5. Choose **Create project**. Check the recordings on **Traces**.
   **Features** and **Diagnostics** are now available. Use **Open project…** to resume from the new folder.

The list covers only the selected folder. OscarKit skips Excel lock files whose names start with `~$`.
Cancelling a choice leaves the previous session open.

Under **Recordings**, hover over a row to check the recording ID and source filename.
When the ID matches the filename stem, the list numbers the files in project order.
Use the recording ID to match exports. The row number can change between projects.
When the ID differs from the stem, it appears before the filename.

The button at the bottom right shows **Saved** after project creation.
If you started with **Open recording…**, choose **Save project…** there to see **Features** and **Diagnostics**.
After an edit, choose the highlighted **Save changes** to review changes across all recordings.
Choose **Save** to confirm. The button reads **Saved** when the draft matches the saved project.

### Read the import report

Check the summary for [clock resets](#clock-resets) before creating the project. A reset leaves out earlier samples.
Choose **Import report…** for details. Later, choose **File → Import report…** and select a recording.
Check the sheet, protocol marks, row choices and worksheet addresses against the source.
**Issue report unavailable** means the recording has no saved issue list.
You can still check its marks and any clock reset.

The project keeps [read-only copies](getting-started.md#save-a-cohort-and-protect-the-original-files) of the inputs.
Re-importing a recording replaces its report when you save the changes.

### When to enter metadata

Start by exploring **Traces**. Keep your acquisition notes nearby.

| When | What to check |
| --- | --- |
| After checking each trace against the protocol | Select each window on **Traces**. Enter **Condition** and press Enter. Check the sequence on **Cohort**. **Unlabelled** means the condition is blank. |
| Before comparing regions | [Check ROI parents](#check-roi-parents). Resolve small ROIs that are missing from the feature table. |
| Before grouping recordings | [Enter recording metadata](#enter-recording-metadata) such as donor ID and treatment. A dash in the recording table marks a missing value. |
| Before interpreting saved features | Choose **Save changes**. [Check the cohort](#check-a-cohort) for repeated conditions, missing IDs and exclusions. |

### Choose readouts

**Choose readouts** opens when the source files offer several channels.
It also works for a single workbook. With one channel, the inspector opens it directly.

1. Check the source channels you want to measure across the recordings.
   The **Recordings** count shows how many files contain each channel.
   Hover over a disabled channel's count to see which files lack it or whether units disagree.
2. Select a row. Choose **Move up** or **Move down** to set the plot order.
   Only checked rows count toward this order.
3. For two traces on one plot, select exactly two channels.
   Check the left and right readout names below the table.
   The first checked readout uses the blue left axis. The second uses the red right axis.
4. Choose **OK**, then **Overlay** above the traces.
   Match each trace to its axis by color. Check the units.
   An unknown unit means the source did not specify one.

The project keeps all source channels. Only selected readouts appear in the measurements and feature export.
Reopening a saved project restores the selection and order.
To choose different channels or change their order, start a new project from the workbooks.

## Open MetaFluor recording folders

Use **File → New project from acquisition folders…** to start a project with one or more
recordings. Use the acquisition folders directly or copy the files you need
into a separate folder for each recording. Keep each summary workbook
with the matching ROI file, if available.
OscarKit reads the signals from Excel. You can leave the image files behind.

```text
Experiment/
    Run-A/
        Sheet1.xlsx
        Outlines.RGN
    Run-B/
        Sheet1.xlsx
        Outlines.RGN
```

1. Select **Experiment** to see both recordings. Select **Run-A** to open just that recording.
   OscarKit checks the selected folder and its immediate subfolders.
2. Check one row per recording. Clear any folders you want to skip.
   The folder names become the recording IDs. Choose workbooks that share the channels you want to measure.
3. In each row, check the `.xls` or `.xlsx` workbook and the `.RGN` file.
   Confirm that both files came from the same acquisition. Identical ROI files appear once.
   Choose **Workbook only** to skip the outlines.
4. Choose **OK**. Resolve any [uncertain rows](#keep-the-protocol-marks-you-made-during-acquisition) and [choose the readouts](#choose-readouts).
5. Check the destination and [import summary](#read-the-import-report). Choose **Create project**.
   Check the [map](#locate-an-roi) for each recording.

## Add a recording

1. With a recording or project open, choose **File → Add recording…**.
   Select an Excel file or CSV. Use **Re-import source…** to replace an existing source.
2. Check that the file supplies each project readout's channel.
   Check any renamed channels. Choose the matching channel if earlier recordings disagree.
   OscarKit reports extra channels and warns if the project already contains an identical file.
   Extra channels keep their samples and have no measurements.
3. Confirm a unique recording ID. Change it if another acquisition has the same filename.
   The explorer selects the new recording. Check its windows and add any [ROI outlines](#locate-an-roi).
   Its metadata starts blank.
   If you started with one file, the **Traces** and **Cohort** tabs now appear.
   **Measurement settings…** moves beside them.
4. Use **Undo** to remove the addition or **Save project** to keep it.
   The project uses the same settings for the added recording.

## Check a cohort

Open a saved project or several recordings. Select **Cohort** beside
**Traces**. Each row shows one recording, including any unsaved edits.
Use **Columns** to hide or show counts and metadata while you work.

1. Compare **Marks** with **Windows**. A recording without marks starts
   with one window. Check the counts of top-level and child ROIs separately.
   [Check parent links](#check-roi-parents) before comparing recordings that include subregions.
2. Read **Protocol**. OscarKit builds this sequence from the window conditions in time order.
   **Unlabelled** means the window has no condition.
   Hover over the sequence for window IDs and exclusion reasons.
   Edit **Condition** on **Traces** to change a label.
3. Check the recording metadata. A dash (—) marks a missing value.
   If the project has metadata fields, choose the field that identifies
   each **Biological unit**, such as a donor ID. Skip this step if no field
   identifies a unit.
4. Select a recording and choose **Show traces**. The explorer and both
   tabs share the selection. Return to **Cohort** after a window edit to
   check the new sequence.

**By condition** counts all windows, including excluded windows and
recordings. For example, **Low → High → Low** adds two **Low** windows and
one recording to the **Low** row. Two recordings from the same donor
contribute one known unit when you choose the donor field.
**Missing IDs** counts recordings without a value in that field.
OscarKit leaves them out of the unit count.

### Compare groups

1. Choose **Group by** and select a recording field such as treatment or batch.
   Each column shows one value of that field. **Missing** collects recordings without a value.
   Choose **Protocol** to compare sequences instead.
2. Set **Count** to **Recordings** or **Windows**.
   Choose a **Biological unit** field to make **Known units** available.
3. Select a count. Check the totals below the table.
   Choose **Show windows…** for the recording and window IDs behind it.
   Choose **?** beside the controls for help with the counts.
4. Choose **No grouping** to see all counts side by side again.

| In the matrix | Meaning |
| --- | --- |
| Dash (—) | No window has this condition in this group. |
| **0** under **Known units** | Windows exist here. Every contributing recording lacks a unit ID. |
| **All groups** | OscarKit counts each distinct recording and each known unit once per condition across groups. A donor in both groups contributes just once to the total. |

The counts describe the design, including exclusions. Save the project.
Use [**Diagnostics**](peaks.md#check-a-saved-feature) to check which observations supply each measurement.
Opening another project resets the visible columns, grouping and unit choice.

**Protocol** keeps repeated and excluded windows in their original positions.
Excluding a window leaves the recording in the same group.
Check each sequence against your recording notes before using it as a grouping variable.
For example, two windows can cover one solution exposure.

To reconstruct the sequence for analysis, use the project export's `inventory.csv`.
Keep one row per `recording_id` and `window_id` before filtering exclusions.
Order those rows by `window_start_s` within each recording. Read `condition` in that order.

## Enter recording metadata

Use one column for each fact that applies to a whole recording. For example,
two recordings can share a donor ID and have different treatment groups.
Use the [window condition](peaks.md#edit-a-window) for a solution that changes during acquisition.

1. Choose **Cohort → Edit metadata…** or **Edit → Recording metadata…**.
   Check the recording IDs and the read-only **Protocol** column.
   You can start with a single file.
2. Type a new column name such as `donor_id` or `treatment`. Use letters,
   numbers and underscores. Start with a letter or underscore. Choose **Add column**.
3. Select a cell and type its value. OscarKit suggests entries from other
   recordings in the same column. Click a suggestion or press Down and Enter.
   Press Escape to close the list and keep your text.
4. Press Tab to move to the next editable cell. Leave unknown values blank.
   Double-click a cell to edit or clear its text. OscarKit keeps text such as
   `001`. Enter IDs consistently. For example, `A` and `a` count as different IDs.
5. Choose **Apply to draft**. Check the columns and counts on **Cohort**.
   **Undo** reverses the whole edit. **Save project** lists the fields and
   changed values before writing them.

**Columns** hides a column on this screen. **Remove column…** in the
editor deletes that field and its values for every recording after you
confirm and apply. **Cancel** discards all edits in the dialog.
A project export includes every saved metadata field, including hidden columns.

## Choose the ROI and signal

You can use a table from another acquisition program. It needs a time
column and at least one measured signal on the same clock. Check the
time unit in your recording notes. Column headings are optional.

**Map recording columns** accepts one ratio column per ROI.
For other signals, use the [Python mapping](#optional-python-import).

| What you see in the file | What to do in the inspector |
| --- | --- |
| Original MetaFluor `.xls` with acquisition information above the table | Open it directly. Choose the ROI under **ROIs**. For a heading such as `R2 R1`, the first label identifies ROI 2 and the second is the instrument's ratio channel. Select **R2** and look for the **R1** plot. |
| Edited `.xlsx` with a time heading and surviving ROI headings | Open it directly. The reader uses the saved ratio values. If the only signal heading is `Ratio`, the inspector gives it the local ROI name `R1`. Use your recording notes to identify the original ROI. |
| Excel with unrecognized headings or no headings, or a CSV | In **Map recording columns**, enter the time column, its recorded unit and the column for each ROI's ratio. Tick **First row contains column labels** only if the first row holds headings. |

For example, suppose column A holds times in minutes and column B holds the
ratio for ROI 4. Choose time column **1**, unit **min**, and enter
`R4=2` for the ratio. If row 1 starts with a time and a ratio, leave the
heading box clear. That row is your first sample. Use the unit from the
acquisition settings or recording notes. The inspector starts in the file's time unit.
Use **View → Time unit** to change the axis, window fields and event labels.
Exported times use seconds.

If **Map recording columns** opens again, check the sheet name and columns.
Column A is 1, B is 2 and C is 3. Check whether the first row contains labels.

If **Sampling interval** opens, no single step between samples is the most
common one. Enter the interval from your acquisition settings, in seconds.

## Locate an ROI

**Recordings** shows the recording name even when you open one file.
Select a region under **ROIs**. If the workbook contains matching ROI
boxes, look below the tree for **ROI map**. Click a shape to select
its ROI. If shapes overlap, choose the ROI from the list that opens.
Press Esc to keep the current selection. The selected shape has
a gold outline and a stronger fill. Hover over the map to check the
top-left location and size in pixels.

The map fits the available boxes. The top of the map corresponds to the
top of the image. A dashed outline identifies the selected ROI's assigned
parent. Overlap alone cannot identify a parent.

| Map label | What it means |
| --- | --- |
| **Recorded** | The shapes follow the vertices in the matching MetaFluor `.RGN` file. |
| **Approximate** | The map estimates each shape with an ellipse inside its workbook box. Freehand shapes can differ considerably. |
| **No box for** | The selected ROI lacks a unique match. You can still measure the trace. |

If no ROI has a matching box, the lists use the space.
OscarKit leaves out shapes without a measured signal.

### Check ROI parents

Check small regions of interest (ROIs) before comparing **Top-level ROIs**.
Use your acquisition notes or the original image to check which regions belong together.

OscarKit holds small unassigned ROIs out of feature tables and diagnostic counts while you check their parents.
You can still inspect their traces. Check every recording, including those without a warning.

**Find an ROI missing from the table**

1. In **Features** or **Diagnostics**, look for the parent review message above the results.
   If several ROIs need review, select one from the list.
2. Choose **Review ROI**. OscarKit opens **Traces** at the pending ROI.
   Look for **check parent** in the tree. Hover over the ROI to see the reason.
3. Choose **Review ROI parent…**. Check the recording and the map against your notes.
   Select a parent if you can verify the link.
   If the parent is ambiguous, select **Exclude ROI · ambiguous parent**.
   Choose **OK**. The decision applies to every window and readout in this recording.
4. Save the project. Check the linked ROI under **Child ROIs** or the exclusion reason in the export.
   **Edit → Undo** reverses the decision.

You can leave **Pending · no features** selected until you have more information.
The ROI stays out of feature tables. You cannot export that measurement from a single open file.
**Cohort** still counts this ROI among the top-level ROIs because it has no parent.

**Check many subregions together**

1. Choose **Edit → Assign subregions…**. You can do this even without a size warning.
   OscarKit checks included recordings in the project. Existing links stay in place.
2. Check the rows at the top first. **No clear overlap** means OscarKit cannot suggest a parent by overlap.
   Choices marked **manual** have no overlap recommendation.
   For **Check outer ROI first**, resolve the larger ROI before choosing it as a parent.
   Choose a parent only when you can identify it. Check missing or unusable shapes separately.
3. Check the suggested links. The first percentage shows how much of the child overlaps the parent.
   The second shows how much of the parent overlaps the child.
   An ellipse estimates the shape from the workbook. An outline uses the recorded vertices.
4. To skip a suggestion, select **Pending · no features** or **Keep top-level**, whichever appears.
   Apply the links and check the map. New links can flag other small ROIs for review.
   **Edit → Undo** reverses the whole batch. Save the changes after checking both levels.

OscarKit shows overlap percentages for larger shapes that cover at least half the smaller shape.
Several possible parents or uncertain overlap leave the choice open.
Use the individual editor to choose a parent outside the list.

**Assign or correct one parent**

1. Select a subregion in the tree or on the map.
2. Choose **Edit → ROI parent…**.
   Check the recording and selected ROI at the top.
   **Enclosing box** means the larger workbook box surrounds the selected box.
   The actual outlines can differ.
3. Select the parent and choose **OK**. Expand the parent to find the child.
   This link applies to every window in the recording.
   To correct a link, choose another parent or **No parent · top level**.
   **Edit → Undo** reverses one change.
4. Save the project. In **Features** or **Diagnostics**, switch between **Top-level ROIs** and **Child ROIs**.
   The choice appears once a saved ROI has a parent.

**How OscarKit flags small ROIs**

The size check uses box areas in square pixels within one recording.
It applies to included ROIs that have neither a parent nor children. Either rule prompts review, even without overlap.

- The box covers at most one quarter of the largest top-level box area.
- The box is no larger than a linked child's box and smaller than every matched top-level parent's box.

These provisional rules can flag a small independent ROI. Missing boxes or similar sizes can hide a real subregion.
OscarKit checks the current boxes and links each time you open a project.

The project export includes both levels. Read `parent_id` in `inventory.csv`.
A blank means no assigned parent. Check `parent_review` for a pending decision.
Rows with a pending decision have `included=false` and no matching feature row.
An explicit exclusion keeps a feature row with its reason and blank measurements.
Match the tables on `recording_id`, `window_id`, `roi_id` and `readout_key` together.

### Change the outlines for one recording

Select the recording. Choose **File → Attach ROI outlines…** and select
its `.RGN` file. Look for **Recorded** above the map. Hover over the map
to check the filename. Choose **File → Remove ROI outlines** to return to
the estimates. You can undo either change.

OscarKit reads text region files with explicit vertices for supported shapes.
It checks the ROI number, location and size against each matched workbook box.
A mismatch stops the import. Check the file pair or use **Workbook only**.
If **Attach ROI outlines…** is unavailable, check that the original ROI
headings and locations are present. Re-importing a workbook also checks
any attached outlines. Remove them first if the replacement needs different outlines.

**Save project** keeps the outlines so you can reopen the map without the original files.
Changing the outlines affects which shapes you can select. Measurements use the same
recorded signals.

## Keep the protocol marks you made during acquisition

A protocol mark records something you annotated during acquisition, such as a
solution change. A row with a time and an empty signal cell can also mean
a missed measurement. In an original export, a lone number may be a mark
label or the only measured value in that row.

If **Resolve source rows** opens, compare the listed rows with your
worksheet and recording notes. Folder import lists uncertain rows from all selected workbooks together.

1. Leave **Default for listed rows** at **Protocol mark** if the rows are annotations.
   Choose **Sample** if most rows are measurements.
2. Check **Use row as**. Entries starting with **Default** follow the
   choice above the table. An individual exception applies only to that row in that workbook.
3. Choose **OK**. Check the dashed lines against your acquisition notes.

| Choice | What the inspector keeps |
| --- | --- |
| **Protocol mark** | A dashed line at the source time. A separate measurement at that time keeps its own row. |
| **Sample** | The time and any measured values on the row. Blank values stay missing and can interrupt the trace. |

For example, choose **Protocol mark** as the default if most time-only rows
record solution changes. Set a missed measurement to **Sample** in its own row.

After opening, check the ROI, readout labels, the number of **Protocol marks**
in the status bar, and the positions of the dashed lines. The horizontal
axis uses the recording clock. Its first sample can be later than zero.
If a colleague reordered an unlabeled sheet, check the column assignments
again. Column 2 always means the second column in the file you opened.

## Check the initial windows

OscarKit creates windows as soon as it reads a recording. Check that the
marks correspond to changes in your protocol.

- With no interior marks, **W1** covers the recording.
- Each distinct interior mark starts the next window. A sample exactly
  on the mark belongs to that window.
- A mark at the first or last sample leaves the recording intact at that end.
  Two marks with no samples between them stay visible. The empty interval
  contributes no measurement.

For example, consider samples at 0, 30, 60 and 90 seconds. With a mark at
60 seconds, **W1** holds the first two samples. **W2** holds the last two.
A project needs at least two distinct sample times per recording.

Choose **Fit all** to see the entire trace. Use **Start** and **End** to
[trim a window](peaks.md#edit-a-window). Choose **Inclusion and notes → Window** to
[exclude all ROIs in that window](peaks.md#exclude-or-restore-measurements).
**Save project** keeps your edits. Reopening the project restores those windows.

## Optional Python import

With the `excel` or `gui` extra installed, inspect the signals and protocol
marks from an original recording. Each source row number refers to the
worksheet you opened.

```python
from oscarkit import read_workbook

rec = read_workbook("example.xls", recording_id="trial").recording
print([(c.roi_id, c.channel, c.label) for c in rec.columns])
print([(m.source_row, m.time_s, m.label) for m in rec.marks])
```

Pass `sheet="Data"` if several sheets match. This mapping reads the two
columns in the headerless example above.

```python
from oscarkit.io import ColumnMapping

mapping = ColumnMapping(
    header=False, time_column=1, time_unit="min",
    channels={"ratio": {"R4": 2}}, units={"ratio": "ratio"},
    time_only="mark",
)
rec = read_workbook("edited.xlsx", mapping, recording_id="trial").recording
values = rec.channel_values("ratio", "R4")
elapsed_s = rec.timebase.time_s - rec.timebase.elapsed_zero_s
```

With headings, set `header=True`. Replace each column number with its
unique heading if you prefer. For example, use `time_column="Seconds"`
and `time_unit="s"` for a column called **Seconds**. For several channels,
give each channel its own ROI columns and unit in `channels` and `units`.

Use `time_only="mark"` when you know that time-only rows are annotations.
For an original file with numeric mark labels, import `LayoutOptions` from
`oscarkit` and pass `LayoutOptions(numeric_marker="mark", row_roles={18: "sample"})`
if row 18 is an exception. `AmbiguousRowsError.candidates` gives the
unresolved source rows and cells. For CSV, import `read_csv` from `oscarkit`
and pass the same column mapping. It also accepts `delimiter`, `decimal`
and `encoding`.

OscarKit takes the sampling interval from the most common step between
samples. If no single step is most common, the recording does not open until
you declare the interval: pass `sampling_interval_s` to either reader, in
seconds.

### Locate an ROI from Python

Use the recording from the original workbook.
`resolve_roi_bounds` returns a tuple of `RoiBounds` in signal order.
Each item identifies the project ROI and the original source ROI.
An empty tuple means no measured ROI has a matching box.

```python
from oscarkit import read_workbook, resolve_roi_bounds

rec = read_workbook("example.xls", recording_id="trial").recording
for box in resolve_roi_bounds(rec):
    print(box.roi_id, box.source_roi_id, box.x_px, box.y_px, box.width_px, box.height_px)
```

Use `read_roi_outlines` to read a matching region file into `RoiOutlines`.
Each `RoiOutline` holds one source ROI number and its pixel coordinates.
Supply `image_size_px=(width, height)` only if you know the image dimensions in pixels.

```python
from oscarkit import Draft, read_roi_outlines

outlines = read_roi_outlines("Outlines.RGN")
draft = Draft.start(rec).set_roi_outlines(outlines)
for box in resolve_roi_bounds(draft.recording):
    print(box.roi_id, box.vertices_px)
```

An empty `vertices_px` means the box has no recorded outline.
Use `draft.set_roi_outlines(None)` to return a draft with workbook boxes alone.
To start a project with several recordings, use
`Draft.start(rec, additional_recordings=(second, third))` with distinct
recording IDs and shared channels.

### Assign ROI parents from Python

Use `draft.set_roi_parents` to apply reviewed links across recordings in one edit.
Give each recording ID, then each child ID and its parent ID.

```python
draft = draft.set_roi_parents({"Run-A": {"R3": "R1", "R4": "R1"}, "Run-B": {"R3": "R2"}})
```

Use `None` to clear a link. Omit an ROI to keep its parent.
OscarKit rejects the whole edit if any link would form a cycle or refer to an unknown ROI.

`draft.current.pending_roi_parents` maps the selected recording's flagged ROI IDs to the reasons for review.
`draft.planned()` skips those ROIs for every window and readout.
Use `draft.planned(include_pending=True)` for the full inventory.
An individual `draft.measure(...)` call remains available for trace inspection.

### Edit recording metadata from Python

Use `Draft.edit_metadata` for one or more recordings. Supply the recording
IDs and the fields you want to change. For example, add a column to the
project and set the value for the selected recording.

```python
draft = draft.edit_metadata(
    {draft.recording.recording_id: {"donor_id": "001"}},
    add_fields=("donor_id",),
)
```

An empty string clears one value. Omit a field to keep its value.
Use `draft.edit_metadata(remove_fields=("donor_id",))` to remove the
field and all its values. The saved export uses the heading `metadata.donor_id`.

### Inspect the inputs and pending edits from Python

`rec.raw_filenames` lists the original files available to save.
`rec.import_issues` gives the reader's findings, including worksheet addresses where available.
An empty tuple means the reader reported no issues. `None` means no report is available.
Use the original reader result to inspect the contents of nonnumeric cells.
`draft.pending_changes()` returns one `PendingChange` per changed field since
the last save or the start of the draft. An empty tuple means no pending edits.

```python
from oscarkit import Project

print(draft.recording.raw_filenames)
for change in draft.pending_changes():
    print(change.recording_id, change.scope, change.field, change.before, change.after)
```

Use `Project.create(path, draft)` for a new project. Use
`draft = project.save(draft)` to save later edits. A project export omits
the original files even when `include_samples=True` includes the normalized samples.

## Clock resets

If the acquisition clock was reset during the recording, the time column falls
back to near zero. OscarKit keeps the rows from the last reset on and reports
the reset. A reset must return to within 1.5 typical steps of zero. Any other
fall in the time column stops the import and names the row. The text of a mark,
such as "No clock reset", never resets the clock.

## One unit for each readout

Every recording in a project uses the same unit for each readout. OscarKit
refuses a recording whose unit for that readout's channel differs, such as µM
where the project uses nM. It converts no units. A column without a stated
unit is accepted.
