# Open a recording

Choose **File → Open recording…** (Ctrl+O on Windows) and select your Excel
file or CSV. **Open project…** selects a saved project folder.
If several sheets match, choose the one with the recording times and
signal values. OscarKit reads the source file. An export goes into a new
folder you choose.

The inspector uses the filename without its extension as the recording ID.
It removes trailing spaces and periods from this ID so the project can
use it as a folder name. The project keeps the original source filename.

## Choose the ROI and signal

You can use a table from another acquisition program. It needs a time
column and at least one measured signal on the same clock. Check the
time unit in your recording notes. Column headings are optional.

**Map recording columns** accepts one ratio column per region of interest
(ROI). For other signals, use the [Python mapping](#optional-python-import).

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
Press Esc to keep the current selection. The selected ellipse has
a heavier outline and a stronger fill. Hover over the map to check the
top-left location and size in pixels.

The map fits the available boxes. The top of the map corresponds to the
top of the image. The ellipses are estimates. Your original outlines can
differ, especially if you drew them freehand. A dashed ellipse identifies
the selected ROI's assigned parent. Overlap alone cannot identify a parent.

**No box for** means the selected ROI lacks a unique match. If no ROI
matches, the lists use the space. You can still measure the traces.
**Save project** keeps the information needed to redraw the map.

## Keep the protocol marks you made during acquisition

A protocol mark records something you annotated during acquisition, such as a
solution change. A row with a time and an empty signal cell can also mean
a missed measurement. In an original export, a lone number may be a mark
label or the only measured value in that row.

If **Resolve source rows** opens, compare the listed rows with your
worksheet and recording notes.

1. Set **Default for listed rows** to the choice that fits most rows.
2. Check **Use row as**. Entries starting with **Default** follow the
   choice above the table. Change individual rows as needed.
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

Choose **Fit all** to see the entire trace. Use **Edit window…** to
[trim a window](peaks.md#edit-a-window). Choose **Exclude window…** to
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
