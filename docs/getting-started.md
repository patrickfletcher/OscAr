# Inspect your first recording

In the practice recording, one region of interest (ROI) produces a pulse every
two minutes. A second ROI drifts without a repeating pulse. Use the inspector
to find one peak, then check its time against the exported Excel-readable table.

For a folder of Excel files, [start a project from the workbooks](import.md#start-a-project-from-excel-workbooks).
Explore the traces first. Then [add conditions and recording metadata](import.md#when-to-enter-metadata) before comparing groups.

## Find the peak on the trace

1. Open the inspector. If you have the local package file, follow the
   [installation guide](install.md).
2. Choose **Open example…** and select a folder where you can save files.
   OscarKit creates a new `oscarkit-example` folder there and opens
   `recording.xlsx`. Keep the example folder for this exercise.
3. Choose **View → Time unit → s**. The axis changes from minutes to seconds.
4. Select **W2** under **Windows** and **R1** under **ROIs**.
   Look for **ratio** below the plots. Leave the baseline at **None**.
5. Choose **Point types…**. Check **Upward crossings** and **Downward crossings**.
   Choose **Close**.
6. In the lower plot, hover over the maximum at **315 s**.
   Check for **Sample 20** and a ratio of 7. The detector confirms
   the maximum at **345 s**, after the signal has fallen.

![Hovering over the maximum at 315 s in W2 outlines its triangle.](images/inspector-peak.png)

The dashed line marks the start of **W2** at 195 s. OscarKit measures
each window separately. The maximum on that line lacks the start of its rise
in **W2**, so the detector marks it as censored.

The circles and squares on the slopes mark the upward and downward crossings
halfway up each pulse. The summary for **W2** shows **2 complete cycles**
and a **120 s crossing interval**.

Select **R2**. You can still see the recorded drift. With the
example settings its range is too small to count a cycle. The summary
shows zero complete cycles and unavailable timing.

## Find the same peak in Excel

1. Select **R1** again. Choose **File → Export result…** and select a
   destination folder. The status bar shows the new `export-…` folder.
2. Open `events.csv` from that folder in Excel or another spreadsheet
   program. The practice files hold no text that starts with `=`, `+`, `-` or `@`.
   For your own recordings, read [the tables](peaks.md#read-the-tables) first.
   Find the peak detector row with `kind` equal to `maximum`
   and `time_s` equal to 315. Check that `window_id` is `W2`.
3. Compare `value` (7) and `confirmed_s` (345) with the screen.
   `source_row` is 23 in the example worksheet. `sample_index` is 20
   because sample numbering starts at zero and skips the heading and the protocol mark.
4. Open `features.csv`. This export summarizes one window, ROI and readout.
   Columns from the peak detector start with `peak_`. The row gives
   `peak_n_cycles` as 2 and `peak_crossing_to_crossing_mean_s` as 120.
   `data_dictionary.csv` defines every column. Keep `manifest.json` with the
   tables. It records the input file, column choices, units and measurement
   settings.

To repeat the exercise on a file you collected, follow [Open a recording](import.md).
For help with a blank interval or the two time columns, see [Understand the peak measurements](peaks.md).

## Save and reopen your edits

Keep the practice recording open. Check the [initial windows](import.md#check-the-initial-windows) before you trim them.

1. Choose **W1**. It spans 15 to 180 seconds.
2. Check **W2**. It spans 195 to 555 seconds. The sample at
   195 seconds belongs to **W2**.
3. Select **W1**. Set **Start** to 30 seconds and **End** to 165 seconds.
   Press Enter after each time. The summary shows 10 samples.
4. Select **R2** and choose **Inclusion and notes → ROI in this window**.
   Clear **Include in measurements**. Enter a practice
   reason, such as “Movement in the first window.” Choose **OK**.
5. Choose **Edit → Undo** to include **R2** again. Choose **Edit → Redo**
   to reapply the exclusion. The summary shows **Excluded** and your reason.
6. Choose **File → Save project**. Enter a new folder name, such as
   `practice-project`.
7. Check **Before** and **After** for the window bounds and the exclusion.
   Choose **Save**. Close the inspector after the status bar confirms the save.
8. Start the inspector again. Choose **Open project…** and select the
   `practice-project` folder.

| Select | Check |
| --- | --- |
| **W1**, **R1** | The window shows 30 to 165 seconds. Hover over the maximum at 75 s. Check for sample 4, a ratio of 7 and confirmation at 105 s. |
| **W1**, **R2** | The summary shows **Excluded** and your reason. The ROI has no events or measured features in this window. |
| **W2**, **R2** | The trace shows the drift. The summary shows zero complete cycles and unavailable timing. |

To restore **R2** in **W1**, select both.
Choose **Inclusion and notes → ROI in this window**.
Check **Include in measurements** and choose **OK**.
The summary returns to zero complete cycles. Choose **Save project** to
keep the change. See [Exclude or restore measurements](peaks.md#exclude-or-restore-measurements)
for exclusions that affect a whole window.

## Save a cohort and protect the original files

**File → Save project** saves changes across all recordings together.
The review lists the recording, scope, field and values before and after each change.
Settings marked **All** apply across recordings. A blank cell means no value.
**Cancel** returns to the inspector with your edits. **Save** starts the write.
Wait for the status bar to confirm the save before closing the inspector.

Keep the entire project folder together. Back it up separately from the acquisition folders.
You can reopen it even if you move the original workbooks.

| Where to look | What the project keeps |
| --- | --- |
| `raw/` | Read-only copies of imported workbooks, CSV files and attached ROI files. Each recording has its own folder. A file code separates versions with the same name. |
| `recordings/` | Samples in a common format, protocol marks, windows, ROI decisions and notes. |
| `recordings.csv`, `settings.toml` and `project.toml` | Recording decisions, shared settings and project information. |
| `.oscarkit/` | File checks and information for recovering an interrupted save. |

The **Inputs** rows list the files available for a new project.
**Normalized samples only** means the recording has samples without an original file to copy.
This can occur in a generated example or a project from an earlier build.
For the practice recording, look for `recording.xlsx` under `raw/`.

Use **File → Re-import source…** to bring in a corrected workbook.
Saving preserves earlier input files in the same project.
**Save as project…** copies the current inputs and decisions to a new folder.
Earlier source versions stay in the first project.
Exports omit original files. They can still contain identifying information.

Keep the files under `raw/` intact. A read-only file can still be deleted
or changed outside OscarKit. OscarKit checks file contents when opening,
saving and exporting. If a file conflicts during a save, your edits stay open.
Use **File → Save as project…** to keep a separate copy while you check the conflict.

## Optional Python comparison

The example includes a script that measures both ROIs in both initial windows.
It reads the original files independently of your saved edits. If you installed from the package file, return to its folder.
Use the command for your computer. Replace `oscarkit-example` with the
path to your copy if you chose a different location.

| Computer | Command |
| --- | --- |
| Windows | `.\.venv\Scripts\python.exe .\oscarkit-example\measure.py` |
| macOS or Linux | `.venv/bin/python oscarkit-example/measure.py` |
| From an OscAr checkout | `uv run python path/to/oscarkit-example/measure.py` |

The script prints the path to its new export folder under `exports/`. Its
`features.csv` includes the control ROI with zero events and a blank
`peak_crossing_to_crossing_mean_s`. Add `recording.csv` to the end of the command to use the CSV copy.
For a script-only installation, the wheel's `excel` extra supplies the
readers. Call `oscarkit.create_example("oscarkit-example")` to make a fresh copy.
