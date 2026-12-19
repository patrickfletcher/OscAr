# Inspect your first recording

In the practice recording, one region of interest (ROI) produces a pulse every
two minutes. A second ROI drifts without a repeating pulse. Use the inspector
to find one peak, then check its time against the exported Excel-readable table.

## Find the peak on the trace

1. Open the inspector. If you have the local package file, follow the
   [installation guide](install.md).
2. Choose **Open example…** and select a folder where you can save files.
   OscarKit creates a new `oscarkit-example` folder there and opens
   `recording.xlsx`. Keep the example folder for this exercise.
3. Choose **View → Time unit → s**. The axis changes from minutes to seconds.
4. In **Navigation**, select **R1** under **ROI** and **ratio** under **Readout**.
   In **Analysis**, leave **Baseline** at **None**.
5. Choose **Event points…**. Check **Upward crossings** and **Downward crossings**.
   Choose **Close**.
6. In the lower plot, hover over the second maximum. Look for the triangle
   below the dashed line. Check for **Sample 12** and **Time 195 s**.
   The ratio reached 7 at 195 s. By 225 s the signal had fallen far enough
   to confirm the peak.

![The second maximum on the lower plot lies below the protocol mark at 195 s. Hovering outlines the triangle.](images/inspector-peak.png)

The dashed line shows a protocol mark. Hover over it to check the time.
In this example it happens to coincide with the peak. The triangles come
from the detector. The circles and squares on the slopes mark the upward and
downward crossings halfway up each pulse. The summary below the plot
shows **3 complete cycles** and a **120 s crossing interval**.

Select **R2**. You can still see the recorded drift. With the
example settings its range is too small to count a cycle. The summary
shows zero complete cycles and unavailable timing.

## Find the same peak in Excel

1. Select **R1** again. Choose **File → Export result…** and select a
   destination folder. The status bar shows the new `export-…` folder.
2. Open `events.csv` from that folder in Excel or another spreadsheet
   program. Find the peak detector row with `kind` equal to `maximum`
   and `time_s` equal to 195.
3. Compare `value` (7) and `confirmed_s` (225) with the screen.
   `source_row` is 15 in the example worksheet. `sample_index` is 12
   because sample numbering starts at zero and skips the heading and the protocol mark.
4. Open `features.csv`. This export summarizes the selected ROI and readout.
   Columns from the peak detector start with `peak_`. The row gives
   `peak_n_cycles` as 3 and `peak_crossing_to_crossing_mean_s` as 120.
   `data_dictionary.csv` defines every column. Keep `manifest.json` with the
   tables. It records the input file, column choices, units and measurement
   settings.

To repeat the exercise on a file you collected, follow [Open a recording](import.md).
For help with a blank interval or the two time columns, see [Understand the peak measurements](peaks.md).

## Save and reopen your edits

Keep the practice recording open. The **Window** list starts at
**Full recording**, which lets you inspect the whole trace.

1. In **Curation**, choose **Add window…**. Name it **First**, enter **15** in **Start (s)**,
   and enter **180** in **End (s)**. Choose **OK**.
2. Add **Second** from **195** to **555** seconds. The sample at
   195 seconds belongs to **Second**.
3. Select **First**. Choose **Edit bounds…** and enter **30** and **165**
   seconds. Enter a **Boundary note**, such as “Trim the window edges.”
   Choose **OK**. The summary shows 10 samples.
4. Select **R2** and choose **Exclude ROI…**. Enter a practice
   reason, such as “Movement in the first window.” Choose **OK**.
5. Choose **Edit → Undo** to include **R2** again. Choose **Edit → Redo**
   to reapply the exclusion. The summary shows **Excluded** and your reason.
6. Choose **File → Save project**. Enter a new folder name, such as
   `practice-project`. Close the inspector after the status bar confirms the save.
7. Start the inspector again. Choose **Open project…** and select the
   `practice-project` folder.

| Select | Check |
| --- | --- |
| **First**, **R1** | The window shows 30 to 165 seconds. Hover over the maximum at 75 s. Check for sample 4, a ratio of 7 and confirmation at 105 s. |
| **First**, **R2** | The summary shows **Excluded** and your reason. The ROI has no events or measured features in this window. |
| **Second**, **R2** | The trace shows the drift. The summary shows zero complete cycles and unavailable timing. |

Keep the entire project folder together. It contains the samples and your edits.
You can reopen it even if you move the original workbook.

If Excel changes a project table, **Save project** identifies the changed file.
Your edits stay open. Use **File → Save as project…** to keep a copy in a new
folder while you check the Excel edits.

## Optional Python comparison

The example includes a script that measures **both** ROIs with the same
settings. If you installed from the package file, return to its folder.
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
