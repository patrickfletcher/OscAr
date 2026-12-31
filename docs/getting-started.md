# Inspect a practice recording

This walkthrough uses a small manufactured recording, so you need no data of your
own. You will find one peak on a trace, find the same peak in Excel, then save your
edits and reopen them.

The recording has two regions of interest (ROIs), such as two cells. One pulses every
two minutes. The other drifts without a repeating pulse. A mark made during
acquisition divides the recording into two *windows*. A window is the part of a
recording that you measure under one condition.

## Find the peak on the trace

1. Open the inspector. If you do not have it yet, use the
   [quick run](install.md#quick-run).
2. Choose **Open example…** and select a folder where you can save files.
   OscarKit creates an `oscarkit-example` folder there and opens
   `recording.xlsx`.
3. Choose **View → Time unit → s**. The axis changes from minutes to seconds.
4. Select **W2** under **Windows** and **R1** under **ROIs**.
5. Choose **Point types…**. Check **Upward crossings** and **Downward crossings**.
   Choose **Close**.
6. In the lower plot, hover over the maximum at **315 s**.
   Check for **Sample 20** and a ratio of 7. The detector confirms
   the maximum at **345 s**, after the signal has fallen.

![Hovering over the maximum at 315 s in W2 outlines its triangle.](images/inspector-peak.png)

In the lower plot, squares mark the upward crossings, halfway up each pulse.
Circles mark the downward crossings. A protocol mark at 195 s starts **W2**. The
maximum there lacks the start of its rise, so its triangle is hollow. OscarKit
calls it *censored*.

The summary shows **2 complete cycles** and **1 crossing interval**, with a mean
of 120 s. **1 consecutive, 2 required** means that the trace has one interval and
the settings ask for two in a row. The mean is that one interval.

Select **R2**. With these settings its range is too small to count a cycle. The
summary shows zero complete cycles and no crossing interval. OscarKit still
[measures its level and variation](measurements.md#what-each-value-needs).

## Find the same peak in Excel

1. Select **R1** again. Choose **File → Export result…** and select a folder.
   The status bar shows the new `export-…` folder.
2. Open `events.csv` from that folder in Excel. Find the row where `kind` is
   `maximum` and `time_s` is 315. Check that `window_id` is `W2`.
3. Compare `value` (7) and `confirmed_s` (345) with the screen. `source_row` is
   23, the row in the example worksheet. `sample_index` is 20, because it counts
   samples from zero and skips the heading and the protocol mark.
4. Open `features.csv`. It has one row for this ROI and window.
   `peak_n_cycles` is 2 and `peak_crossing_to_crossing_mean_s` is 120.

[Read the exported tables](export.md) describes the other files. Read it before
you open an export of your own recordings in Excel.

## Save your edits and reopen them

1. Select **W1**. Set **Start** to 30 seconds and **End** to 165 seconds.
   Press Enter after each time. The summary shows 10 samples.
2. Select **R2** and choose **Inclusion and notes → ROI in this window**.
   Clear **Include in measurements**. Enter a practice reason, such as
   “Movement in the first window.” Choose **OK**.
3. Choose **Edit → Undo** to include **R2** again. Choose **Edit → Redo** to
   exclude it again. The summary shows **Excluded** and your reason.
4. Choose **File → Save project**. Enter a new folder name, such as
   `practice-project`. Check **Before** and **After** for each change.
   Choose **Save**.
5. Close the inspector after the status bar confirms the save. Start it again,
   choose **Open project…** and select the `practice-project` folder.

| Select | Check |
| --- | --- |
| **W1**, **R1** | The window runs from 30 to 165 seconds. The maximum at 75 s is sample 4, with a ratio of 7. |
| **W1**, **R2** | The summary shows **Excluded** and your reason. |
| **W2**, **R2** | The trace shows the drift, with zero complete cycles. |

## Next

| You want to | Go to |
| --- | --- |
| Look at a recording of your own | [Open your recordings](import.md) |
| Compare conditions across cells, dishes or donors | [Plan your study](plan.md) |
| Know what the values mean | [What OscarKit measures](measurements.md) |
