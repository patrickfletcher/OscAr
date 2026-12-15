# Inspect your first recording

In the practice recording, one region produces a pulse every two minutes.
A second region drifts without a repeating pulse. Use the inspector to
find one peak, then check its time against the exported Excel-readable table.

## Find the peak on the trace

1. Open the inspector. If you have the local package file, follow the
   [installation guide](install.md).
2. Choose **Open example…** and select a folder where you can save files.
   OscarKit creates a new `oscarkit-example` folder there and opens
   `recording.xlsx`. Keep the example folder for this exercise.
3. Under **Region and channel**, choose **R1 · ratio**. Leave **Baseline**
   at **None** so the vertical axis shows the recorded ratio. Turn on
   **Show crossings**.
4. In **Event**, select **Maximum · 195 s**. The circle moves to the
   second peak. At 195 seconds (3 min 15 s), the ratio reached 7. By
   225 seconds it had fallen far enough for the detector to confirm the peak.

![The circled R1 peak reaches a ratio of 7 at 195 seconds. The event line below the plot identifies sample 12 and confirmation at 225 seconds.](images/inspector-peak.png)

The dashed line labeled **Mark** comes from a time mark in the recording.
In this example it happens to coincide with the peak. The triangles come
from the detector. The circles and squares on the slopes mark half-height
crossings. The summary below the plot shows three complete cycles and a
mean crossing interval of 120 seconds.

Select **R2 · ratio**. You can still see the recorded drift. With the
example settings its range is too small to count a cycle. The summary
shows zero complete cycles and unavailable timing.

## Find the same peak in Excel

1. Select **R1 · ratio** again. Choose **Export result…** and select a
   destination folder. The status bar shows the new `run-…` folder.
2. Open `events.csv` from that folder in Excel or another spreadsheet
   program. Find the row with `kind` equal to `maximum` and `time_s`
   equal to 195.
3. Compare `value` (7) and `confirmed_s` (225) with the screen.
   `source_row` is 15 in the example worksheet. `sample_index` is 12
   because sample numbering starts at zero and skips the heading and time mark.
4. Open `features.csv`. This export summarizes the selected region and
   channel. The row gives `n_cycles` as 3 and `timing_period_mean_s` as
   120. Keep `manifest.json` with the tables. It records the input file,
   column choices, units and measurement settings.

To repeat the exercise on a file you collected, follow [Open a recording](import.md).
For help with a blank period or the two time columns, see [Understand the peak measurements](peaks.md).

## Optional Python comparison

The example includes a script that measures **both** regions with the same
settings. If you installed from the package file, return to its folder.
Use the command for your computer. Replace `oscarkit-example` with the
path to your copy if you chose a different location.

| Computer | Command |
| --- | --- |
| Windows | `.\.venv\Scripts\python.exe .\oscarkit-example\measure.py` |
| macOS or Linux | `.venv/bin/python oscarkit-example/measure.py` |
| From an OscAr checkout | `uv run python path/to/oscarkit-example/measure.py` |

The script prints the path to its new run folder under `exports/`. Its
`features.csv` includes the control region with zero events and a blank
crossing period. Add `recording.csv` to the end of the command to use the CSV copy.
For a script-only installation, the wheel's `excel` extra supplies the
readers. Call `oscarkit.create_example("oscarkit-example")` to make a fresh copy.
