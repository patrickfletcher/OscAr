# Which regions have values on both sides of a switch?

In an A → B → A recording, different regions can supply measurements at the two switches.
Use the window IDs to compare the same region of interest (ROI) before and after each switch.

## Try it in the inspector

The practice project has one donor, four ROIs and three windows.
W1 and W3 both have condition A. W2 has condition B.
Each window represents one exposure in this example.

If you have the practice project, choose **File → Open project…**.
To create it from a [development checkout](../README.md#develop), use a new folder.

```console
uv run python -m tests.desktop.traces --features .scratch/compare-practice
uv run oscarkit-inspect .scratch/compare-practice
```

1. Open **Features**. Select **intensity** and **Peak · mean crossing interval**.
   Choose **Window order**.
2. Read the values along R1. The interval increases from 10 s in W1 to 20 s in W2.
   R1 has no interval in W3. R2 supplies the decrease from 20 s to 10 s at the second switch.
3. Select the dash at R4 in W2. Choose **Show trace**.
   The detector found one complete cycle. It needs two adjacent cycles to measure a crossing interval.
4. Return to **Features**. Choose **Show counts**. In **Diagnostics**, pair A with B.
   Choose **Available in both**. Check the caption in **Features** for **any repeat · 2 ROIs · 4 rows**.
   Either A window counts. No single ROI supplies an interval at all three windows.
5. In **Cohort**, set **Biological unit** to **donor**.
   In **Diagnostics**, choose **Available in both** again. The caption now shows **1 donor ID · 8 rows**.
   R3 and R4 contribute intervals in A alone. Other ROIs from the same donor supply intervals in B.
6. Choose **File → Export project…** with the count still selected.
   The new export contains all 12 observations, including the exclusion at R3 in W2.
   Choose **All rows** to clear the filter in **Features**.

**Check the other features.** Set **Inspect** to **Raw mean**, then **Corrected spread · P95 - P5**.
Here are the ROIs with values in both named windows.

| Feature | W1 and W2 | W2 and W3 |
| --- | --- | --- |
| Raw mean | R1, R2, R4 | R1, R2, R4 |
| Corrected window spread | R1, R4 | R1, R2, R4 |
| Mean peak crossing interval | R1 | R2 |

For R2 in W1 the raw mean is 0 counts. Fractional correction would divide by zero.
The corrected spread is unavailable. The [two features use different samples](peaks.md#compare-level-and-variation).

## Recover the changes from an export

The [worked Python example](examples/compare_windows.py) needs Python 3.13 or later and three files from **one project export**.
It runs without OscarKit, Qt or the source recordings.

1. Save `compare_windows.py` in a working folder.
2. Create a subfolder called `tables`. Copy `inventory.csv`, `features.csv` and `manifest.json` into it.
   Use the original files. Opening and saving a CSV file in Excel can change identifiers.
3. In the working folder, run the following command. Choose a new output name each time.

```console
python -X utf8 compare_windows.py tables changes.csv --readout intensity --pair switches W1 W2 --pair switches W2 W3
```

The terminal lists the contributing ROIs for each feature and switch.
In `changes.csv`, each row describes one feature for one ROI and one pair of windows.
In Excel, use **Data → From Text/CSV**. Import identifiers and free text as text.

1. Find `peak_crossing_to_crossing_mean_s` in `feature`. Keep `both` in `availability`.
   Check `second_minus_first`. R1 supplies +10 s for W2 minus W1. R2 supplies −10 s for W3 minus W2.
2. Restore all rows. Check `first_only`, `second_only` and `neither`.
   A blank difference means at least one measurement is missing.
   Read `first_reason` and `second_reason`. R3 in W2 carries the exclusion reason **Movement**.
   R1 in W3 has a flat trace. Its signal range fails the minimum check.
   For interruptions between cycles, see `timing_intervals.csv` in the full export.
3. Check the crossing direction and [minimum run](peaks.md#check-crossing-intervals-across-recordings) for each timing value.
   A false minimum flag leaves the measured interval in the comparison.
   The script subtracts the exported values before rounding. Values that look equal on screen can differ slightly.

## Use your own project

- Read `recording_id`, `readout_key` and `window_id` in `inventory.csv`.
  Give `--pair` the recording ID followed by the first and second window IDs, in that order.
  Repeat `--pair` for each comparison. Quote IDs containing spaces.
- Check the [protocol order](import.md#check-a-cohort) against your notes.
  If one exposure spans several windows, decide which windows answer your question before running the example.
- Choose one readout. The default compares top-level ROIs. Add `--level child` for child ROIs.
  The script lists [pending ROIs](import.md#check-roi-parents) separately in the terminal.
  They have inventory entries and no feature rows.
- To trace a value back, match the recording, ROI and readout with the window ID for that side.
  Keep the project revision, settings identity and units with the result.

The example reports changes within each recording and ROI. Several ROIs can share a donor and a recording window.
Use the study design to decide which observations are independent.
