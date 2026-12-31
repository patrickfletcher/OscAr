# Compare conditions

You have measured each region of interest (ROI) in each window. This page takes
you from those values to a comparison. [Plan your study](plan.md) explains which
comparisons your design can support.

Before you start, [label the windows](curate.md#set-the-windows), use
[one group of settings](settings.md) for every recording, and save the project.

## Choose what to compare

| Your question | Feature |
| --- | --- |
| Did the level change? | Raw mean |
| Did the signal vary more? | Spread |
| Did the pulses grow? | Peak amplitude |
| Did the pulses speed up? | Mean crossing interval |
| Did the signal stay high for longer? | High-state occupancy |
| Did more regions oscillate? | [Your rule](measurements.md#does-it-oscillate), applied to every ROI |

**Set a [minimum range](settings.md#choose-a-minimum-range) first.** Without one,
noise also gives short crossing intervals. A drug that stops the pulses can then
look like a drug that speeds them up.

**Compare the count as well as the value.** With a minimum range, a quiet trace
gives no interval. If a drug stops the pulses in half of the ROIs, the remaining
intervals can look unchanged. Report how many ROIs gave a value under each
condition.

## See values by condition

1. Open **Features** and choose the feature under **Inspect**.
2. Choose **By condition**. Each dot is one ROI in one window.
3. Select a dot. Rings mark the same ROI under the other conditions.
4. Choose a count under **Without a value** to see which ROIs are missing and why.

![Mean crossing interval under Control, Drug and Washout. The dots move to shorter intervals under Drug. Twelve of eighteen observations have a value in each condition.](images/inspector-conditions.png)

In this manufactured example, intervals shorten under Drug and recover in
Washout. Six observations in each condition have no interval, because those ROIs
do not pulse. Their level and spread are still available.

Use **Window order** to follow one ROI through its recording. If a condition
occurs twice, it shows which window supplied each value.

## Calculate the change in each ROI

The inspector does not subtract windows yet. An
[example script](examples/compare_windows.py) does this for the raw mean, the
spread and the mean crossing interval. It needs Python 3.13 or later and nothing
else.

1. Choose **File → Export project…**.
2. Put `compare_windows.py` in a new folder. Copy `inventory.csv`, `features.csv`
   and `manifest.json` from the export into a subfolder called `tables`.
3. Open a terminal in the new folder. On Windows, type `powershell` in the address
   bar of File Explorer and press Enter.
4. Run the script. Name the recording, then the two windows. Repeat `--pair` for
   more comparisons.

```console
python -X utf8 compare_windows.py tables changes.csv --readout ratio --pair "Recording 1" W1 W2
```

If you installed uv and not Python, replace `python` with
`uv run --no-project --python 3.13 python`.

Copy the readout name from `readout_key` in `inventory.csv`. For a MetaFluor ratio
it is often `R1`. The script compares top-level ROIs. Add `--level child` for child
ROIs.

Each row of `changes.csv` holds one feature for one ROI. `second_minus_first` is
the change. `availability` says whether both windows had a value, and the reason
columns explain a blank.

### Practice: two switches, two regions

This project has four ROIs and three windows, A → B → A. It shows why you should
compare window by window. You need the [source code](install.md#from-the-source-code)
to create it. Run these commands in its folder.

```console
uv run --no-default-groups --extra gui python -m tests.desktop.traces --features .scratch/compare-practice
uv run --no-default-groups --extra gui oscarkit-inspect .scratch/compare-practice
```

1. Open **Features**, choose **Peak · mean crossing interval** and then
   **Window order**.
2. R1 slows from 10 s to 20 s at the first switch, and has no interval in W3.
   R2 speeds up from 20 s to 10 s at the second switch, and has none in W1.
3. Export the project and compare both switches.

```console
python -X utf8 compare_windows.py tables changes.csv --readout intensity --pair switches W1 W2 --pair switches W2 W3
```

The script gives +10 s for R1 and −10 s for R2. It looks like a change that
reverses. It is two different ROIs, and neither one shows a reversal.

## Compare two readouts

A project with two readouts measures both in every ROI and window. This can answer
questions that one signal cannot. Do both change under the drug? Does one lead the
other?

- **See them together.** Choose [**Overlay**](traces.md#compare-two-readouts) on
  **Traces**.
- **Compare their values.** `features.csv` has a row for each readout. Match the rows
  on `recording_id`, `window_id` and `roi_id`, and put the two readouts side by side.
- **Compare their timing.** `events.csv` holds the time of each peak and crossing in
  both readouts. OscarKit does not calculate the delay between them yet.

**Read agreement with care.**

- Two signals with the same crossing interval support an oscillation better than one.
  Movement or another artifact that reaches both signals can imitate this.
- A steady delay in one trace does not show that the signals are linked. Two unrelated
  oscillations with the same period also keep a steady delay. Check whether the delay
  repeats across ROIs and recordings.
- Two ratios that share a channel are not independent.

## Take the table to a statistical model

A mixed-effects model suits this design. It allows for ROIs that share a dish or a
donor. It can also use an ROI that has a value under only one condition. OscarKit
does not fit models. Load `features.csv` into R, Python or MATLAB. In R, the
[lme4](https://cran.r-project.org/package=lme4) package fits these models. In Python,
[Bambi](https://bambinos.github.io/bambi/) does. The table has one row for each
readout, ROI and window.

| The model needs | Column |
| --- | --- |
| The response | One feature, such as `raw_mean` |
| The condition | `condition` |
| Which recording | `recording_id` |
| Which ROI | `recording_id` and `roi_id` together. R1 in two recordings is two ROIs. |
| Which exposure | `recording_id` and `window_id` together, and `window_start_s` for the order |
| Donor, treatment or batch | `metadata.donor_id` and your other fields |

- **Select one `readout_key`** before you fit.
- **Leave blank values blank.** They are not zero.
- **Give the model your grouping.** ROIs in one recording share a dish. Recordings
  from one donor share a donor. They are [not independent samples](plan.md#count-the-right-samples).
- **Model the yes-or-no answer first,** if pulses stop under a condition. Use
  [your rule](measurements.md#does-it-oscillate) for each ROI. Leave out rows whose
  `status` is `excluded` or `error`, and windows that cannot tell. A model of the
  intervals alone describes only the ROIs that kept pulsing.
- **Separate child ROIs.** `features.csv` holds top-level and child ROIs together,
  so a cell can count twice. Take `parent_id` from `inventory.csv`, and
  [match the rows](export.md#match-rows-between-tables).

A worked example will follow once this route has been checked on data with a known
effect.
