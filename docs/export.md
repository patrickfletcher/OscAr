# Read the exported tables

**File → Export project…** writes every row of a saved project to a new folder. Save
your edits first. For a recording that is not in a project yet, the command is
**Export result…**. It writes only the selected region of interest (ROI) and window.
An export never changes the project.

## Find a value

| Question | File and column |
| --- | --- |
| What was measured for each ROI and window? | `features.csv`, one row for each readout |
| What does a column mean, and in which unit? | `data_dictionary.csv` |
| Why is a value blank? | The status column of its group in `features.csv`, such as `peak_timing_status` |
| How many complete cycles were there? | `features.csv`, `peak_n_cycles` |
| How large were the pulses? | `features.csv`, `peak_amplitude_mean` |
| How far apart were they? | `features.csv`, `peak_crossing_to_crossing_mean_s` |
| When was each peak? | `events.csv`. Filter `kind` to `maximum` and read `time_s`. |
| How long was each cycle? | `cycles.csv` |
| When was the signal high? | `states.csv` |
| Which samples were used? | `segments.csv` and `manifest.json` |
| Which observations were excluded or held for review? | `inventory.csv`, with your notes |

Column names starting with `peak_` or `plateau_` name the detector. The
[glossary](glossary.md#landmark-measures) explains the rest of each name. All times
are in seconds.

**A blank is not a zero.** A blank means that the trace could not supply the value.
Zero cycles means that the detector looked and found none.

**Several files hold one kind of row each.** `points.csv` lists the first maximum
and minimum of each plateau cycle, and `timing_intervals.csv` lists each crossing
interval. A `project` folder holds a copy of your settings and decisions.
`manifest.json` records the version, settings and source files. Keep it with the
tables.

## Open the tables in Excel

Choose **File → Include Excel feature workbook** before you export. `features.xlsx`
then holds the same rows as `features.csv`, with your text exactly as you typed it.

Excel can change text when it opens a CSV file. It can drop the zeros in `001`, or
treat text that starts with `=`, `+`, `-` or `@` as a formula. For the other files,
use **Data → From Text/CSV** and import the ID columns as text.

## Match rows between tables

Use `recording_id`, `window_id`, `roi_id` and `readout_key` together. No single one
is unique. `inventory.csv` lists every observation. `features.csv` leaves out an ROI
that [waits for a parent](rois.md#release-an-roi-that-waits-for-review).
