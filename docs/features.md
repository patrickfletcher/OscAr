# Explore the results

A *feature* is one of the values that OscarKit measures, such as the raw mean or
the mean crossing interval. **Features** shows them for a saved project, and
**Diagnostics** counts them. Both hide their results while you have unsaved
edits.

## Browse the values

1. Open **Features** and choose a **Readout**.
2. In **Values**, choose a **Bundle**, a set of columns that answer one question.
   Each row is one region of interest (ROI) in one window.
3. Select a value. The text below the table shows what supports it, such as the
   number of cycles.
4. Choose **Show trace** to see the samples behind it. Return to **Features** to
   continue at the same row.

| Bundle | The question it answers | Look at |
| --- | --- | --- |
| **Overview** | Did level, variation or timing change? | Raw mean, spread and both crossing intervals |
| **Level and variation** | Did the level shift, or did the pulses grow? | Raw mean and median, spread, signal range and peak amplitude |
| **Cycles and plateaus** | Did cycles slow down, or stay high for longer? | Crossing intervals, trough-to-trough time and high-state occupancy |
| **Spectrum and timing** | Do the detectors and the spectrum agree? | Spectral period, total power and both reference intervals |

**Columns** adds or removes single features. Select a heading to sort.

**A dash is not a zero.** A dash means that the trace could not supply the value.
Select it to read the reason. An asterisk marks a crossing interval from fewer
intervals in a row than the settings ask for. The value still counts.

## Choose a view

| View | Use it to |
| --- | --- |
| **Values** | Compare several features for each ROI |
| **Window order** | Follow each ROI through the windows of one recording |
| **By condition** | [See one feature under each condition](compare.md#see-values-by-condition) |
| **Relationship** | Plot one feature against another |

### Check timing against the spectrum

**Relationship** shows whether the detected pulses match the strongest
frequency. This is part of [judging an oscillation](measurements.md#does-it-oscillate).

1. Set X to **Spectral period** and Y to **Ref. peak interval**. Both use the
   reference segment, the longest one in the window.
2. Look for points on the dashed line, where the two values are equal.
3. Select a point away from the line and choose **Show trace**.

| Mark | Meaning | What to check |
| --- | --- | --- |
| Circle, **H1** | The pulses repeat at the strongest frequency. | Check the other detector, then the trace. Noise can match one detector by chance. |
| Diamond, **H2** or higher | The strongest frequency is a multiple of the pulse rate. | Look for two peaks in each cycle. |
| Square, **No match** | They disagree. | Look for missed or extra crossings, a short segment or a narrow search range. |

Repeat with **Ref. plateau interval** for the other detector.

## Count what is available

**Diagnostics** tells you how many observations support each condition. Check it
before you read a difference between conditions.

1. Choose **Show counts** in **Features**, or open **Diagnostics**.
2. Compare **Planned** with the counts beside it.
3. Select an underlined count to see its rows in **Features**. Choose **All rows**
   to return to the full table.

| Count | Meaning |
| --- | --- |
| **Available** | The trace gave a value. A measured zero counts. |
| **Unavailable** | The trace could not supply the value. Read the reason. |
| **Excluded** | You left the observation out. |
| **Failed** | A channel was missing, or the calculation stopped. |

**Distinct IDs** counts ROIs. If you set a **Biological unit** in
[**Cohort**](curate.md#check-the-design), it counts donors or cultures instead.
Choose two conditions to see how many supply both. **Any repeat** means that any
window with that condition can count.

A filter here never changes the [export](export.md), which always holds every row.
