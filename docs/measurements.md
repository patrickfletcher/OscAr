# What OscarKit measures

OscarKit measures one *observation* at a time: one signal from one region of
interest (ROI) in one window of a recording. A region can be a cell, a part of
a cell or an electrode. Each observation gives one row of values.

![Two pulses with their peaks, troughs and crossings. The crossing interval joins two upward crossings. The amplitude runs from trough to peak. A bar shows when the plateau detector reports a high state.](images/cycles.svg)

Two detectors read the same signal.

- The **peak detector** finds maxima and minima. A complete cycle runs from one
  trough to the next, with one peak between them. Crossings lie halfway up each
  pulse.
- The **plateau detector** finds when the signal is high and when it is low.

## From samples to values

1. **Select** the samples in the window. Samples you excluded are not measured.
2. **Correct the baseline**, if you [choose one](settings.md#choose-a-baseline).
3. **Split at interruptions.** A missing sample, a long gap or an exclusion ends
   a segment. No cycle crosses the break. The detectors use the longest segment
   unless you [choose otherwise](settings.md#measure-across-an-interruption).
4. **Estimate the [power spectrum](spectrum.md)** of the longest segment, called
   the *reference segment*.
5. **Smooth** the signal for the detectors, if you choose. The spectrum uses the
   signal before smoothing.
6. **Detect** peaks, troughs, crossings, and high and low states.
7. **Summarize.** Level and variation use every usable sample in the window. A
   value that the trace cannot supply stays blank, with a reason.

OscarKit starts with no baseline and no smoothing.

## What each value needs

The first four rows need no complete cycle. They can respond to a condition
even when nothing repeats. The [glossary](glossary.md#timing-and-variation)
defines each value.

| Question | Value | What the trace must have |
| --- | --- | --- |
| Did the level change? | Raw mean and median | One usable sample |
| How much did the signal vary? | Spread and signal range | One usable sample after baseline correction |
| What fraction of the time was it high? | High-state occupancy | A range above the minimum, and a known high or low state |
| How is the variation spread over frequency? | Total power and band power | At least 10 samples in the longest segment. Band power also needs a [frequency band](settings.md#choose-a-frequency-range) that the segment can support. |
| How large were the pulses? | Mean peak amplitude | One complete cycle. For a lone pulse, read the signal range. |
| How far apart were the pulses? | Mean crossing interval | Two complete cycles in a row |
| How regular was the timing? | Standard deviation and coefficient of variation | Three complete cycles in a row |

**Spread can miss a brief pulse.** It leaves out the highest and lowest 5% of the
samples. Check the signal range too.

**Occupancy is relative.** By default the high and low thresholds come from the
range of each trace in its window. Adding a constant to the trace leaves
occupancy the same. Use the raw mean to find a change in level.

## Does it oscillate?

No single value answers this. Look at the trace, then check that the measurements
agree with what you see.

1. [Set a minimum range](settings.md#choose-a-minimum-range) from a quiet trace, so
   that noise is not counted.
2. Look at the trace. The pulses should repeat at least three times and stand
   clearly above the quiet trace.
3. In **Features**, choose the bundle **Spectrum and timing**. Both reference
   intervals should show **H1**. The timing of the pulses then matches the strongest
   peak in the spectrum.

| Answer | When |
| --- | --- |
| **Supported** | The pulses are clear, and both intervals show **H1**. |
| **Not supported** | Clear pulses would have been visible, and none repeat. The window is at least five times as long as the period you expect. |
| **Cannot tell** | The pulses are hard to separate from noise, the checks disagree, or the window is too short or interrupted. |

**Be cautious near the noise.** These checks work well for a clear oscillation. They
can miss a weak one, and noise can pass them by chance. Choose **Cannot tell** and
[look closer](#look-closer-at-a-difficult-trace).

**To count how many ROIs oscillate,** write down your rule before you compare
conditions. Apply the same rule and settings to every ROI, and report all three
answers. A window that is too short does not show that an oscillation is absent.

This is early guidance. It rests on manufactured signals and has not been tested on
real recordings. OscarKit does not give one answer for you yet.

### Look closer at a difficult trace

| Question | Where to look | How to read it |
| --- | --- | --- |
| Do enough cycles repeat in a row? | **Longest run**, below **Peak interval** in **Features** | It counts intervals. A run of 2 means three complete cycles in a row. Noise can reach this too. |
| Are the intervals regular? | `peak_crossing_to_crossing_cv` in `features.csv` | In our tests it was below 0.1 for a clear sine wave and near 0.5 for noise. |
| Does fast noise break up the pulses? | [Fixed smoothing](settings.md#smooth-the-detector-input) | A sine wave three times the size of the noise passed in 4% of traces without smoothing, and in all of them with it. |
| Do the pulses come in pairs? | **H2** in place of **H1** | The spectrum follows the faster rhythm inside each pair. Check the trace. |
| Does a second readout agree? | [Compare two readouts](compare.md#compare-two-readouts) | Two signals with the same timing are stronger evidence than one. |

To screen many ROIs, filter `features.csv` on `duration_s`,
`peak_timing_longest_run`, `peak_crossing_to_crossing_cv`,
`peak_agreement_matched_harmonic` and `plateau_agreement_matched_harmonic`. Do not
use spectrum-guided smoothing for this. The detectors and the spectrum would then
share evidence.

## Compare conditions

Label each window with its condition. Every value then belongs to one ROI, one
window and one condition. You can view the values by condition, calculate the
change within each ROI, and hand the table to a statistical model.
[Compare conditions](compare.md) covers each step.
