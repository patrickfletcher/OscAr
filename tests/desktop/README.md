# Checking the inspector against the prototype

Start with the task the researcher needs to perform. For a port, try it
in both inspectors on the same manufactured samples and settings. Check the result
against the sample times and the returned measurement. Keep the interaction
when it serves the task. Explain a deliberate change in the desktop design.

## Examples

| Task | Use | What to check |
| --- | --- | --- |
| Find one event and its export row | [Practice recording](../../docs/getting-started.md) | R1 reaches 7 at 195 s. The peak detector confirms the maximum at 225 s. |
| Compare two exposures | **comparison** below | R3 has a weaker signal in A than B. Its parent is R1 and its sibling is R4. R2 and R5 belong together. |
| Tell a missing value from a measured zero | **controls** below | R2 has missing samples. R3 is flat. |
| Measure navigation time | [Benchmark](benchmark.md) | Keep the timed workload fixed so runs stay comparable. |

## Open a repeatable project

From the checkout, run these commands. Choose a new folder to keep any
edits from an earlier trial.

```console
uv run python -m tests.desktop.traces .scratch/traces
uv run oscarkit-inspect .scratch/traces
```

The [generator](traces.py) uses two readouts sampled every 6 s. The ratio
uses subtraction. Intensity uses fractional change. Both have a fitted
baseline and a smoothed detector input. The settings exercise the display.

1. In **comparison**, choose **R3**. Window A covers 1–27 min and B covers
   32–58 min. Each has 261 samples including both ends. The signal drifts.
   The intensity wave is inverted and delayed by four samples. Compare the
   selected ROI and the other traces after correction too.
2. With **A** and **ratio** selected, turn on **Overlay readouts**.
   Choose **Event points…** and enable **Upward crossings**. The readouts
   separate. Hover over a crossing in B on the intensity plot. The point
   belongs to B, R3 and intensity. Clicking it leaves A and ratio selected.
3. Close **Event points**. Press Ctrl+9, then Ctrl+Right. The view fits A,
   then B, keeping R3. Press Ctrl+0. The full recording returns with B
   still selected. Only the selected ROI has corrected traces in both windows.
4. In **controls**, choose **long** and **R1**. A sine wave repeats every
   240 s. The source clock jumps from 354 s to 366 s. Zoom in and check
   that the line breaks. This step is within the analysis gap limit of 60 s.
5. Select **R2**. The trapezoid has no values between 720 s and 840 s.
   This exceeds the baseline interpolation limit. The raw samples remain
   visible on both sides. Select **R3** and check for zero peak events.

Compare coordinates and units, then inspect the rendered plots at the same
window size. A screenshot can show clipping or clutter. It cannot establish
the sample index or the identity of an event.

On 18 December 2026, the two inspectors matched on R3's raw samples, fitted
baseline in A, corrected signals, detector inputs and marker coordinates
for both readouts of **comparison**. The prototype draws the baseline only
in the active window. OscarKit keeps each calculated window's baseline
visible so it can be compared with the corrected signal below.
