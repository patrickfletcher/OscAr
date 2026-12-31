# Read a trace

The upper plot shows the recorded samples. The lower plot shows the corrected
signal, which is what OscarKit measures. The line below the plots summarizes the
peak detector for the selected window.

![The Traces tab with three windows. Triangles mark peaks and troughs on the corrected signal. Gray lines are the other regions of interest.](images/inspector-traces.png)

**Some traces can draw at the wrong scale.** This can happen after you view a flat
trace, or when the signal is very small, such as 1e-7 M. The measurements stay
correct. Check a value in **Features** or the export before you judge such a trace by
its shape. The inspector cannot save a plot yet.

## Move around

| To move between | Use |
| --- | --- |
| Windows | Ctrl+Left, Ctrl+Right |
| ROIs | Ctrl+Up, Ctrl+Down |
| Recordings | Alt+Left, Alt+Right |

**Fit window** (Ctrl+9) fits the plots to the selected window and follows you to
the next one. **Fit all** (Ctrl+0) shows the whole recording. Zoom in to see each
sample. **Explorer** hides the lists to give the plots more room.

Everything under **View** changes only the display, including **Dark plots**. OscarKit
remembers it for each project on your computer.

## Read the markers

| Marker | Meaning |
| --- | --- |
| Triangle | A peak or a trough |
| Hollow triangle | A turning point that the edge of a segment cuts off (*censored*) |
| Square, circle | An upward or downward crossing, halfway up the pulse |

Hover over a marker for its time, value and cycle. **Point types…** chooses the
markers, including those of the plateau detector. Hiding a marker changes no
measurement.

If you [smooth the detector input](settings.md#smooth-the-detector-input), a thin
line shows what the detectors received. **Detector panel** moves it to its own
plot.

**Read the summary.** Two complete cycles in a row give one crossing interval.
**1 consecutive, 2 required** means that the trace has fewer intervals in a row
than the settings ask for. **Pending** means that the calculation is running.

## See high and low states

Choose **View → Plateau states** to see when the plateau detector calls the
signal high or low.

| What you see | Meaning |
| --- | --- |
| Upper or lower line | High or low |
| Dotted middle line | Unknown. The segment started between the two thresholds. |
| Open circle | An edge that the detector could not see fully |
| Blank | No state. Hover for the reason. |

## Compare two readouts

![Fast calcium events in blue and a slower ATP/ADP wave in red, overlaid in one region. Each trace has the color of its axis.](images/inspector-readouts.png)

If a project has two readouts, **Overlay** draws both on one plot, each with its own
scale. Match the color of a trace to its axis. Each readout has its own summary line,
and its own baseline and thresholds in [**Measurement settings…**](settings.md).
**Lock overlay scales** keeps the scales as you change ROI. Turn **Overlay** off if the
lines hide each other.

[Compare two readouts](compare.md#compare-two-readouts) explains what their agreement
can and cannot show.

With **View → Context ROIs** on, gray lines show the other ROIs. For a child ROI,
the dashed line is its parent.

## Check an interruption

A missing sample, a long gap or an excluded sample can split a window into
segments. No cycle or interval crosses the break. Choose **View → Segment strip**
and **View → Excluded sample markers**.

| What you see | Meaning |
| --- | --- |
| Solid line | Samples that the detectors used |
| Thin gray line | Samples outside the measured segments. Level and variation can still use them. |
| Break | The interruption ended a segment |
| Cross | An excluded sample. Hover for the reason. |
| Circle on a dotted line | A bridged exclusion. Both sides stay in one segment. |

[Settings](settings.md#measure-across-an-interruption) decide which segments
count and which exclusions to bridge.
