# Trace inspector and settings

Purpose: describe navigation, traces, settings and editing in one recording.
Read when: changing what the inspector shows or how a researcher selects and edits an observation.
Update when: a display, navigation or settings interaction changes.

The [desktop design](desktop.md) gives the goal and the build order. The
[workflow](workflow.md) describes the starter project. The
[public glossary](../../docs/glossary.md) defines the measurements.

## First view

The installed inspector shows one selected channel for one region. The
[public walkthrough](../../docs/getting-started.md) follows that view from a
source mark to an exported peak. The **Window** list selects full recording
or a named interval. **Add window…** and **Edit bounds…** accept source
seconds directly so the bounds keep their entered precision. The selected
window is shaded on the full trace. **Exclude region…** acts on all channels
of the selected region in that window and shows the reason below the trace.
The design below extends this view to multiple readouts.

A recording with two readouts could open as shown below. The mock-up uses a manufactured family of regions of interest (ROIs): parent `B` and its children. Its bounds and processing settings are illustrative.

> **Recording `demo` · Window 2 of 2 · ROI `B2`, child of `B`**
>
> | View | Readout A: ratio of two excitation channels | Readout B: single-channel reporter |
> | --- | --- | --- |
> | Full recording | Ratio and fitted baseline | Fluorescence and fitted baseline |
> | Selected ROI across windows | Corrected ratio, detector input and events | Fractional change, detector input and events |
> | Saved analysis | Polynomial baseline, subtracted | Quadratic-anchored Butterworth baseline, fractional correction |
>
> **Draft window** 18 min usable · Target 1–10 min · Two 10-min periods need 20 min
>
> **Detector smoothing** Spectrum-guided · **Change settings…**
>
> **Included** · **Exclude…** · **Add concern** · **Undo trim** · **Save recording**

The **Draft window** line shows the consequence of the current edit. Here, 18 usable minutes cannot support two 10-min periods. Spectrum-guided smoothing is a low-pass filter whose cutoff is chosen from the window's spectrum.

The prototype has two time-domain event detectors. The peak detector confirms alternating peaks and troughs after a large enough reversal. The plateau detector switches between low and high states at separate upward and downward thresholds.

Keep units on each axis. On the full recording, show protocol marks, gaps, saved bounds and draggable draft edges. Use the full width for a single readout. Start with the peak detector's extrema, and put other landmarks in the event selector. Label temporary settings **Preview** while the researcher moves between windows.

| Placement | Content |
| --- | --- |
| Offered from the trace | Spectrum, acquired intensities, overlay of the two readouts, and comparisons with the parent and siblings |
| One action deeper | Scoped notes, individual thresholds, spectral sensitivity checks, noise estimates and optional cycle models |
| Project recording list | Grouping filters |

## Navigation and drawing

In the prototype, Ctrl with an arrow key moves within a recording. Alt with a horizontal arrow changes recording.

| Keys | Moves to |
| --- | --- |
| Ctrl+Left, Ctrl+Right | Previous or next window in time |
| Ctrl+Up, Ctrl+Down | Previous or next ROI in the ROI tree, including children |
| Alt+Left, Alt+Right | Previous or next recording |

Text and numeric fields keep their own editing keys. Try this arrangement with a new user who follows one ROI across repeated exposures.

The corrected panel draws its layers in this order, so later layers sit on top:

1. Window shading, gaps and muted comparison ROIs.
2. The selected ROI's corrected samples.
3. The detector input, drawn when a filter was applied. It is the signal actually supplied to the detectors.
4. Enabled event markers. Keep the hovered or selected point legible where lines intersect.

In the prototype, every calculated window shows the selected ROI's enabled markers and detector input. This also holds when a child ROI is selected. Each marker identifies its source window. The first view shows the peak detector's extrema. Crossing times and plateau events are available under **Event points**.

The prototype clears the affected layers after an edit. It restores them from calculations that match the edit. A further improvement would explain an empty window in place. It would distinguish pending results, failed calculations and zero measured events.

Show samples excluded from one readout on that readout's raw trace, with their count and reason. Draw any allowed processing bridge distinctly. A processing bridge is a short interpolated span, used only inside calculations that need a regular time grid. Measure cycles from clean observed stretches.

Offer matched vertical scales across exposures. Label a magnified view with its units and range.

## Which controls belong together

Offer one control when the meaning, units and usual scope are the same. The selected ROI can preview a project setting. Saving the setting applies it to every recording that uses that readout.

| Scope | Normal controls | Detail when needed |
| --- | --- | --- |
| Project question and spectrum | Target period range in minutes. Label the frequency band used for each displayed peak. | Show the equivalent range in cycles/min, the primary sub-band, the spectral estimator and the minimum number of cycles. Show sampling and gap limits. For example, a 1–10 min target corresponds to 0.1–1 cycles/min. |
| Baseline for one readout | Show the method, fit scope, correction and output units together. Overlay the fitted trend on the raw samples. Compare corrected traces at matched scale. | Show only the parameters that apply to the chosen method. Depending on the method, these include degree, time span or transition frequency, and gap and edge treatment. |
| Event detection for one readout | One **Detector input** section. It holds the smoothing mode (off, fixed or spectrum-guided) and the settings shared by the peak and plateau detectors. | Put the minimum segment range, range percentiles and threshold-crossing interpolation here. Show the filter parameters for the chosen mode. For spectrum-guided smoothing, show the cutoff applied in the selected window. |
| Individual detector | Peak reversal under the peak detector. Plateau up and down thresholds under the plateau detector. Show the active values when someone inspects an event. | Keep the minimum reversal and the local active fraction with the peak detector. The local active fraction sets the crossing level, as a fraction of each peak's local amplitude, that bounds its active span. Keep the threshold method and hysteresis with the plateau detector. |
| Display | Scale lock, magnification, which points to draw, and plot style. | Keep these as local display preferences. They change how a trace looks, not the measured values. |

**Shared controls.** Minimum range applies to a segment's percentile range, in the readout's corrected signal units. In the prototype, a segment below the minimum range is not analyzed. Crossing interpolation estimates a crossing time between adjacent supported samples. Gap handling decides which samples can be used together. The shared controls apply even when the low-pass filter is off.

Keep separate settings for each readout, because readouts can have different units. For example, a ratio corrected by subtraction and an intensity corrected as a fractional change have different units.

The prototype's settings form stores these shared controls twice for each readout. Give each shared setting one field in the analysis settings of the package's application programming interface ([API](api.md)). The editor, both detectors and the export should read that field. Keep reversal and hysteresis parameters with their own detectors. To test the design, change one shared value and compare the detector inputs with the exported recipe.

**Baseline choices.** The prototype calculates four kinds of baseline: polynomial, quadratic-anchored Butterworth, time-windowed Savitzky–Golay and penalized smoothing spline. Its settings form edits only the first two. An active experimental baseline can also prevent the form from accepting a detector edit.

In the package, show the full active processing profile. Give each offered method its own controls, and keep specialist choices under **Advanced**. Choose the default method by comparing performance on the target signals.

**Comparing settings.** Preview the saved and candidate treatments on the same samples with the same axes. Include a short or interrupted window alongside clearer examples. Show slow waves absorbed by the trend, edge excursions, shifts in event timing and lost measurements when they occur. Distinguish display smoothing, detector smoothing and the baseline fit. When comparing spectra, state the input each one was computed from.

Provide one explicit **Save for this project** action. It should name the affected readouts and recordings.

## Plot style and panel export

The prototype keeps presentation defaults in one shared plot style. Extend that style with named roles for corrected samples, detector input, events, exclusions and focus. Use the same roles in the interactive Qt view and in static panels. Keep local theme overrides apart from scientific settings.

Keep readout and condition colors stable across subsets of the data. Give each color a second cue, such as a label, line pattern, marker shape or fill.

On a laptop screen, try a dense two-readout trace, a nearly flat trace and a child ROI against its parent. Check them in grayscale and under simulated color-vision deficiencies. Ask a reader to identify the two readouts, detector input, event type and censored edge without relying on hue alone. A censored edge is an event or interval cut off by the window boundary. Let that task guide the palette choice.

Figure-panel export is a later option. A first candidate is a selected ROI across two exposures at matched scales. Export the plotted values or their snapshot reference, with window identities, units, axes and the applied style. A panel of a magnified interval should carry that range when it leaves the desktop application.
