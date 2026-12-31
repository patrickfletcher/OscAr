# Decision register

Purpose: hold the choices still open, the ideas set aside and what would bring each back.
Read when: planning work that depends on an open choice, or considering an idea that may have come up before.
Update when: a choice opens, changes or closes, or an idea is parked. When a choice closes, put the rule and its reason where they apply and remove the entry.

## Open decisions

The user decides these. Each recommendation is a proposal.

| Decision | Options | Recommendation | Needed before |
| --- | --- | --- | --- |
| **Statistical models.** A table that is ready for a mixed-effects model is in scope. Who fits the model? | (a) OscarKit prepares the table, and a statistics package fits. (b) OscarKit also displays a fit made elsewhere. (c) OscarKit fits a small set of models. | (a) for 1.0, with a worked example in R with lme4 and a second in Python with Bambi. See [the packages](sources.md#mixed-effects-models). [A fit owes a report](comparison.md#statistical-models) that mostly describes the analyst's choices. Decide on (b) or (c) once an example has been used on a real question. | Any fit or interval in the inspector |
| **[Sampling interval](#inferring-the-sampling-interval).** How is the interval inferred from the times? | (a) Round each step more finely. (b) Group the steps near the most common one and average them. (c) Always ask. | (b). It recovered every regular clock in a test. | Read the sampling interval exactly |
| **Judging an oscillation.** How does OscarKit answer "does it oscillate?" | (a) Evidence side by side. (b) A named rule with three outcomes and visible checks. (c) A test against a null. (d) A judgement by eye, saved as curation. | (b) with (d) beside it, and (c) to measure it. See [the design](oscillations.md). | Support an oscillation judgement |
| **Comparison in the inspector.** How much belongs on screen? | (a) A table export only. (b) Paired changes with links to traces, and the table. (c) Tests or intervals too. | (b). The table export is required either way. Intervals wait for the model decision. | Compare in the inspector |
| **Summary by biological unit.** Does the comparison reduce regions of interest (ROIs) to one value per donor? | (a) Individual changes with ROI and unit counts. (b) Also the mean change within each unit. | (a) first. If (b) follows, average ROI changes within a unit, then show units. Name the weighting on screen. | Compare in the inspector |
| **Figures.** Are the plots worth exporting? | (a) No export. (b) Save the current plot with its values. (c) Compose figure panels. | (b), for the trace and the comparison. See [what the plots lack](comparison.md#figures). | Save a figure |
| **Independent ROI.** Can a researcher overrule the size check? | (a) Keep only parent, exclude or pending. (b) Record a reviewed "no parent" decision. | (b). It changes `rois.csv` and the inventory, so settle it before project files must stay readable. The decision must be a saved field that a re-import carries forward. | Confirm an independent ROI |
| **Project files.** From when must a saved project stay readable? | (a) From 1.0. (b) From the first outside trial. | (b). Add a format version first and refuse a newer one with a clear message. Today an earlier build [drops what it does not know](../known-issues.md#limits-with-a-workaround) when it saves. Curation time is the costly thing to lose. | First use by a colleague |
| **Exact ties and rounding.** What should a count do when a sample sits at a threshold, or a clock offset moves a boundary by one rounding step? | (a) Document the [cases](../known-issues.md#numerical-edges). (b) Change the plateau rule so a coincident up and down crossing gives one cycle, and settle the other ties one at a time. (c) Compare within a stated tolerance. | (a) now. Then (b) for the coincident crossing, which drops a real pulse on integer data. (c) needs a tolerance with a measured basis. Each change follows the [method contract](methods.md) and the scientific-change procedure, with a manufactured case for each tie. | Publishing a count that sits at a threshold |
| **[Installation](#installation)** | (a) Wheels on PyPI with `uv tool install`. (b) conda-forge. (c) A bundled installer. | (a). Add (c) if a colleague cannot install the wheel. | First use by a colleague |
| **Credit and citation** | Authors, a citation file and an archive with a DOI. | None drafted. | Release 1.0 |

### Inferring the sampling interval

The current rule rounds each step to 0.0001 min. That hides small clock errors and
the rounding in exported times, and it [shifts most intervals](../known-issues.md#breaks-in-the-route).
A test on 30 December 2026 compared it with option (b), using 600 samples and groups
of steps within 5%.

| Clock | Current rule | Option (b) |
| --- | --- | --- |
| Regular, 15 s and 6 s | Exact | Exact |
| Regular, 2 s to 10 ms | Wrong by 0.1% to 20% | Exact |
| Regular, 1 ms and 0.1 ms | Refused | Exact |
| 1 s, written in minutes to 4 decimals | 1.002 s | 0.999997 s |
| 2 s with 20 ms jitter | 1.992 s | 2.0007 s |
| 2 s with 100 ms jitter | Refused | 2.010 s |
| 2 s with 10% of samples missing | 1.998 s | Exact |

Settle these before coding.

- **The tolerance.** It must join jittered steps and keep 2 s apart from 4 s. Give it
  a measured basis.
- **A tie between two steps** still needs a declared interval.
- **Tidy values.** A mean such as 0.999997 s gives a grid that misses the samples.
  Decide when to return the tidy value, and how the [grid](methods.md#rules) treats a
  small residual.
- **An existing test** expects exactly 15.0 s from steps of 15.0007 s and 14.9988 s.
  Decide whether that is a requirement or a side effect of the rounding.
- **Saved projects** store the interval. Decide whether reopening one keeps the old
  value, and say so where the user can see it.

### Installation

With the PyPI option a researcher installs uv with one command and OscarKit
with a second: `uv tool install "oscarkit[gui]"`. By default
[uv downloads Python](https://docs.astral.sh/uv/concepts/python-versions/)
when none is found. They start OscarKit by typing a command. A bundled
installer gives a double-click start and a menu entry. It costs a build per
platform, signing and notarization on macOS, and a larger download.
conda-forge suits labs that already use conda. [pyBOAT](sources.md#similar-tools)
ships installers, and its macOS users must bypass a warning. Until this is
settled, use the [local wheel instructions](../../docs/install.md).

## Parked ideas

Each waits for the event on the left. Nothing here is planned work.

### Comparison and hand-off

| When | Then consider |
| --- | --- |
| A repeated task is hard to finish from **Features** and the full export | A smaller workbook of selected features. Put values and identity first, then the evidence for each by key. Resolve field names against the saved configuration and record the row selection. A display filter must never define it silently. |
| Readers take a filtered table for the export's scope | Name the saved project and its full scope at the export command. Check single-result and project exports. |
| A support problem recurs and is hard to locate | Show the [shared diagnostic counts](../../src/oscarkit/desktop/results_model.py) that the model already computes. |
| A suspected bias between commensurate features is hard to judge in **Relationship** | A difference plot. |
| A question compares two readouts | A paired view of one feature across readouts, and the delay between their events. Match recording, ROI and window, check overlapping support and count missing pairs. See [what agreement can show](oscillations.md#two-readouts). |
| A question concerns events during a recording, a family of ROIs or simultaneous ROIs | Event plots over time, a linked view of a parent and its children, or ROI correlations. Shared drift also correlates, so correlation alone cannot establish synchrony. |
| A report needs to open one observation | A link to a recording, window and ROI. |
| Metadata must be numbers, or the unit field must persist | A column dictionary where the researcher declares identifiers, categories and measured units. Keep `001` distinct from `1`. Save the biological unit choice with it. |

### Measurement

| When | Then consider |
| --- | --- |
| A comparison might depend on a setting, or preview cannot answer how much | Repeat the comparison under each candidate setting. Threshold sweeps, waveform recurrence and the DPSS spectrum can follow. A sweep can reuse one prepared detector input. |
| An experiment needs peak change or cumulative response | [Transient responses](comparison.md#transient-responses), starting from a marked trace and expected results for a brief response, a dip and a gap. |
| Someone proposes a correction, a preset, a bridge width or guided smoothing for new projects | Name the question it answers and the timing error, missed pulse or extra pulse that would change its use. Compare on known signals, no-signal controls and representative recordings. For a correction, subtraction suits differences in ratio units and fractional change suits relative intensity. Keep bridges off unless selected. |
| A recording needs a fit or threshold the settings cannot express | Savitzky–Golay, spline or running-quantile baselines, prominence or hysteresis detectors, or more [plateau modes](methods.md#detectors). |
| A fractional change on a baseline near or below zero misleads someone | A status that flags it, or a minimum divisor setting. The anchored fit already computes the smallest absolute baseline level (`min_abs_level` in [`_baseline.py`](../../src/oscarkit/_baseline.py)) and nothing reads it. See the [known issue](../known-issues.md#easy-to-misread). |
| A recording has an uneven clock, or a rhythm whose period drifts | A Lomb–Scargle periodogram for uneven samples, or a time–frequency method such as pyBOAT. The spectrum now interpolates to a regular grid and assumes a steady period. Read the [unread sources](sources.md#numerical-methods) first. |
| Results are published, or a tool depends on exports from several versions | A version for each numerical rule. Until then the package version and source revision identify the code. |

### Import and curation

| When | Then consider |
| --- | --- |
| A voltage recording is long or sampled fast | Reading a binary acquisition format, display downsampling and measuring in chunks. Try one through [NumPy or CSV](../../docs/python.md#read-a-file) first. |
| Files arrive from another program | An explicit mapping first, then a [private recognizer](architecture.md#adding-a-source). A survey of other programs' export formats could precede it. |
| A project needs a ratio the instrument did not export, or units that differ | Ratios from two channels, or a declared conversion within the project. |
| Reopening files to change readouts costs substantial curation | Specify which settings and exclusions carry over to the new selection. |
| Trims often remove the long periods someone wants to measure | Show usable duration while dragging a bound. A 1–10 min target with two cycles needs 20 usable minutes. Trimming the reference segment from 22 to 18 min lowers its longest measurable period from 11 to 9 min. This count tests duration alone. |
| Adjacent exposures often need separating | **Split window**, as one undoable edit that keeps the protocol marks. Decide first how conditions, notes and exclusions divide. |
| A question needs the same samples in two windows | Overlapping windows, with the reuse visible in every comparison. |
| Notes and reasons are not enough to recall what was done | An "inspected" mark, review records or an edit history. |
| Parent links cannot express a distinction | Explicit ROI roles. |
| People edit settings files by hand in minutes | Entry units and exact decimal parsing. |

### Inspector and maintenance

| When | Then consider |
| --- | --- |
| Repeated saves slow a comparison of settings | A labelled earlier value beside one trace on the same samples. |
| People lose their place in the settings editor | Links to sections within a readout's tab before separate dialogs. |
| Marker totals obscure a protocol or get confused with cycle counts | Totals on hover. |
| Projects with different readout sets need consistent channel colors | Colors independent of readout order. |
| Another view needs a dialog that the main window owns | Give one component its opening, edits and cleanup, as the Settings menu does. |
| One slow workbook causes a noticeable pause | Time that read, then move it to a worker. Keep choices on the main thread. |
| A measured batch is too slow, or a project misses its opening budget | Parallel export by recording, a disk cache, or loading samples on first use. Profile a typical run and the slowest observation first. |
| A trace of tens of thousands of samples draws slowly | Display downsampling that keeps each pixel column's minimum and maximum, so a narrow peak stays visible. Draw from the library's arrays, and measure first. See [performance](../known-issues.md#performance). |
| People open a project from a read-only or shared folder | A read-only open that takes no lock and recovers no pending save. Every open now takes a write lock on `.oscarkit/lock`. |
| A second package wants to add methods | A plug-in registry. |
| The guides outgrow reading on GitHub | A documentation site built from `docs/`, with search and the [generated reference](../roadmap.md#now). |

## Out of scope

Image processing and ROI segmentation, spike sorting, acquisition control,
multi-user editing and study-specific reports.
