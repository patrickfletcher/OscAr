# Which measurements belong together?

Purpose: choose which research questions need space in the inspector, which the library already answers and which need new work.
Read when: choosing a feature group, comparing interface designs or considering a new measurement or contrast.
Update when: a task changes priority, an example changes the design or a proposed boundary is settled.

**Proposal for the first handoff.** Follow one region of interest (ROI)
across exposures. Explain a change in level, variation or timing. Find the
observations behind the comparison and recover them in Python, including
reasons for missing values.

Use the inputs a question needs to decide where it belongs.

- **One window.** Show a few related [measurements](#how-to-group-features)
  and their support. Count availability separately for each value.
- **Several saved observations.** [Match the rows](#which-observations-support-a-contrast)
  in a script first. Check the design before adding a comparison control.
- **Samples outside the curated window.** A [transient response](#how-big-was-the-transient)
  needs its own intervals. Treat it as a future method.

## What to finish first

| Task | Shortest useful route | Where to stop |
| --- | --- | --- |
| Inspect a recording | Open **Traces** without setting up a cohort. Check the clock, readouts and protocol. Trim a window across ROIs. Inspect the processing, events, states or spectrum on the samples used. | Explain one value from its trace and recover the same samples after saving. |
| Explore saved results | Start with **Features**. Compare related values across windows. Select a value to see its support or follow its count to **Diagnostics**. | Spot a change, explain a measured zero and recover a missing value's reason without losing the comparison. |
| Investigate a count | Start with **Diagnostics**. Follow a count to its recordings, observations and traces. | Identify what contributed, including exclusions. Return to the same rows. |
| Hand off a comparison | Start from the saved [inventory and feature rows](architecture.md#exports). Identify repeated windows and the observations available for the chosen measure. | Reconstruct one named comparison outside the inspector. Account for the unmatched observations. |

The [inspector trial](desktop.md#choosing-features-and-diagnostics) favored
related values with details on demand. **Traces** remains the entry for one
recording. **Cohort** shows its place in the design. The inspector and
[worked example](../../docs/compare-windows.md) agree on the observations
behind each switch. The remaining question is whether a reader can
distinguish those observations from the [count across conditions](#which-observations-support-a-contrast).

**Where to stop adding views.** Once those tasks and the remaining
[desktop checks](../roadmap.md#project-views) work, proceed to the
[documentation pass and handoff](../roadmap.md#after-the-desktop).
Keep the complete [version 1.0 reproduction target](reproduction.md#the-requirement)
in the library and exports. Add another shortcut before release only for
a specific task that remains hard to complete.

## How to group features

Group by the question on screen. In the [library](architecture.md#results),
group values that share an availability rule. These groupings can differ.
For example, raw mean and corrected spread are useful side by side.
Fractional change can fail at every sample while the raw mean is zero.

| Question | Value to start with | Evidence to keep beside it |
| --- | --- | --- |
| Did the level change? | Raw mean in the readout's units | Retained sample count and raw status. Each sample gets equal weight. Check spacing and drift. Baseline correction can remove a sustained shift. |
| How much did the signal vary? | Corrected window spread, the 95th minus the 5th percentile (P95–P5) | Corrected units and status, usable samples before segment selection, segment count and signal range. Eight high samples among 240 can leave a spread of zero. |
| Does the reference segment represent the window? | Reference P95–P5 and root-mean-square variation | Reference bounds, runs and native sample count. Inspect a level shift across a gap. Both measures can survive an unavailable spectrum. |
| How large were the pulses? | Mean cycle amplitude for one detector | Accepted and rejected cycles, analyzed time, detector input and thresholds. One complete cycle can supply amplitude. |
| How far apart were successive cycles? | Mean crossing interval in seconds | Crossing direction, interval count, longest run and minimum flag. A single interval gives a mean. Two intervals can give a standard deviation. |
| How much time was high? | High-state occupancy | Known and unknown time, bounds and plateau thresholds. Censored states can supply known time. Complete state widths and cycle fractions answer different questions. |
| At what timescales did variation occur? | [Reference spectrum](#what-to-check-before-comparing-spectra) | Separate total power, fixed bands and the adaptive peak. Each needs different checks. |

The [method contract](methods.md#availability-and-statuses)
defines what can be measured. A window chosen to represent sustained activity
can still contain drift, a transient or a break.

**Steady-state trial.** The [editable bundles](../../docs/peaks.md#choose-a-bundle)
keep these distinctions visible without changing the measurement settings.

| Choice | Reason | Limit to check |
| --- | --- | --- |
| Put mean peak amplitude in two bundles | It connects variation in the whole window to accepted cycles. | A single excursion can supply a large amplitude without any evidence of repetition. |
| Start with high-state occupancy | The question concerns time high during the observation. Known time includes censored states. | For a typical complete cycle, add the mean up-to-down fraction. Check unknown time and the threshold settings. |
| Compare troughs and crossings | One complete cycle gives a trough-to-trough time. Corresponding crossings in adjacent cycles need more support. | The peak detector's crossing interval uses slopes. Bounding troughs may be flat. A mean interval between maxima would need its own definition and checks. |
| Attach harmonic matches to reference intervals | Timing pooled across segments can disagree with timing on the segment used for the spectrum. A failed comparison still leaves the interval. | Check the actual search limits, coverage and edge flag. Agreement with spectrum-guided detection uses shared evidence. |

Leave reference spread, root-mean-square variation and fixed bands in the
export until the task needs them. A gap can put most variation outside
the reference segment. Check that case before choosing a band summary.

In a manufactured sequence of 240 samples at 1 s intervals, switch between
1 and 3 arbitrary units (a.u.) every cycle of 20 s. Use five high samples
starting 3 s into each cycle, then invert the waveform. Mean peak amplitude stays at
2 a.u. and mean peak crossing interval at 20 s. High-state occupancy changes
from about 26% to 75%. A plot of amplitude against interval hides this
difference. Following one ROI across windows makes it visible.

## Which design to try

| Choice | Benefit | Cost or reason to reconsider |
| --- | --- | --- |
| One feature surrounded by support and IDs | Explains one count well | The first timing table required switching views to compare timing with level. Keep the detail available for the selected value. |
| Separate tables and plots | Each can fill a small screen | Independent choices of rows or features can make them disagree. Try this if a linked plot leaves too little space for the values. |
| **One Features view with optional plots** | Sort a few value columns. Compare the same observations visually. Follow a point or a cell to its trace. | A plot can hide rows. Show the counts and retain the table as a way to find every observation. |

The [desktop trial](desktop.md#choosing-features-and-diagnostics) separates
**which features are visible** from **which value to explain**.
Use [By condition](../../docs/peaks.md#compare-observations-by-condition)
to compare individual observations and **Window order** to recover exposure
order. A plot per feature for one ROI could help if switching loses that order.

### Which observations would a figure show?

Before choosing a cohort plot, sketch the figure someone would present.
Which quantity is on each axis, what does one point represent, and
which points belong to the same ROI, recording or biological unit?

| Intended comparison | What to draw | What to check |
| --- | --- | --- |
| Level or timing by condition | One window value per ROI. Keep the order of repeated exposures available. | Label which observations support each switch. Keep biological unit counts distinct from point counts. |
| How events change during a recording | One event per point, with its recorded time and the window condition. | State the landmark and clock origin. Retain windows without events in the coverage summary. A window with many events contributes many points. |
| One value per recording | Use a recording quantity or an explicitly chosen summary over ROIs and windows. | Record how the summary weights observations. A recording can share a biological unit with another recording. |

During exploration, link marks to their rows and traces. A figure for a
talk or paper must also explain units, exclusions, contributors and pairing
without hover text. Test one intended figure before generalizing axis choices.

[Relationship](../../docs/peaks.md#compare-two-features) compares two
features of the same observation. Sharing a row does not guarantee that
the features used the same samples. The first comparison uses a reference
crossing interval because the window interval can pool several segments.

| Choice | Reason |
| --- | --- |
| Start with a scatter plot | A point shows both original measurements. A single correlation can hide a twofold difference. A difference plot would help investigate a suspected bias in commensurate measurements. |
| Use the same scale within a family of measurements | Equality is easy to locate. Start timing comparisons at zero so small deviations on a single rhythm do not span the plot. A shared unit string alone can put unrelated fractions on one scale. |
| Mark the returned harmonic match separately from equality | The [test](methods.md#timing-and-agreement) uses frequency and the native span. Equal distances in seconds can represent different errors. A fixed band around the diagonal could misclassify observations. |
| Show X only and Y only beside the measured axes | A complete-pair plot can hide the very observation that needs inspection. Keep neither, exclusions and failures selectable separately. |

In the [practice project](../../tests/desktop/README.md#compare-saved-features),
9 of 12 observations supply mean peak amplitude. Only 8 also supply a mean
peak crossing interval. Those 8 occupy just three visible positions.
The **largest** mean amplitude belongs to R4 in B. Its one complete cycle
supplies no interval. Two other measured observations supply neither value
and one is excluded. A scatter plot alone loses the largest pulse.

**Test before adding controls.** Find that pulse by amplitude. Explain
its position when switching to spectral period and reference crossing
interval. Check one disagreement on the trace. Distinguish an issue with
the measurement settings from an artifact with a specific exclusion reason.
Spectrum-guided smoothing makes agreement dependent evidence.

### What should a selection change?

| Choice | What to retain |
| --- | --- |
| Measure | The saved revision, curation and processing settings determine the [results](architecture.md#results). Changing them requires fresh results. |
| Explore | The question chooses initial columns. The user controls columns, axes, sort and filters. A diagnostic count narrows the view temporarily. |
| Deliver selected features | Resolve the requested field names against the saved configuration. Keep all planned observations in the stated scope. Name any narrower row selection explicitly. |
| Compare or model | Specify eligible rows separately for each response, including matching, exclusions and any minimum. Preserve the contributing keys and reasons for omissions with the result. |

Keep the [complete export](architecture.md#exports) available to scripts.
Keep one row per observation separate from segments, cycles, states,
intervals and frequency bins. Joining every cycle to an observation
before summarizing would give more weight to observations with more cycles.

Try a smaller workbook alongside it. Put values and just enough identity
to distinguish rows first. Link them by key to evidence for each field,
observation metadata, definitions and source revision. Keep machine-readable
field names, original units, settings identity and full precision in the
accompanying data. A percentage can display a stored fraction.

Use the configured column catalog for field names and definitions.
Its group labels and prose cannot reliably identify all supporting
fields. For example, a peak amplitude needs accepted cycles, while a
mean interval also needs adjacency.

**What a script could recover.** A local trial recovered selected CSV
files exactly for ten fields across two manufactured projects. It kept
the field order, evidence fields, readout, settings identity, revision
and row selection. The manifest supplied baseline processing status and
the minimum interval count. The fit status alone misses a zero divisor.
Those projects had a feature row for every inventory key.
[Pending parent decisions](#what-a-downstream-script-needs) break that assumption.

Try sharing that field-to-evidence mapping between the library and
inspector before defining a new output format. Keep the editable sets
in the interface. Reject a mismatched revision when reproducing a result.
To reuse the same fields on another project, check them against its own
catalog, units and settings, then record that selection separately.

Keep a future [model result](workflow.md#cohort-results-and-models) linked
to its own comparison. A plot filter cannot define that analysis. Consider
a separate **mode** when a question changes what people must mark or save.
[Stimulus response](#how-big-was-the-transient) needs two linked intervals.

## What to check before comparing spectra

Can a researcher tell which spectra can be compared? Try these questions on
**Traces** alongside [Spectrum and timing](../../docs/peaks.md#compare-the-spectrum-with-the-detectors).
Start with the unsmoothed corrected
signal on the reference segment. Check the sampling interval, duration,
coverage, native and grid counts, adjusted times, inserted points and detrending.

| Question | Comparison to try | What the display must explain |
| --- | --- | --- |
| Did total power change? | Move the same brief pulse from the middle to an edge. Compare with root-mean-square variation on the reference segment. | The Hann weighting gives the edge less influence. Power has squared corrected units. A change in power alone cannot identify a change in repetition. |
| Did power in a named band change? | Hold band edges fixed. Shorten the window, then try a flat signal of sufficient duration. | Check resolution, cycles at the lower edge, support tier and samples per cycle at the upper edge. Total power can survive an unsupported band. Band power can be zero while the peak and relative power are unavailable. Show the denominator for relative power. |
| Which timescale gave the largest density? | Compare the same target on different durations, a harmonic and [noise](../../tests/numerics/test_spectrum.py). | Show the actual search limits, resolution and edge flag. A unique maximum can occur in noise. Check the harmonic and reference timing before interpreting agreement, especially with spectrum-guided smoothing. |

Stop when the reader can explain each discrepancy or name the missing
information. Fix that gap before adding controls. The
[spectrum rules](methods.md#spectrum-availability) define availability.
Recommending a band or smoothing rule needs evidence for its intended use.

## Which observations support a contrast?

In the [practice project](../../tests/desktop/README.md#compare-saved-features),
four ROIs share one donor. W1, W2 and W3 represent A₁ → B → A₂.
R1 is flat in A₂. R2 stays at 0 counts in A₁, so the constant baseline
fit gives a zero divisor. In B, R3 is excluded and R4 has one brief excursion.
Each cell lists ROIs with values in **all windows named by that column**.

| Measure | A₁ and B | B and A₂ | A₁ and A₂ | All three |
| --- | --- | --- | --- | --- |
| Raw mean | R1, R2, R4 | R1, R2, R4 | R1, R2, R3, R4 | R1, R2, R4 |
| Corrected window spread | R1, R4 | R1, R2, R4 | R1, R3, R4 | R1, R4 |
| Mean crossing interval, peak detector | R1 | R2 | R3, R4 | None |
| High-state occupancy | R1, R4 | R2, R4 | R3, R4 | R4 |

For the peak detector, [Available in both](../../src/oscarkit/desktop/diagnostics_view.py)
counts IDs with a mean crossing interval in B and **any** A. The choice
of ID changes which rows open.

- Counting ROIs gives two IDs and four rows. Only R1 supplies B minus A₁.
  Only R2 supplies A₂ minus B. No ROI supplies both switches.
- Counting donors gives one ID and eight rows. That donor contributed
  values in both conditions. Its qualifying rows include R3 and R4,
  which supply only A values.

R1's mean crossing interval increases from 10 s to 20 s at the first switch.
R2's decreases from 20 s to 10 s at the second. Calling that a reversal
within one ROI would combine two different ROIs. A₂ minus A₁ compares the
two A windows. R3 can contribute despite the exclusion in B.

**Design implication.** Opening a count used to leave only the row total
beside the condition names and measure. Keep the ID count and repeat rule
visible there. [Offscreen checks](../../tests/desktop/README.md#compare-saved-features)
matched the keys, values and reasons for the three example features after
reopening and exporting with a filter. This supports keeping the full export
while testing whether the caption is clear to a reader.

### What a downstream script needs

1. Name the readout, ROI level, feature, direction of subtraction and any
   support restriction. For B minus A₁, match within recording and ROI.
2. Read the full [window order](workflow.md#protocol-order-in-recording-metadata)
   before filtering. Confirm which window represents each exposure. Preserve
   blank labels, repeats and exclusions. Flag absent or ambiguous exposures.
3. Start with [the full inventory](architecture.md#exports). Match the
   manifest and feature rows by recording, window, ROI and readout.
   Check for duplicate, unexpected or missing keys and inconsistent settings.
   Account for pending ROIs before splitting the remaining rows by ROI level.
4. For each feature, count both values available, first only, second only
   and neither. Keep both source keys, units, settings identity, revision
   and reasons. Subtract only comparable values from the same ROI and readout.
   Keep a measured zero. Show any minimum run requirement separately.
5. Check [biological and experimental units](workflow.md#cohort-results-and-models),
   shared windows and whether condition can be separated from order.
   Specify weighting, model and contrasts in the downstream analysis.

**Two checks for the reader.** The [worked example](../../docs/compare-windows.md)
recovers the two switches above from the inventory, feature table and
manifest. It uses one window per exposure. Multiple windows in one exposure
need an explicit mapping before comparison.

For a second manufactured case, give two recordings the same three
window IDs and four ROI IDs, with one readout. Use square boxes for
R1 to R4 with sides of 100, 90, 40 and 30 px respectively.
Link R4 to R1 in both recordings. Link R3 to R2 in one recording and
leave R3 pending in the other. Exclude R2 in one window of one recording.
Reopening and exporting gave the expected 24 inventory rows and 21 feature
rows. Nine feature rows belong to children. The 12 top-level rows include
the explicit exclusion.

Earlier scripts rejected that export because they required equal key sets.
An inner join would silently drop the unmatched rows. The
[example and its tests](../../tests/integration/test_compare_windows.py)
check the full inventory against the manifest before selecting either level.
The three pending keys carry `parent_review` in the inventory and manifest.
They have no feature rows. [Explicit exclusions](../../tests/integration/test_project_export.py)
retain rows with reasons and blank measurements. A missing feature row
without a pending decision needs investigation.

## How big was the transient?

A sustained window may deliberately omit the response. Two triangular
excursions rise 4 a.u. above the same pre-stimulus level. One spans 8 s
and the other 16 s. The area under the curve (AUC) relative to that level
doubles from 16 to 32 a.u.·s. Both can leave the same later raw mean.
A dip can cancel a rise in signed AUC.

| Approach | What it buys | What it costs |
| --- | --- | --- |
| Compare means of two existing windows | Answers a sustained level question with saved observations | Loses the early peak and its time course. A sample mean gives equal weight to irregularly spaced samples. |
| Split ordinary windows around the switch | Reuses curation for disjoint intervals | Changes the samples for every ROI and can shorten timing and spectral support. [Windows cannot share samples](methods.md#sampling-interval-windows-and-segments). |
| **Try separate intervals linked to one switch** | A pre-stimulus reference and a response interval can use the source clock independently of later trims | Needs explicit identity, bounds, inclusion and sample exclusions for both intervals. Test on paper before changing project files. |

Start when a specific experiment needs peak change or cumulative response.
Distinguish the protocol mark, any measured solution arrival and the trimmed
window start. Choose the time origin, pre-stimulus level, direction, response
duration and signed or positive area. A baseline fitted within the response
cannot recover an earlier level. The reference segment supplies the spectrum.

Try the triangles, a dip followed by a rise, irregular sample times and a
gap over the peak. Use elapsed time for area. Specify which incomplete
measurements stay unavailable and how to report observed time. Stop when
the lab can choose between the definitions and predict those cases, or
record the unresolved choice. Keep latency and recovery criteria separate.

## When to seek another opinion

Use the [lab session](decisions.md#lab-session) to find the first point
where someone needs help. Convene a small group only if a disagreement
would change the method or what the project must save. Use the same case.

- Ask whoever recorded the trace to mark the intervals and explain the intended comparison.
- Ask whoever will analyze the export to recover the contributing rows and name the experimental unit.
- Ask someone familiar with the method for a signal that would give the same number but a different interpretation.

Compare the samples, rows and conclusions. If only the label caused the
disagreement, change the label. If the intended quantities differ, keep
both definitions visible until the scientific question selects one.
