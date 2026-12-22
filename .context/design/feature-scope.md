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
| Check a saved result | Use **Cohort** to check the design. Follow a **Diagnostics** count through **Features** to the trace. Switch between level, variation and timing. | Explain a measured zero, an unavailable value and an exclusion. Return to the same row. |
| Hand off a comparison | Start from the saved [inventory and feature rows](architecture.md#exports). Identify repeated windows and the observations available for the chosen measure. | Reconstruct one named comparison outside the inspector. Account for the unmatched observations. |

The first two routes [work in the inspector](desktop.md#working-now).
Use the [manufactured project](../../tests/desktop/README.md#compare-saved-features)
to try all three. Ask someone to find the observation that contributes a raw
mean but no spread. Then ask which ROIs support the first switch.
Record where they need help before adding another control.

**Where to stop adding views.** Once those tasks and the remaining
[desktop checks](../roadmap.md#project-views) work, proceed to the
[full-project comparison and handoff](../roadmap.md#after-the-desktop).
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

These are candidates for display. The [method contract](methods.md#availability-and-statuses)
defines what can be measured. A window chosen to represent sustained activity
can still contain drift, a transient or a break.

**Which group would earn a shortcut next?** Try cycle amplitude for repeated
comparisons of detected pulses. Try occupancy first to distinguish brief
from sustained high states. In a manufactured example, two waveforms have
the same 20 s mean peak crossing interval and mean peak amplitude of
2 arbitrary units (a.u.). Their high-state occupancies are about 26% and
75%. Ask which distinction matters before building either view. Detailed
shape measures remain available in the [export](architecture.md#exports).

## Which design to try

| Choice | Benefit | Cost or reason to reconsider |
| --- | --- | --- |
| Browse all export columns | Finds a known field quickly | The value and its evidence can scroll apart. Use the data dictionary for lookup. |
| Choose every column individually | Suits recurring specialist comparisons | Requires setup. Units or missing-value reasons are easy to hide. Revisit when users repeatedly combine the same fields. |
| **Show a few related values together** | Keeps level and variation in view. Selecting one determines which observations to count. | People may assume both share support. If the raw zero beside an unavailable spread confuses the count, try moving the second value into the row details. |

The [first trial](desktop.md#choosing-features-and-diagnostics) uses one
selector. The existing windows and inclusion decisions serve all four choices.
Consider a separate **mode** when the task changes what people must mark or
save. For example, [stimulus response](#how-big-was-the-transient) needs
two linked intervals. First check that those can coexist with the sustained
windows on the same recording.

A public catalog of display groups would tie scripts to a layout while it is still changing.
Use the existing column catalog and returned results. New calculations
belong in the library. If a script also needs the same selection of rows,
consider a shared selection function then.

## What to check before comparing spectra

Can a researcher tell which spectra can be compared? Try these questions on
**Traces** before adding a project table. Start with the unsmoothed corrected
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

### What a downstream script needs

1. Name the readout, ROI level, feature, direction of subtraction and any
   support restriction. For B minus A₁, match within recording and ROI.
2. Read the full [window order](workflow.md#protocol-order-in-recording-metadata)
   before filtering. Confirm which window represents each exposure. Preserve
   blank labels, repeats and exclusions. Flag absent or ambiguous exposures.
3. Join the inventory to features by recording, window, ROI and readout.
   Keep units, settings identity, revision and reasons. Count both sides
   available, first only, second only and neither. Retain the source rows.
4. Check [biological and experimental units](workflow.md#cohort-results-and-models),
   shared windows and whether condition can be separated from order.
   Specify weighting, model and contrasts in the downstream analysis.

The exported rows suffice to recover these IDs and explain each missing
side. The example has one window per exposure. If several windows describe
one exposure, establish that mapping before assigning a contrast.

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
