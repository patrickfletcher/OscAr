# From measurements to a comparison

Purpose: define a comparison between windows, the evidence that stays beside each value, and what OscarKit hands to a figure or a statistical model.
Read when: working on the comparison, choosing or grouping features, adding a cohort plot, or preparing data for a model.
Update when: the pairing rule, the comparison table, the evidence beside a feature or the boundary with modelling changes.

OscarKit pairs observations, subtracts them and explains every missing
side. A statistics package fits models. The [example script](../../docs/compare.md)
does this today for three features. The library and inspector
[come next](../roadmap.md#now).

## What a comparison is

One comparison takes one feature, one readout and one level of regions of
interest (ROIs). For each ROI it subtracts the first window from the second
window of the same recording.

1. **Match on recording, ROI and readout.** ROI names recur across recordings.
2. **Name both windows.** A condition can occur more than once, so a
   condition label alone cannot identify an exposure. A rule such as "the
   first A and the B that follows it" must resolve to window IDs that the
   reader can check. Report each recording where it finds none or several.
3. **Read the full window order before filtering.** Preserve blank labels,
   repeats and exclusions. One exposure can span several windows, so check
   the order against the recording notes.
4. **Keep every planned ROI** as both, first only, second only or neither.
   List ROIs awaiting parent review separately. Stop on a duplicate,
   missing or unexpected key.
5. **Subtract only comparable values.** The unit and settings identity must
   match. A measured zero is a value. Use the exported precision.
6. **A support flag qualifies a value and never removes it.** Show any
   minimum separately for each side.

### The case that catches a wrong pairing

In the [practice project](../../tests/desktop/README.md#compare-saved-features)
four ROIs share one donor. W1, W2 and W3 are A₁ → B → A₂. R1 is flat in A₂.
R2 is zero in A₁, so its constant baseline gives a zero divisor. In B, R3
is excluded and R4 has one brief excursion. Each cell lists the ROIs with a
value in every window the column names.

| Feature | A₁ and B | B and A₂ | A₁ and A₂ | All three |
| --- | --- | --- | --- | --- |
| Raw mean | R1, R2, R4 | R1, R2, R4 | R1, R2, R3, R4 | R1, R2, R4 |
| Corrected window spread | R1, R4 | R1, R2, R4 | R1, R3, R4 | R1, R4 |
| Mean crossing interval, peak detector | R1 | R2 | R3, R4 | None |
| High-state occupancy | R1, R4 | R2, R4 | R3, R4 | R4 |

R1's interval rises from 10 s to 20 s at the first switch. R2's falls from
20 s to 10 s at the second. Calling that a reversal would combine two
different ROIs. **Available in both** counts an ROI with a value in B and
*any* A, giving two ROIs and four rows. Counting donors gives one donor and
eight rows, including A values from R3 and R4 that support neither switch.

A second case has [pending parents and an exclusion](../../tests/integration/test_compare_windows.py).
An inner join there drops three inventory keys silently.

## The comparison table

This table is the contract between the library, the inspector, figures and
models. It has one row per recording, ROI, window pair and feature. The
example script writes this content today.

| Content | Why it stays |
| --- | --- |
| Recording, ROI, parent and readout; both window IDs and conditions | Finds each side's observation again |
| Feature, unit, both values and second minus first | The change is blank unless both sides have a value |
| Availability, with a reason for each side | Separates excluded, failed and unavailable |
| For timing: crossing direction, the minimum run and whether each side meets it | A short run or a changed direction can explain a difference |
| Recording metadata, such as donor | Groups ROIs by biological unit |
| Settings identity and project revision | Ties the row to one saved analysis |

**One gap to close first.** Each feature needs a stated source for its
blank. The column catalog explains availability in prose, such as "See the
timing and spread statuses", and names no single column. The inspector's
[results model](../../src/oscarkit/desktop/results_model.py) already pairs
each of its 14 features with a status and imports no Qt. Move that
mapping into the library so the comparison, export and inspector share it.

**Displays never define a comparison.** Columns, sorting, filters and a
followed count change the view alone. The full export keeps every planned
observation. Keep one row per observation separate from events, cycles and
frequency bins. Joining cycles to observations before summarizing gives
more weight to observations with more cycles.

## Which evidence stays beside a value

Features group by the question on screen. They can fail separately, so
count availability for each one.

| Question | Start with | Keep beside it |
| --- | --- | --- |
| Did the level change? | Raw mean | Retained samples and raw status. Check spacing and drift. Baseline correction can remove a sustained shift. |
| How much did the signal vary? | Corrected window spread, P95–P5 | Usable samples, segments and signal range. Eight high samples among 240 can leave a spread of zero. |
| How large were the pulses? | Mean cycle amplitude | Complete and rejected cycles, analyzed time, detector input and thresholds. One complete cycle can supply it. |
| How far apart were cycles? | Mean crossing interval | Direction, interval count, longest run and the minimum flag. One interval gives a mean. Two can give a standard deviation. |
| How much time was high? | High-state occupancy | Known and unknown time, bounds and thresholds. Censored states supply known time. |
| At what timescale did it vary? | Reference spectrum | Total power, fixed bands and the adaptive peak each need [different checks](#comparing-spectra). |

- **One excursion can supply a large amplitude** without evidence of
  repetition. In the practice project the largest amplitude has no interval.
- **Occupancy and cycle fraction differ.** Occupancy includes incomplete
  states at the edges. The mean up-to-down fraction weights each complete
  cycle equally.
- **Trough-to-trough time needs one cycle. A crossing interval needs two
  adjacent cycles.** Bounding troughs can be flat, so their times are less precise.
- **A failed harmonic match leaves the interval available.** Timing pooled
  across segments can disagree with timing on the reference segment.
- **Amplitude and interval can hide a change in duty cycle.** In a 20 s cycle
  between 1 and 3 a.u., five high samples starting 3 s into the cycle give an
  occupancy of 26%. Inverting the waveform gives 75%. Amplitude stays at
  2 a.u. and the interval at 20 s.
- **The reference segment can miss most of the variation** when a gap splits
  a level shift. Check that before summarizing a band.

### Comparing spectra

Check the sampling interval, duration, coverage, inserted points and
detrending before comparing two spectra.

| Question | What can mislead |
| --- | --- |
| Did total power change? | The Hann taper gives the edges less weight, so the same pulse contributes less there. Power has squared units. A change alone cannot identify a change in repetition. |
| Did power in a named band change? | A shorter window can leave the band unsupported while total power survives. Band power can be zero while its peak is unavailable. Show the denominator for relative power. |
| Which timescale dominated? | Noise can give a unique maximum. Check the search limits, resolution, edge flag, harmonics and reference timing. |

## Figures

Before adding a cohort plot, sketch the figure someone would present. Name
each axis, what one point represents and which points share an ROI,
recording or biological unit.

| Intended figure | One point is | Check |
| --- | --- | --- |
| Level or timing by condition | One ROI in one window | Keep repeats distinguishable. Label units separately from points. |
| Events during a recording | One event at its time | State the landmark and clock origin. Keep windows without events in the coverage. |
| One value per recording | A stated summary | Say how it weights ROIs and windows. Recordings can share a donor. |

**What the plots lack for a figure.** On 29 December 2026 the inspector was
rendered with eight manufactured recordings. The trace view, with its
baseline and event marks, is close to a usable panel. **By condition** puts
its ticks at data values such as 48.38 and 66.5 and does not connect repeats. No
view shows paired changes. No plot can be saved. A figure outside the
inspector also needs its units, exclusions, contributors and pairing without
hover text. The trace panel is the one that a statistics package cannot
readily rebuild, so it has the strongest case for export.

**Relationship** compares two features of one observation.

- A scatter plot keeps both measurements. A correlation can hide a twofold difference.
- Use one scale within a family of measurements and start timing at zero. A
  shared unit string alone can put unrelated fractions on one scale.
- Mark the returned harmonic match separately from equality. The test uses
  frequency, so equal distances in seconds can be different errors.
- Show one-sided values along their axis. A complete-pair plot of the
  practice project loses its largest pulse.

## Statistical models

A table that a mixed-effects model can use is part of the route. Fitting is
[still open](decisions.md#open-decisions).

**What the table lacks today.** `features.csv` has the condition, the window
start and every metadata field. The ROI parent is only in `inventory.csv`.
Exposure order must be derived from the window start. The biological unit is a
display choice that nobody saves.

**A missing interval carries information.** With a suitable minimum range, an
interval exists only where pulses repeat. Without one, noise supplies short
intervals, and a condition that stops the pulses looks like one that speeds them
up. In a test, 50 noise traces gave a mean of 17.7 s against 60 s for the pulses. If a condition stops the pulses in some ROIs, the rest can look
unchanged. Model whether there was a value, or whether the trace
[supports an oscillation](oscillations.md), before the timing of those that do.

**Hand over all observations, not only pairs.** The comparison table keeps a
one-sided value but cannot give it a change. A mixed-effects model can use
incomplete cases ([Yu et al.](sources.md#mixed-effects-models)). Give the analyst
`features.csv` with its inventory, and use the comparison table to check
the fitted contrast.

**What the design supplies.** Keep donor and recording IDs. Use (recording,
ROI) and (recording, window) as separate keys, because an ROI recurs across
windows and several ROIs share a window. Preserve exposure order. Check
which combinations occur and whether condition can be separated from order
or batch. An ID count cannot identify the experimental unit or establish
independent replication.

For example, one donor supplies two recordings, each with two top-level ROIs
and **Low → High → Low**. One readout gives 12 planned observations, four
recording-specific ROIs, six recording windows and one donor.

**Where the numbers in [Plan your study](../../docs/plan.md#more-donors-help-more-than-more-cells)
come from.** Each donor supplies one change per cell. The standard error is
√(5²/donors + 10²/all cells) seconds, for normal variation with a standard
deviation of 5 s between donors and 10 s between cells. A simulation on
31 December 2026 agreed to within 0.03 s. A second one had no true change
and 20,000 experiments, each with 3 donors and 40 cells from each. A one-sample
*t*-test on the cells gave p < 0.05 in 52% of them. The same test on donor
means gave 5%.

**What a fit owes its reader.** [Reporting guidance](sources.md#mixed-effects-models)
asks for more than an estimate:

- the software and version, and the model equation;
- the number of observations and of each sampling unit;
- cleaning, exclusions and transformations, and whether assumptions held;
- how models were chosen, every model compared and any that failed to converge;
- each fixed effect with its standard error or confidence interval, and the
  method behind any p-value;
- every random-effect variance and correlation, and a measure of fit;
- the analysis script and, where possible, the data.

OscarKit can supply the second and third items for its own part. The rest are
the analyst's choices, which is why the
[recommendation for 1.0](decisions.md#open-decisions) leaves the fit outside. If OscarKit ever shows
a fit, keep that report with it, along with its source revision and the
observations it used or omitted. If the project has moved to another revision,
label the fit as describing earlier data. A display filter cannot change a fit.
A field has no permanent role as a fixed or random effect.

## Transient responses

This is a possible future method. A sustained window can omit the response
that precedes it. Two triangles rise 4 a.u. above the same level, over 8 s
and 16 s. The area doubles from 16 to 32 a.u.·s while a later raw mean can
stay the same. A dip can cancel a rise in a signed area.

| Approach | Cost |
| --- | --- |
| Compare means of existing windows | Loses the early peak. A sample mean weights irregular samples equally. |
| Split ordinary windows at the switch | Changes the samples for every ROI and shortens timing and spectral support. Windows cannot share samples. |
| Link a reference and a response interval to one switch | Preferred. Needs its own identity, bounds, inclusion and sample exclusions. |

Distinguish the protocol mark, the solution's arrival and the trimmed window
start. Choose the origin, reference level, direction, duration and signed or
positive area. A baseline fitted within the response cannot recover an earlier
level. Try the triangles, a dip then a rise, irregular samples and a gap over
the peak, using elapsed time for area. Specify which incomplete measurements
stay unavailable and how to report observed time.
