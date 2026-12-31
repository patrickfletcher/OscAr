# Project Context

Purpose: state the goal, how far the route to it works today, and what to preserve.
Read when: starting work or checking the current scope and evidence.
Update when: the goal, a stage of the route, the current focus, protected inputs, dependencies for later work or sharing intent change.

## Purpose and Useful Outcome

**Goal.** A biologist takes recordings of a signal over time, such as calcium
imaging or voltage, from the acquisition folder to a comparison between
conditions that they can defend. They open, curate, measure, explore and
compare in one application, without writing code. The route ends with a
statistical model of the comparison, or with a table that is ready for one.
A colleague using Python recovers the same samples, units, settings and
results from the saved project.

**What it measures.** OscAr began as an *Oscillation Analyzer*, and "does it
oscillate?" and "how many oscillate?" remain leading questions. Many traces
respond to a condition without an oscillation that can be timed. OscarKit
therefore reports level, variation, time in the high state and the spectrum
beside cycles and their timing. Today it supplies the evidence for an
oscillation and leaves the judgement to the reader. [Helping with that
judgement](design/oscillations.md) is planned work. The public account is
[What OscarKit measures](../docs/measurements.md).

Work belongs on the [roadmap](roadmap.md) if it closes a break in this
route, or makes the route easier to trust or to install.

| Stage | Works today | Missing for the goal |
| --- | --- | --- |
| Open | MetaFluor `.xls`, edited `.xlsx` and CSV files, singly or by folder. Protocol marks start the windows. | The inspector names an unrecognized signal **ratio**. A voltage needs a mapping file, and several such recordings need Python. The [sampling interval](known-issues.md#breaks-in-the-route) is read inexactly. |
| Curate | Trims, conditions, metadata, ROI parents, and exclusions with a scope and reason. Edits are undoable and saved together. | A small independent region of interest (ROI) [cannot be confirmed](known-issues.md#breaks-in-the-route). |
| Measure | Baseline, two detectors and a reference spectrum, with live preview. The [method contract](design/methods.md) defines every value. | |
| Explore | **Features** and **Diagnostics** follow each value, blank and count to its trace, and show each value by condition. | One answer to ["does it oscillate?"](design/oscillations.md), with its evidence |
| Compare | An [example script](../docs/compare.md) pairs windows for 3 of the 14 features in the inspector. | [The comparison](design/comparison.md) in the library and the inspector. Plots cannot be saved. |
| Model | `features.csv` has one row per observation, with its condition and metadata. | A [checked hand-off](design/comparison.md#statistical-models) to a mixed-effects model. Whether OscarKit also fits one is [open](design/decisions.md#open-decisions). |

On 29 December 2026 the built package ran from saved project to comparison
in a clean Windows environment, on eight manufactured recordings. Python
created the project and the script made the comparison.

## Current Work

**Read the sampling interval exactly**, because it changes spectral values. Then
build the comparison into the library and show it in the inspector.
The [roadmap](roadmap.md#now) lists what else is ready, what waits and why.

## Scientific Work, Evidence, and Outputs

**Protected inputs** are the frozen `matlab/` tree and `matlab-final` tag,
the [peak reference and nine detector captures](../tests/reference/README.md),
and the original recordings, settings and curation decisions of any project
used for comparison.

**What later work depends on** is agreement from sample selection through export.

- The reader, scripts and inspector select the same original samples.
- The peak calculation reproduces the captured reference, including the final censored maximum.
- Both detectors keep native sample indices and account for excluded spans
  in their cycles, state intervals and measured durations.
- The inspector and exports consume returned results and their recorded settings.
- Each measurement follows its [definition](design/methods.md#rules). Check
  a definition against an independent answer, because a saved output can
  repeat an error. Resolve a discrepancy on a manufactured case before
  changing a rule or its expected result.
- Restructuring preserves sample membership, values and availability under
  the same settings and [comparison tolerances](design/methods.md#comparison-normalization-and-tolerances).

**Smallest useful check.** Run `uv run pytest tests/reference`.
The [record comparison](../tests/reference/test_detector_records.py) should
match thresholds, events, cycles, plateau states and supplementary extrema.

**Evidence and limits.** The checks verify calculations on manufactured signals.

- A reopened project shows [two pulses separated by a gap](../tests/reference/README.md#two-pulses-separated-by-a-gap)
  and exports their peaks at native indices 2 and 7.
- The [uneven pulse test](../tests/numerics/test_summaries.py) gives the expected
  coefficients of variation for plateau cycles (1/3) and rising crossing intervals (√2/5).
- The comparison script recovers the known changes of +10 s and −10 s in
  [two different ROIs](design/comparison.md#the-case-that-catches-a-wrong-pairing).
- Scientific use needs evidence for the intended signals and conditions.
  No settings preset has that evidence yet.

**How a result could be wrong while looking right.** Bounds, gaps, support
or values can change silently outside test coverage. A comparison can pair
different ROIs or different repeats of a condition. See
[what is easy to misread](known-issues.md#easy-to-misread).

## Sharing and Reuse

OscarKit uses the [MIT license](../LICENSE). The user handles public pushes.
The `Private :: Do Not Upload` classifier guards against accidental PyPI uploads.
Settle credit, citation and distribution before a package release.
