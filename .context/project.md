# Project Context

Purpose: show what OscarKit can do, what to try next and what to preserve.
Read when: starting work or checking the current scope and evidence.
Update when: the purpose, current answer, focus, protected inputs, dependencies for later work or sharing intent change.

## Purpose and Useful Outcome

OscarKit measures oscillations in fluorescence imaging time series.
A biologist can follow one region of interest (ROI) across exposures,
record trims and exclusions with reasons, and inspect how processing
affects each value. A colleague using Python should recover the same
samples, units, settings and results from the saved project.

The [MATLAB toolbox](../matlab/README.md) supplies the detector lineage.
Use the [method contract](design/methods.md) to decide what each value
means and the [researcher's task](design/feature-scope.md#what-to-finish-first)
to decide what the inspector should show.

## Current Work

**Try [Relationship](roadmap.md#project-views) on a saved project.**
Can the reader tell when a discrepancy calls for an edit and when the
measurements describe different aspects of the signal? Identify the
observations and biological units behind one comparison before choosing
a [model contrast](design/workflow.md#cohort-results-and-models).

Prepare the [first-use exercise](roadmap.md#project-views) and
[reference guides](roadmap.md#after-the-desktop) alongside that trial.

## Current Reality

The [inspector](design/desktop.md#working-now) and scripts use the same
library for MetaFluor `.xls`, edited `.xlsx` and CSV recordings.

- Start with [one recording](../docs/getting-started.md) or
  [a folder of workbooks](../docs/import.md#start-a-project-from-excel-workbooks).
  **Traces** shows the samples, baseline, interruptions, detectors and reference
  spectrum. **Cohort** shows the draft's [protocol and metadata](../docs/import.md#check-a-cohort).
- **Features** and **Diagnostics** link saved measurements and counts to traces.
  The [full export](design/architecture.md#exports) includes more measurements.
  ROIs awaiting parent review have inventory entries and no feature rows.
- The folder trial found readout order, overlay fits, window adjustment,
  ROI highlighting and [parent review](../docs/import.md#check-roi-parents) usable.
  Checking suggested links still needs independently known ROI families.
  Navigation between results and traces felt responsive in the first project trial.
  The [benchmark](../tests/desktop/benchmark.md) measures desktop performance.

## Scientific Work, Evidence, and Outputs

**Protected inputs** include the frozen `matlab/` tree and `matlab-final` tag,
the [peak reference and nine detector captures](../tests/reference/README.md),
and the original recordings, settings and curation decisions of any project
used for comparison.

**Smallest useful check.** Run `uv run pytest tests/reference`.
The [record comparison](../tests/reference/test_detector_records.py) should
match thresholds, events, cycles, plateau states and supplementary extrema.
[Property tests](design/methods.md#invariants-for-property-tests) check sample
selection and detector behavior on generated signals.

**Evidence and limits.** On 29 December 2026 the [reopened project](../tests/integration/test_inspector_export.py)
showed [two pulses separated by a gap](../tests/reference/README.md#two-pulses-separated-by-a-gap)
and exported their peaks at native indices 2 and 7 as expected.
The [uneven pulse test](../tests/numerics/test_summaries.py) gave the expected
coefficients of variation for plateau cycles (1/3) and rising crossing
intervals (√2/5). These checks verify the calculations on manufactured
signals. Scientific use needs evidence for the intended signals and conditions.

- Watch for silent changes to bounds, gaps, support or values outside test coverage.
- One complete pulse can supply an amplitude without a crossing interval.
  Keep unavailable values distinct from measured zeros.
- [Pure noise can supply a spectral guide](design/decisions.md#questions-with-a-later-trigger).
  Spectrum-guided smoothing stays optional.
- A [count across conditions](../docs/compare-windows.md) accepts any repeat.
  Comparing particular switches can select different ROIs.
- A size check can miss a subregion or hold back a small independent ROI.

**What later work depends on** is agreement from sample selection through export.

- The reader, scripts and inspector select the same original samples.
- The peak calculation reproduces the captured reference, including the final censored maximum.
- Both detectors keep native sample indices and account for excluded spans
  in their cycles, state intervals and measured durations.
- The inspector and exports consume returned results and their recorded settings.
- Each measurement follows its [definition](design/methods.md#rules).
  Check that definition against independent answers. A saved output can
  repeat an error. Resolve discrepancies on a manufactured case before
  changing a rule or its expected result.
- Restructuring preserves sample membership, values and availability
  under the same settings and [comparison tolerances](design/methods.md#comparison-normalization-and-tolerances).

## Unresolved Questions

Choose [installation](design/decisions.md#installation) before the
[lab session](design/decisions.md#lab-session). First use on a colleague's
computer and lab trials on macOS and Linux remain open.
Ask the user about a missing reference or material discrepancy.

## Sharing and Reuse

OscarKit uses the [MIT license](../LICENSE). The user handles public pushes.
The `Private :: Do Not Upload` classifier guards against accidental PyPI uploads.
Settle credit, citation and distribution before a package release.
