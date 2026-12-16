# Project Context

Purpose: compact, current context for safe work by human and agent contributors.
Read when: starting work, checking project intent or current reality, or deciding whether more documentation is justified.
Update when: the purpose, a current answer, the focus, a protected input, what later work depends on, or sharing intent changes; rewrite the affected part in place.

## Purpose and Useful Outcome

**What this project does**: The Python successor to the MATLAB toolbox
measures recurring activity in imaging time series. The optional desktop
uses the script API to display results, save decisions and resume work.
Planned batch runs will call the same calculation for each observation.

**Who uses the result and what useful outcome they need**: The biologist who
recorded the data needs to follow one region of interest (ROI) across exposures,
compare its readouts and see how trimming or processing changes a measurement.
Opening an Excel file and explaining one peak is the starter exercise.
A colleague using Python should recover the same samples, units, settings and result.

**What this builds on**: The [frozen MATLAB toolbox](../matlab/README.md)
provides the detector lineage. The later Python research prototype supplies
the numerical reference. An earlier MATLAB redesign supplies cases where an
import, edit or export can quietly change a result. Their reusable lessons and
executable checks live in the [porting guide](design/api.md#how-to-use-the-earlier-implementations).

**What version 1.0 must reproduce**: every per-observation measurement and
record of the prototype, under the prototype's own settings. Reproduction
comes first. Judge each redesigned structure, name or default against it.
The [reproduction target](design/reproduction.md) lists coverage, the
completion steps for a port and where the private reference lives.

## Current Reality

**Main materials and entry points**: Scripts open original and edited Excel files
or CSV, inspect source marks, infer the sampling interval and select the original
samples in a window. The shared headless calculation measures unsmoothed
peaks on that recording. The installed inspector and script can reproduce the
same event and export its source sample, units, settings and confirmation time.
The inspector and Python can save and reopen one recording with its named
windows, trim notes, settings and region exclusions.
[Starter walkthrough](../docs/getting-started.md), [import guide](../docs/import.md) and [peak guide](../docs/peaks.md)

**How a result or behavior is checked**: The [reference tests](../tests/test_peak_reference.py)
check the numerical values. The [inspector tests](../tests/test_inspector.py)
match the plotted landmarks to a script export. The [session tests](../tests/test_project.py)
check fresh-process reproduction, interruption, external changes and region
matches. The session and desktop checks pass from an isolated Windows wheel
installation. A separate Microsoft Excel save to `windows.csv` confirmed the
conflict path preserves the Excel edit and a copy of the draft. Installation
on a colleague's computer, macOS and Linux remains to be tried.

## Current Work

**Next task**: The user resolves the [vocabulary proposal](design/vocabulary.md).
Then do slice R1 in the [delivery order](#delivery-order). It restructures the
headless results and applies the resolved names once, without changing
any value. Plateau detection follows R2. Its checks stay as planned:
hand-counted high and low states, a constant high trace with zero
transitions, a censored first state and a gap.

**Lab trial**: Try the [saved-session walkthrough](../docs/getting-started.md#save-and-reopen-your-edits)
on a clean Windows lab machine. Observe where the researcher needs help to
install, open a recording or recover an edit. If Windows blocks a save, check
whether the message helps them reopen the project and find their intended
trim and exclusions. Treat projects saved before slice R2 as disposable,
because R2 changes the saved format. macOS and Linux trials remain open.

## Product decisions

| Decision | Reason |
| --- | --- |
| Use `oscarkit` locally. Confirm the name before the first public push. | Development can proceed with one import name. |
| Open original MetaFluor `.xls` and edited, ratio-only `.xlsx` files. Read surviving column labels and units. Offer positional mapping when labels are gone. Use the same mapping for CSV. | A colleague can open either file directly and see raw samples and protocol marks, with **Baseline** set to **None**. [Reader design](design/api.md#9-io) |
| Develop and verify measurements through the headless library. Scripts, exports and the desktop consume the returned values and reasons. | A plotted landmark and an exported value must refer to the same samples, units and settings. [Package responsibilities](design/api.md#3-package-layout-and-dependencies) |
| Keep the default minimum range and minimum reversal at zero. Let the researcher set an absolute floor in the detector signal's units. Defer automatic noise estimates and cohort or ROI threshold policies. | Quiet intervals can have different noise levels across readouts and ROI sizes. A positive floor can also suppress fit roundoff in simulations. [Amplitude guide](../docs/peaks.md#choose-a-minimum-amplitude) |
| Keep detector smoothing off by default. Offer a fixed cutoff and, as an explicit option, the prototype's spectrum-guided cutoff. | A noise-only segment can have a unique spectral maximum, so a guided cutoff is not a default. The prototype's measurements depend on it, and version 1.0 must reproduce them. |
| Reproduce the prototype's values before redesigning them. A changed value needs an intended difference with a manufactured case. | An adopter can switch only when its measurements are covered. [Reproduction target](design/reproduction.md) |
| Preserve exact, inclusive window membership. Use seconds and hertz internally and accept declared display and entry units. | Migration can compare the original sample indices. Two included windows cannot share a sample. [Window rules](design/api.md#46-windows-and-bounds) |
| Anchor a readout-specific sample exclusion to the recording. Apply a post-gap rule before selecting a window. | Trimming keeps the same affected samples and allows the other readout to remain usable. [Exclusion rules](design/api.md#47-exclusions-sample-exclusions-and-the-repair-footprint) |
| Build for one person saving a local project. Persist bounds, settings, scoped exclusions with reasons and notes. Save atomically and resume the session. | These records let a researcher recover an edit and reproduce a measurement. Formal reviews, signatures, reviewer queues and person-by-person audit history are deferred until a concrete request identifies who relies on them. [Session and save design](design/api.md#85-resuming-a-session) |
| Ship a writable, manufactured example through the installed package. | A lab member can use the same exercise on Windows, macOS or Linux, outside a source checkout. [Starter walkthrough design](design/workflow.md#the-starter-project) |

## Delivery order

Package development and testing take place in this checkout. Advance in
small headless ports using the [method checks](design/api.md#checking-a-numerical-port).
A working script can demonstrate each new result while desktop work continues independently.
Comparisons on experimental recordings stay with the project that collected them.

| Stage | Deliverable and check |
| --- | --- |
| S0. First reference | Captured the full periodic trace, a short window from it and a drift-and-noise control. The [reference cases](design/api.md#first-peak-reference) use the same settings and preserve original sample indices. |
| S2. Standalone Excel file to result | Verified on Windows with separate installed script and desktop environments. Both Excel layouts and CSV preserve the example's source marks and plotted landmarks. The inspector exports the same tables and manifest as the script for the same selection. [Working example](../docs/getting-started.md) |
| S3. First lab session | Python and the inspector reproduce the manufactured edit. The remaining checks are the lab walkthrough and the other supported platforms. |
| S4. Native samples and peak support | Implemented both support policies. The [two-pulse case](design/api.md#two-pulses-separated-by-a-gap) checks the default, the opt-in result, the reference and the missing crossing interval. |
| S4. Baselines, corrections and exclusions | Polynomial and quadratic-anchored filtered trends support both corrections and split fits. Checks cover gain at the transition, gaps, native membership, missing divisors and cycles that cross a repair. [Baseline guide](../docs/baseline.md) and [repair rules](design/api.md#47-exclusions-sample-exclusions-and-the-repair-footprint) |
| S4. Spectra and detectors | The [Hann spectrum and fixed bands](../docs/spectrum.md) preserve frequency, total power, bin-edge overlap and availability. A [fixed detector cutoff](../docs/peaks.md#smooth-only-the-detector-input) acts on each selected segment and preserves native event locations. |

### Next slices

Each slice lands in the shape that later methods use. R1 and R2 come first,
because plateaus, summaries, spectra and guided smoothing all attach to the
support result, records, settings and export they define. Each slice
finishes with the [completion steps](design/reproduction.md#how-a-method-port-is-completed)
and updates the [coverage table](design/reproduction.md#coverage).

| Slice | Deliverable | Check |
| --- | --- | --- |
| R0. Vocabulary | The user resolves the [vocabulary proposal](design/vocabulary.md). | The glossary records each resolved term. |
| R1. One composition, shared records | `analyze` computes the baseline, a support result, the optional reference spectrum, detector input and peaks once. Detector-neutral segment, event and cycle records store their resolved thresholds. Detector preparation is separate from detection. A status enumeration replaces free strings. One private module per method. Apply the resolved names. | Every existing known-answer, reference and inspector test passes with unchanged values. The prototype's peak, baseline and spectrum comparisons pass again. |
| R2. Settings and saved formats | Settings sections with a schema version, spectrum settings and a settings identity. Readout declarations with complete settings for each readout. A window condition label. Curation kept out of the numerical observation. Saved sample exclusions. A versioned export with a cycle table, counts by event kind and a column dictionary. A decision on recordings per project. | Settings and project round trips; export schema test; a reopened project reproduces both readouts with different corrections. |
| R3. Plateau detector | Plateau events, states and cycles on the shared records; known-state occupancy and its bounds. | Hand-counted states, a constant high trace, a censored first state and a gap; a captured reference; the prototype's comparison. |
| R4. Summaries | Sample accounting, raw level, baseline summaries, spreads and RMS variation, median size, dispersion, durations, slopes and separate rising and falling timing. | Known answers; the prototype's comparison. |
| R5. Spectrum completion | Named fixed bands from settings, relative primary power, support tiers, the adaptive peak, the DPSS sensitivity estimate and a spectrum table. | Known answers, including Parseval for each taper; the prototype's comparison. |
| R6. Guided detector input and agreement | The prototype's spectrum-guided cutoff as an explicit option, and event–spectrum agreement on the reference segment. | The noise-only control and known pulses; the prototype's comparison. |
| R7. After-gap exclusion rule | A saved rule that expands to sample exclusions on the full recording. | Re-import and trim keep the same affected samples. |
| R8. Reproduction check | The prototype converts a copy of its project and compares every covered column. Decide whether sweeps and recurrence are needed. | [Done when](design/reproduction.md#done-when) |

The desktop keeps its current features until R2 settles the shapes it
draws. Then rebuild it on a view model without Qt, which consumes only
returned results. Follow one ROI across exposures as the [first desktop task](design/desktop.md#implementation-priorities).
Compare serial batch with repeated single calls before adding a pipeline or
command-line interface. Profile representative workloads before optimizing.

At release, publish guides for working features. Test installed
distributions on the supported platforms. A downstream project can adopt a
pinned version when it covers that project's measurements.

Bring each method's assumptions and failure cases with its implementation.
Publish its definition, units and limits with its first working example.

## Scientific Work, Evidence, and Outputs

**Protected inputs**: The frozen MATLAB code in `matlab/` and the tag
`matlab-final`, which reproduce earlier analyses. The [manufactured peak reference](../tests/fixtures/peak_reference.json) records the prototype's behavior.

**What could make the result wrong even if the workflow completes or looks
plausible**: A port can diverge silently from the prototype, for example in the
window bounds rule, gap handling or support policy. Features can look plausible
from windows too short to support them. An unavailable value can be replaced by
a zero.

**Smallest useful check**: Run `uv run pytest tests/test_peak_reference.py`.
It compares the working detector with the captured landmarks, times, counts,
measurements and reasons for unavailable values on all three manufactured cases.

**Current findings and limits**: One complete pulse has a measurable height
in the short window. It supplies no interval between successive half-height
crossings in the same direction. The headless library measures unsmoothed
peaks on original samples or after polynomial or filtered baseline correction.
The [baseline guide](../docs/baseline.md) describes the choice between original
signal units and fractional change. Native clock, masked samples, zero
denominators and insufficient fit support have [known-answer tests](../tests/test_baseline.py).

**What later work depends on**: The Excel reader, script and inspector must
agree on the same original samples. The peak calculation reproduces the
saved landmarks, including the final censored maximum. The inspector and
export must consume those returned events and their recorded settings.
Each ported method reproduces the prototype under its settings, within the
[comparison tolerances](design/api.md#144-golden-comparisons-normalization-and-tolerances).
A restructuring slice leaves every reproduced value unchanged.

## Unresolved Questions

The headless ports can proceed under the [current product decisions](#product-decisions).
Reduce a disagreement with the prototype to a trace with an independently
known answer. Involve the recording scientist when the resolution changes
what a result means or which settings the lab should use.

| When | What to settle | Evidence to bring to the decision |
| --- | --- | --- |
| First proposed correction or repair preset | Recommend subtraction for differences in ratio units, or fractional change for relative intensity, when that matches the stated question. The researcher chooses the correction. | Show both results on the same trace. For a proposed repair width, measure the clean cycles on both sides and reject the cycle that crosses the repair. Keep repairs off unless selected. [Exclusion and repair rules](design/api.md#47-exclusions-sample-exclusions-and-the-repair-footprint) |
| Before slice R1 | Each decision in the [vocabulary proposal](design/vocabulary.md). Timing names need discussion: cycle duration, landmark interval, event and spectral period, and how a second timescale is named. | The conflicts table in the proposal and the current export columns. |
| When spectrum-guided smoothing is ported (R6) | Reproduce the prototype's cutoff exactly as an explicit option. Whether to recommend it for new projects stays open. Check invariance to signal units before relying on the prototype's fixed near-zero power tolerance. | The example in the [spectrum guide](../docs/spectrum.md) keeps its strongest frequency after scaling amplitude by $10^{-24}$. A 256-point Gaussian noise control (NumPy seed 2026, half-second sampling interval, band 2–10 cycles/min) also has a unique maximum. The four-times-frequency cutoff changes its peak count from 18 to 10. |
| First proposed lab preset | Which question the preset answers and what size of timing error, missed pulse or extra pulse would change its use. Change the new-project support default only if the extra stretches matter for that use. | Compare the candidate with existing settings on known signals and representative recordings. Show differences in measurements and availability. Keep the exact recipe when reopening an existing project. |
| First downstream script or frozen table | Which fields and rule versions that consumer will depend on. A stretch number is local to the calculation. The original sample index locates an event on its recording. | Reopen a saved example and reproduce the observation, units, native indices, settings, values and reasons before promising compatibility. Exercise an edited window to distinguish a changed result from the saved one. [Result identity](design/api.md#63-analyze-and-computation-identity) |
| First representative serial batch | Whether measured time or memory warrants caching or parallel work. | Compare the batch with repeated single calls, including unavailable results. Profile a typical run and the slowest representative observation before choosing an optimization. |
| First colleague's session | Which inspector change would help most, and whether installation needs a bundled launcher. | On clean Windows, watch a colleague open their usual Excel file, explain a pulse, follow one region through two exposures, trim, save and reopen. Repeat on macOS and Linux as machines become available. [Starter walkthrough](../docs/getting-started.md) |

Ask the originating project for a missing reference or a material discrepancy.
The untracked `.local/reference.md` says where it is and how to ask.
An adopter can test a pinned build on a copy when it covers the measurements
that project relies on. Confirm the package name before the first public push.
Settle credit, citation and distribution before publishing.

## Sharing and Reuse

An open-source library under the MIT license. Nothing is released or pushed
yet, and the `Private :: Do Not Upload` classifier blocks accidental uploads
to PyPI.
