# Project Context

Purpose: compact, current context for safe work by human and agent contributors.
Read when: starting work, checking project intent or current reality, or deciding whether more documentation is justified.
Update when: the purpose, a current answer, the focus, a protected input, what later work depends on, or sharing intent changes; rewrite the affected part in place.

## Purpose and Useful Outcome

**What this project does**: It replaces the MATLAB OscAr toolbox with a Python
library and an optional desktop application. Both measure recurring activity in
imaging time series through one programming interface.

**Who uses the result and what useful outcome they need**: Researchers who
analyze fluorescence time series from many regions of interest (ROIs). They
need to see which samples, baseline and events account for each measurement.
They need features exported with units, settings, exclusions and provenance.

**What this builds on**: The [frozen MATLAB toolbox](../matlab/README.md),
including its peak and plateau detectors, and a Python prototype developed
inside a private research project. The prototype is the behavioral reference
for the port; it is not published.

## Current Reality

**Main materials and entry points**: Scripts open original and edited Excel files
or CSV, inspect source marks, infer the sampling interval and select the original
samples in a window. The shared headless calculation measures unsmoothed
peaks on that recording. The installed inspector and script can reproduce the
same event and export its source sample, units, settings and confirmation time.
[Starter walkthrough](../docs/getting-started.md), [import guide](../docs/import.md) and [peak guide](../docs/peaks.md)

**How a result or behavior is checked**: Tests and pre-commit hooks run locally.
The CI workflow has not run, because nothing is pushed yet.

## Current Work

**Current focus**: Implement the first local save in this repository using the
manufactured starter. The [saved-session cases](design/workflow.md#saving-decisions)
cover a scoped edit, an interrupted save and re-import with reordered regions.

## Product decisions

| Decision | Reason |
| --- | --- |
| Use `oscarkit` locally. Confirm the name before the first public push. | Development can proceed with one import name. |
| Open original MetaFluor `.xls` and edited, ratio-only `.xlsx` files. Read surviving column labels and units. Offer positional mapping when labels are gone. Use the same mapping for CSV. | A colleague can open either file directly and see raw samples and protocol marks, with **Baseline** set to **None**. [Reader design](design/api.md#9-io) |
| Scripts and the desktop use the same recording, settings, calculation and results. | A plotted landmark must refer to the same samples and settings as an exported value. [Package responsibilities](design/api.md#3-package-layout-and-dependencies) |
| Preserve exact, inclusive window membership. Use seconds and hertz internally and accept declared display and entry units. | Migration can compare the original sample indices. Two included windows cannot share a sample. [Window rules](design/api.md#46-windows-and-bounds) |
| Anchor a readout-specific sample exclusion to the recording. Apply a post-gap rule before selecting a window. | Trimming keeps the same affected samples and allows the other readout to remain usable. [Exclusion rules](design/api.md#47-exclusions-sample-exclusions-and-the-repair-footprint) |
| Build for one person saving a local project. Persist bounds, settings, scoped exclusions with reasons and notes. Save atomically and resume the session. | These records let a researcher recover an edit and reproduce a measurement. Formal reviews, signatures, reviewer queues and person-by-person audit history are deferred until a concrete request identifies who relies on them. [Session and save design](design/api.md#85-resuming-a-session) |
| Ship a writable, manufactured example through the installed package. | A lab member can use the same exercise on Windows, macOS or Linux, outside a source checkout. [Starter walkthrough design](design/workflow.md#the-starter-project) |

## Delivery order

The skeleton (S1) and the first peak reference (S0) are in place locally.
Add references as each calculation moves. Run the package tests from this
checkout alone.

| Stage | Deliverable and check |
| --- | --- |
| S0. First reference | Captured the full periodic trace, a short window from it and a drift-and-noise control. The [reference cases](design/api.md#first-peak-reference) use the same settings and preserve original sample indices. |
| S2. Standalone Excel file to result | Verified on Windows with separate installed script and desktop environments. Both Excel layouts and CSV preserve the example's source marks and plotted landmarks. The inspector exports the same tables and manifest as the script for the same selection. [Working example](../docs/getting-started.md) |
| S3. First lab session | Start with a headless trim, scoped exclusion, undo and atomic save. Reopen the starter in another process and reproduce the edited result. Check interruption, external edits and reordered or missing regions. Then wire the same operations into the inspector. Try the walkthrough on a clean Windows lab machine and exercise it on macOS and Linux. |
| S4. Extend numerical coverage | Add the remaining trend methods, spectra, detectors, serial cohort export and saved snapshots against their reference cases. Compare each implemented measurement downstream as soon as it exists. |
| Release and adoption | Publish guides for working features. Test installed distributions on the supported platforms at release. A downstream project can adopt a pinned version when it covers that project’s measurements. Legacy conversion follows the adopter’s needs. |

Bring the first detector's definition, units, sample selection and support
rule with its S0 reference. Add each later method's assumptions and failure
cases when implementing it. Publish the measurement definition and limits
with its first working example. [Numerical rules](design/api.md#142-versioned-algorithm-rules)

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
crossings in the same direction. The first implementation covers unsmoothed
peaks with baseline set to none or constant subtraction. Missing and excluded
samples break support. Recovery bridges and smoothing belong with their method ports.

**What later work depends on**: The Excel reader, script and inspector must
agree on the same original samples. The peak calculation reproduces the
saved landmarks, including the final censored maximum. The inspector and
export must consume those returned events and their recorded settings.

## Unresolved Questions

- Can colleagues install a Python wheel on their lab machines? Try one clean
  Windows machine before deciding whether a bundled launcher is needed.

## Sharing and Reuse

An open-source library under the MIT license. Nothing is released or pushed
yet, and the `Private :: Do Not Upload` classifier blocks accidental uploads
to PyPI.
