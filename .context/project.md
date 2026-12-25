# Project Context

Purpose: compact, current context for safe work by human and agent contributors.
Read when: starting work, checking project intent or current reality, or deciding whether more documentation is justified.
Update when: the purpose, a current answer, the focus, a protected input, what later work depends on, or sharing intent changes; rewrite the affected part in place.

## Purpose and Useful Outcome

**What this project does**: OscarKit is the Python successor to the MATLAB
OscAr toolbox. It measures recurring activity, such as calcium oscillations,
in fluorescence imaging time series. A headless library computes every
number. An optional desktop inspector on the same API lets a researcher open
recordings, curate windows and exclusions, and see why each value is what it
is.

**Who uses the result and what useful outcome they need**: The biologist who
recorded the data needs three things. They need to follow one region of
interest (ROI) across exposures, trim and exclude with recorded reasons, and
see how processing changes a measurement. A colleague using Python should
recover the same samples, units, settings and result. Lab members and other
labs should get the same numbers from the same project and settings, from
whichever acquisition program exported their files. A typical project holds
about 20 recordings, gathered over months.

**What this builds on**: The [frozen MATLAB toolbox](../matlab/README.md)
supplies the detector lineage. A private Python research prototype supplies the
numerical reference and most method knowledge. An archived MATLAB redesign
supplies import, curation and export failure cases.
[Using the earlier implementations](design/reproduction.md#using-the-earlier-implementations)

**What version 1.0 must reproduce**: every core per-observation measurement
and record of the prototype, under the prototype's own settings. Sensitivity
evidence is deferred. [Reproduction target](design/reproduction.md)

## Current Reality

The [inspector](design/desktop.md#working-now) now covers the path from a
[single recording](../docs/getting-started.md) or a [folder of Excel workbooks](../docs/import.md#start-a-project-from-excel-workbooks)
to saved results. The folder trial found readout order, overlay fits, window
adjustment, the active ROI highlight and [parent review](../docs/import.md#check-roi-parents)
usable. The accuracy of suggested links still needs independently known families.
The first user trial on a curated project found navigation between results
and traces responsive. First use by a colleague remains open.

- **Traces** opens MetaFluor `.xls`, edited `.xlsx` and CSV. Inspect baseline fits,
  [interruptions](../docs/peaks.md#check-an-interruption), peak and plateau
  detection and the reference spectrum on the [selected samples](design/methods.md#sampling-interval-windows-and-segments).
- **Cohort** shows the draft's [protocol order and recording metadata](../docs/import.md#check-a-cohort).
  [Saving](design/architecture.md#projects-and-curation) keeps input copies,
  readout settings, window conditions, parent links, exclusions and reasons.
- **Features** groups saved [steady-state measurements](../docs/peaks.md#choose-a-bundle)
  by question. Follow one ROI in **Window order**, compare observations
  [by condition](../docs/peaks.md#compare-observations-by-condition) or
  [plot two features](../docs/peaks.md#compare-two-features) per observation.
  **Diagnostics** links counts to observations and traces. In the
  [worked comparison](../docs/compare-windows.md), the inspector and the
  exported tables identify the same ROIs at each switch. A count across
  conditions accepts any repeat and can include more ROIs.
- The [library and full export](design/architecture.md#exports) cover more
  measurements than the inspector displays. Pending ROIs stay in the inventory
  with a reason. They supply no feature rows until parent review is resolved.

**Checks and limits.** Known-answer tests check each method against its
definition. Property tests check four of the
[method contract's invariants](design/methods.md#invariants-for-property-tests)
on generated signals. The manufactured references check both detectors.
The [desktop benchmark](../tests/desktop/benchmark.md) checks the time to
open projects, measure, draw and export.
The [full-project comparison](design/reproduction.md#done-when) passed
on a converted copy. It checked the saved project and its export against
the prototype with the prototype's own settings.

The prototype keeps its findings. The [contributor guide](../CONTRIBUTING.md#checks)
distinguishes automatic checks from the manual compatibility run.
Installation on a colleague's computer and lab trials on macOS and Linux remain open.

## Current Work

**Recommended next task.** Try [Relationship](roadmap.md#project-views)
on a saved project. Check a harmonic, a mismatch and a one-sided measurement
against the trace. Can a reader tell which warrant a change to the settings
or curation and which reflect different aspects of the signal?
Check which observations and biological units contribute before choosing
a [contrast for a model](design/workflow.md#cohort-results-and-models).

Keep the [first-use exercise](roadmap.md#project-views) and
[guides](roadmap.md#after-the-desktop) alongside that trial. The
[installation choice](design/decisions.md#installation) comes before the
[lab session](roadmap.md#after-the-desktop).

## Scientific Work, Evidence, and Outputs

**Protected inputs**: frozen MATLAB code, the manufactured references, and the
prototype's own material.

- The frozen MATLAB code in `matlab/`, and the tag `matlab-final`.
- The [manufactured peak reference](../tests/reference/peak_reference.json), captured from the prototype.
- The nine [manufactured detector captures](design/reproduction.md#captured-references) in `tests/reference/`.
- The prototype's recordings and settings, which stay in the prototype.

**What could make the result wrong even if the workflow completes or looks
plausible**: a silent divergence from the reference, or a value that looks
measured when it is not.

- A port can diverge silently from the prototype, for example in window bounds, gap handling or the support policy.
- A restructuring can change a value that no test covers.
- Features can look plausible from windows too short to support them.
- An unavailable value can be replaced by a zero.
- A comparison can silently combine different ROIs or visits to the same condition.
- A size check can miss a subregion or hold back a small independent ROI.

**Smallest useful check**: Run `uv run pytest tests/reference`.
The [record comparison](../tests/reference/test_detector_records.py) checks
thresholds, events, cycles, plateau states and supplementary extrema.

**Current findings and limits**: the methods work as defined, and none is
validated for a scientific use.

- One complete pulse has a measurable amplitude, but no interval between same-direction crossings.
- Spectrum-guided smoothing can find a unique spectral maximum in pure noise, so it stays an explicit option ([evidence](design/decisions.md#questions-with-a-later-trigger)).

**What later work depends on**: shared sample selection, the captured
reference, results consumed as returned, and unchanged values across
restructuring.

- The reader, scripts and inspector select the same original samples.
- The peak calculation reproduces the captured reference, including the final censored maximum.
- Both detectors keep native sample indices and account for excluded spans
  in their cycles, state intervals and measured durations.
- The inspector and exports consume returned results and their recorded settings.
- Each ported method reproduces the prototype under its settings, within the [comparison tolerances](design/methods.md#comparison-normalization-and-tolerances).
- A restructuring slice leaves every reproduced value unchanged.

## Unresolved Questions

The [decision register](design/decisions.md) holds the open choices, their
due points and the evidence each needs. The [roadmap](roadmap.md) orders the
work. For a missing reference or a material discrepancy, ask the prototype's
owner. The untracked `.local/reference.md` says where the prototype is.

## Sharing and Reuse

OscarKit is an open-source library under the MIT license. The user handles
the public push of the development code. The `Private :: Do Not Upload`
classifier guards against accidental uploads to PyPI. Settle credit, citation
and distribution before a package release.
