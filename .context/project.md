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

**What works**:

- Readers for original MetaFluor `.xls`, edited `.xlsx` and CSV, with protocol marks.
- Initial windows from protocol marks and [exact sample membership](design/methods.md#sampling-interval-windows-and-segments).
- Polynomial and quadratic-anchored Butterworth baselines, with subtraction or fractional change.
- Segments with bridged exclusions.
- Peak and plateau detection on shared unsmoothed or fixed-low-pass input,
  with resolved thresholds, crossing timing and censored plateau states.
- Reference support, a Hann spectrum with named bands and an adaptive peak, and optional spectrum-guided detector smoothing.
- Landmark timing, plateau occupancy and widths, raw levels, corrected spreads, reference RMS variation and harmonic agreement.
- A status with a description for every unavailable value.
- Multi-recording projects with ROI parents, window conditions, declared metadata, notes, inclusion at four scopes with reasons, and full-clock sample exclusions.
- [Project saves](design/architecture.md#projects-and-curation) with read-only
  input copies, a review of pending edits across recordings and background writes.
- Settings files with shared project sections, processing for each readout, section notes and a reproducible settings identity.
- Project exports with landmark-named features, detector records, reference spectrum bins on request, an inventory, a column dictionary and a copy of the saved curation.
- A [desktop inspector](design/desktop.md#working-now) with linked readout
  plots, background measurement and a manufactured starter.
  Inspect [interruptions](../docs/peaks.md#check-an-interruption) and
  [plateau states](../docs/peaks.md#inspect-plateau-states) on each readout.
  Check the [cohort](../docs/import.md#check-a-cohort) by recording and condition.
  [Compare groups](../docs/import.md#compare-groups) by protocol or recording metadata.
  [Compare saved level, variation and timing](../docs/peaks.md#check-a-saved-feature)
  in a sortable table or in window order.
  Follow a count to its feature rows and their traces.
  [Create a project from Excel workbooks](../docs/import.md#start-a-project-from-excel-workbooks),
  [reopen the import report](../docs/import.md#read-the-import-report),
  [order readouts](../docs/import.md#choose-readouts), inspect fitted baselines
  in the overlay and [edit recording metadata](../docs/import.md#enter-recording-metadata).
  Select ROIs on a [map](design/desktop.md#optional-roi-map)
  of workbook estimates or matched MetaFluor `.RGN` outlines.
  [Check proposed ROI parents across recordings](../docs/import.md#check-roi-parents).

[Getting started](../docs/getting-started.md)

**How it is checked**: Known-answer tests check each method against its
definition. Property tests check four of the
[method contract's invariants](design/methods.md#invariants-for-property-tests)
on generated signals. The manufactured references check both detectors.
The [desktop benchmark](../tests/desktop/benchmark.md) checks the time to
open projects, measure, draw and export.
Comparisons with the prototype matched workbook import, window membership, baselines,
spectra, detector smoothing, landmark summaries, harmonic agreement and saved project decisions. Every row of the [coverage table](design/reproduction.md#coverage) is Done, Deferred or Adopter.
The full-project comparison waits for the
[reproduction check](roadmap.md#after-the-desktop).

The prototype keeps its findings. The [contributor guide](../CONTRIBUTING.md#checks)
distinguishes automatic checks from the manual compatibility run.
Installation on a colleague's computer and lab trials on macOS and Linux remain open.

**Where the design stands**: The [architecture](design/architecture.md) is
the target design, with each part's status. Most remaining parts are adapted
from the prototype's working code
([port modes](design/reproduction.md#how-a-port-is-done)).

## Current Work

**Next task**: Compare [proposed parents](../docs/import.md#check-roi-parents)
with known ROI families. Check pending decisions and unflagged rows.
Verify both levels after saving. Match the exported inventory to the feature
rows by key, accounting for any withheld ROIs. Use the
[inspection workflow](roadmap.md#project-views) to judge how much help
the researcher needs before expanding the feature views.

**Open decision**: installation
([decision register](design/decisions.md#open-decisions)). It does not block
the next task.

**Milestone**: the study's [collaborator handoff](roadmap.md#after-the-desktop).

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
- [Parent review](../docs/import.md#check-roi-parents) can miss a subregion or hold back a small independent ROI. Check the original shapes where available.

**Smallest useful check**: Run `uv run pytest tests/reference`.
The [record comparison](../tests/reference/test_detector_records.py) checks
thresholds, events, cycles, plateau states and supplementary extrema.

**Current findings and limits**: the methods work as defined, and none is
validated for a scientific use.

- One complete pulse has a measurable amplitude, but no interval between same-direction crossings.
- Spectrum-guided smoothing can find a unique spectral maximum in pure noise, so it stays an explicit option ([evidence](design/decisions.md#questions-with-a-later-trigger)).
- Tests verify implementation behavior. No preset has been validated for a scientific use.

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
