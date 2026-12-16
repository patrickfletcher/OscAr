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

- Readers for original MetaFluor `.xls`, edited `.xlsx` and CSV, with source marks.
- Exact window membership.
- Polynomial and quadratic-anchored Butterworth baselines, with subtraction or fractional change.
- Segments with bridged exclusions.
- Peak detection on unsmoothed or fixed-low-pass input, with crossing timing.
- A Hann spectrum with band power.
- Exports of features, events and settings.
- A single-recording project with undo and recoverable saves.
- The inspector over the same calls, and a manufactured starter.

[Getting started](../docs/getting-started.md)

**How it is checked**: The test suite, strict mypy and pre-commit pass
locally. Known-answer tests check each method against its definition. The
manufactured peak reference holds the prototype's output. Private comparisons
on the prototype's recordings matched these parts:

- workbook import and window membership;
- peaks, baselines, spectra and detector smoothing.

The prototype keeps its findings. CI has not run, because nothing is pushed.
Installation on a colleague's computer, macOS and Linux remain untried.

**Where the design stands**: The [architecture](design/architecture.md) is
the target design, with each part's status. Most remaining parts are adapted
from the prototype's working code
([port modes](design/reproduction.md#how-a-port-is-done)). The
[method contract](design/methods.md) holds the numerical rules. The
[decision register](design/decisions.md) holds the choices that are the
user's and the resolved vocabulary.

## Current Work

**Next task**: Step 1 of the core-records slice in the [roadmap](roadmap.md):
the tests move into their layers, and `Status` and the rule table arrive with
no value change. Steps 2 and 3 adapt the prototype's detectors, add the plateau
detector and make `analyze` the only composition.

**In parallel, in the prototype**: extend the capture script to every record,
then build the comparison harness before core records is merged
([work streams](roadmap.md#work-streams)).

**Open decisions**: installation, and the names of the timing and landmark
measures ([decision register](design/decisions.md#open-decisions)). Neither
blocks the next slice.

**Milestone**: the study's [collaborator handoff](roadmap.md#after-the-desktop).

## Scientific Work, Evidence, and Outputs

**Protected inputs**: frozen MATLAB code, a captured reference, and the
prototype's own material.

- The frozen MATLAB code in `matlab/`, and the tag `matlab-final`.
- The [manufactured peak reference](../tests/fixtures/peak_reference.json), captured from the prototype.
- The prototype's recordings and settings, which stay in the prototype.

**What could make the result wrong even if the workflow completes or looks
plausible**: a silent divergence from the reference, or a value that looks
measured when it is not.

- A port can diverge silently from the prototype, for example in window bounds, gap handling or the support policy.
- A restructuring can change a value that no test covers.
- Features can look plausible from windows too short to support them.
- An unavailable value can be replaced by a zero.

**Smallest useful check**: Run `uv run pytest tests/test_peak_reference.py`.
It compares the detector with the captured landmarks, times, counts,
measurements and reasons for unavailable values on the three manufactured
cases.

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
- The inspector and exports consume returned results and their recorded settings.
- Each ported method reproduces the prototype under its settings, within the [comparison tolerances](design/methods.md#comparison-normalization-and-tolerances).
- A restructuring slice leaves every reproduced value unchanged.

## Unresolved Questions

The [decision register](design/decisions.md) holds the open choices, their
due points and the evidence each needs. The [roadmap](roadmap.md) orders the
work. For a missing reference or a material discrepancy, ask the prototype's
owner. The untracked `.local/reference.md` says where the prototype is.

## Sharing and Reuse

OscarKit is an open-source library under the MIT license. Nothing is pushed or
released. The user confirms the name `oscarkit` and makes the first public
push. The `Private :: Do Not Upload` classifier blocks accidental uploads to
PyPI. Settle credit, citation and distribution before publishing.
