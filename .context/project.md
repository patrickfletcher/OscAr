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

**Main materials and entry points**: A package skeleton in `src/oscarkit/`
without analysis code. The [desktop design](../docs/design/desktop.md),
[trace inspector](../docs/design/trace-inspector.md),
[workflow](../docs/design/workflow.md) and [glossary](../docs/glossary.md).
The [API proposal](../docs/design/api.md) is under review.

**How a result or behavior is checked**: Tests and pre-commit hooks run locally.
The CI workflow has not run, because nothing is pushed yet.

## Current Work

**Current focus**: Settle the programming interface and the package name.

**Next meaningful step**: Decide the [open questions](../docs/design/api.md#15-open-decisions)
of the API proposal. Then capture the prototype's reference outputs on
manufactured traces and build the first vertical slice, stages S0 and S2 of
its [implementation sequence](../docs/design/api.md#16-proposed-implementation-sequence).

## Scientific Work, Evidence, and Outputs

**Protected inputs**: The frozen MATLAB code in `matlab/` and the tag
`matlab-final`, which reproduce earlier analyses. Reference outputs generated
from the prototype, once added, record its behavior at a pinned revision.

**What could make the result wrong even if the workflow completes or looks
plausible**: A port can diverge silently from the prototype, for example in the
window bounds rule, gap handling or support policy. Features can look plausible
from windows too short to support them. An unavailable value can be replaced by
a zero.

**Smallest useful check**: For each ported calculation, compare outputs with the
prototype's reference outputs on manufactured traces with known periods, gaps,
flat signals and short windows, within stated tolerances. The current test
checks only that importing the library never loads Qt.

**Current findings and limits**: No findings yet.

**What later work depends on**: Nothing yet.

## Unresolved Questions

- The package and distribution name. `oscarkit` is provisional.
- The open decisions in the API proposal.

## Sharing and Reuse

An open-source library under the MIT license. Nothing is released or pushed
yet, and the `Private :: Do Not Upload` classifier blocks accidental uploads
to PyPI.
