# Roadmap to version 1.0

Purpose: order the remaining work into slices, each with a deliverable, a check and a stopping point.
Read when: choosing the next task, or checking what a slice must deliver.
Update when: a slice lands (delete its row and update the statuses in the architecture and the coverage table), or the scope or order of the work changes.

The prototype already computes, saves and displays almost everything 1.0
needs. Port its calculation first by adapting its source. Then define the saved
formats once, and rebuild the desktop around the prototype's working parts.
Each slice follows the
[three port steps](design/reproduction.md#how-a-port-is-done). No slice waits
for a lab session or for an open decision.

## Working rules

- **Adapt before rewriting.** Keep OscarKit's verified code. Adapt the
  prototype's code for the rest. Redesign only where OscarKit's design
  differs. `.local/reference.md` maps each prototype module.
- **Names as code lands.** New and adapted code uses the
  [resolved vocabulary](design/decisions.md#vocabulary) at once. Earlier
  names leave with the code that used them. The current inspector and guides
  keep their names until the desktop rebuild and the documentation pass.
- **Formats once.** Settings, project files and export columns can change
  freely until the saved-formats slice. Then they become contracts. Projects
  saved before it are disposable.
- **Guides once.** Rewrite the public guides in the documentation pass, for the
  rebuilt desktop and the final names. Until then the guides may lag the code.
- **Decisions keep moving.** Each open decision has a working direction and a
  due point in the [decision register](design/decisions.md).

## Core calculation

| Slice | Deliverable | Check |
| --- | --- | --- |
| Core records | Adapt the prototype's detectors: records shared by both detectors, storing their resolved thresholds; the peak detector; the plateau detector in its relative-range and absolute modes; detector preparation separate from detection. Add `Status`, a `SupportResult`, rule versions with named tolerances, and one private module per method. `analyze` composes the baseline, support, reference spectrum, detector input and both detectors once, and `estimate_spectrum` becomes a step. | Every existing test passes with unchanged values. The prototype's detector, support and window-calculation tests pass after conversion. The harness matches the peak, baseline, spectrum and plateau records and the counts. |
| Core summaries | Adapt the interval, timing and plateau-state summaries; sample accounting, raw level, spreads and RMS variation; the adaptive spectral peak, named bands, relative primary power and support tiers; the spectrum-guided cutoff as an explicit option; event–spectrum agreement | The harness reports every core column as matched. The noise-only control and the known pulses behave as the method contract says. |

## Saved formats

| Slice | Deliverable | Check |
| --- | --- | --- |
| Saved formats | Settings with project and readout sections, a schema version, an identity, notes and field metadata. A multi-recording project with ROI parents, inclusion at four scopes, notes, sample exclusions and the after-gap rule, saved with one **Save project**. Exports built from a column catalog, with a data dictionary and a spectrum table. The prototype's manufactured project, ported as a test fixture. Settle the [timing headline](design/decisions.md#timing-headline). | Settings and project round trips. An interrupted save recovers, also inside a synced folder such as OneDrive on Windows. Two readouts with different corrections reopen identically. Script and inspector exports agree byte for byte. Every column has a dictionary entry. |

## Desktop

| Slice | Deliverable | Check |
| --- | --- | --- |
| Desktop frame | A Qt-free view model: selection, background jobs, a result cache keyed by the request, and stale-result rejection. Navigation across recordings, windows and ROIs. Raw, corrected and detector panels for each readout on linked time axes, and an overlay of two readouts. Event points with tooltips, and display preferences. Lift the prototype's trace helpers, plot bundles, overlay, event-point dialog and job pattern. | The prototype's generic desktop tests, ported. A stale result is never drawn. Plotted samples match a script for two readouts. The adapted benchmark meets the [budgets](design/architecture.md#performance-budgets) on a named machine. |
| Desktop curation | Draggable bounds with a wide hit area, one-sample steps and numeric entry. Windows proposed from marks and accepted explicitly. Inclusion at four scopes with reasons, notes, undo, redo and **Save project**. | Trim, undo, redo, save and reopen give Python's native indices. Other windows keep their events. Affected markers clear at once. |
| Desktop settings and spectra | A settings editor generated from field metadata, with **Preview**, **Save** and **Revert**. A spectrum panel with bands and the search range. Plateau states, segments, bridges and excluded spans. Blanks explained in place. Export, and the [feature table](design/decisions.md#feature-table-in-the-desktop) if chosen. | Each drawn element matches its exported record. Pending, failed, excluded, unavailable and zero-event states look different. |

The [sensitivity evidence](design/decisions.md#sensitivity-evidence) is
decided after core summaries. If chosen, it becomes one slice before the
desktop settings slice, which then displays it.

## Release

| Step | Deliverable | Done when |
| --- | --- | --- |
| Publish the repository | The user confirms the name and pushes. This can happen at any point. | CI passes on Linux, macOS and Windows |
| Documentation pass | Guides and the glossary for the rebuilt desktop and the final names. A settings reference and the column dictionary generated from the catalogs. | The starter walkthrough works from an installed wheel |
| Lab session | The [lab questions](design/decisions.md#lab-session), asked with the rebuilt desktop on a clean machine | The findings have changed or confirmed labels, packaging and priorities |
| Reproduction check | The harness on the prototype's converted project | Its [conditions](design/reproduction.md#done-when) hold |
| Release 1.0 | The changelog, settled citation and credit, and installed distributions tested on the supported platforms | The release is tagged |
