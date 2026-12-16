# Roadmap to version 1.0

Purpose: order the remaining work into slices, each with a deliverable, a check and a stopping point, and say how a slice is run and when it is done.
Read when: choosing the next task, starting or finishing a slice, or writing a prompt for an implementation agent.
Update when: a slice, a step of one or a work-stream item lands (delete it, and update the statuses in the architecture and the coverage table), or the scope, order or way of working changes.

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
- **The prototype can be wrong.** A difference is a finding, settled against
  the method contract ([reference, not oracle](design/reproduction.md#how-a-port-is-done)).
- **Tests prove the code.** Keep the suite small and layered, and back each
  numerical test by an analytical or hand-derived answer
  ([test layers](../CONTRIBUTING.md#tests)). The prototype cross-checks are
  [retired](design/reproduction.md#leaving-the-cross-checks) method by method.
- **Names as code lands.** New and adapted code uses the
  [resolved vocabulary](design/decisions.md#vocabulary) at once. Earlier
  names leave with the code that used them. The current inspector and guides
  keep their names until the desktop rebuild and the documentation pass.
- **Formats once.** Settings, project files and export columns can change
  freely until the saved-formats slice. Then they become contracts. Projects
  saved before it are disposable.
- **Guides once.** Rewrite the public guides in the documentation pass, for the
  rebuilt desktop and the final names. Until then the guides may lag the code.

## How a slice is run

Run one OscarKit slice, or one step of it, at a time, on a branch named for
it. A second agent reviews the diff before it is merged. The user reviews
adapted code for private material, and the desktop slices for their look and
feel.

### Definition of done

1. `uv run pytest`, `uv run mypy` and `uv run pre-commit run --all-files` pass.
2. Reproduced values are unchanged, or each change is an intended difference
   with a manufactured case in the [method contract](design/methods.md#intended-differences-from-the-prototype).
3. New tests sit in their layer and state the source of each expected value.
4. The method contract, the [coverage table](design/reproduction.md#coverage)
   and the architecture's statuses describe the code as committed.
5. Adapted code passes the private-pattern check in `.local/reference.md`.
6. The changelog records user-facing changes. Guides wait for the
   documentation pass.
7. The prototype comparisons that exist for the methods the step touches show
   no unexplained difference. Until the harness exists, these are the earlier
   per-method comparisons; after that, the harness. The user, or a session in
   the prototype, runs them, and the report names the columns they should now
   cover. A step merges into `main` once this item holds with the others.
8. The finished step, slice row or work-stream item is deleted from this
   roadmap in the same commit. The first remaining item of each stream is then
   the next task.

### Prompt for an implementation agent

> Implement step *N* of the *name* slice in `.context/roadmap.md`. Read
> `AGENTS.md`, `.context/project.md`, the slice row, the architecture and
> method-contract sections it names, and the port map in
> `.local/reference.md`. Work on a branch named for the step. Meet the
> definition of done in the roadmap. Then stop, and report what changed, the
> tests added, every difference from the prototype, and any question left
> open.

### Work streams

Each stream lists its remaining items in order. Whoever finishes an item
deletes it. A prototype session records its own work in the prototype's
transition plan, and the OscarKit session that adopts its result deletes the
item here. The prompts for prototype sessions are in that plan's "Next
study-side work" section, which `.local/reference.md` locates.

| Stream | Where | Remaining items, in order |
| --- | --- | --- |
| Prototype tools | A session started in the prototype, under its rules | The comparison harness, starting with the coverage of the earlier comparisons and the statuses. Core-records step 2 needs it before merging, because step 2 changes the result types that the earlier comparisons read. Its first run, on `main`, also checks step 1 on the prototype's recordings; fix any unexplained difference it finds on `main`. |
| OscarKit slices | A session here, one slice or step at a time | The slices below, in order |
| Reader survey (optional) | Any session; public sources only | List the export formats of other acquisition and analysis programs, and whether the generic column mapping reads each. Stop at that list. |

## Core calculation

| Slice | Deliverable | Check |
| --- | --- | --- |
| Core records | Step 2: adapt the prototype's detectors into `_detect`: records shared by both detectors that store their resolved thresholds, with the [field names](design/architecture.md#results); the peak detector; the plateau detector in its relative-range and absolute modes; preparation separate from detection. It replaces the peak kernel, and adopts the captured fixtures from `.scratch/reference-capture/` into `tests/reference/` as its notes file describes. It respells the registry's three earlier rule identifiers to the rule names. Step 3: a `SupportResult`, and `analyze` as the only composition of the baseline, support, reference spectrum, detector input and both detectors, with `estimate_spectrum` as a step. | Every existing test keeps its values. Analytical plateau tests: hand-counted states, a constant high trace with no transitions, a censored first state and a gap. The captured fixtures match on events, cycles, states and extrema. The harness shows no unexplained difference. |
| Core summaries | Adapt the interval, timing and plateau-state summaries, with every landmark measure under its own name; sample accounting, raw level, spreads and RMS variation; the adaptive spectral peak, named bands, relative primary power and support tiers; the spectrum-guided cutoff as an explicit option; event–spectrum agreement | The captured fixtures match on timing intervals, summaries and spectra. The harness covers every core column with no unexplained difference. The noise-only control and the known pulses behave as the method contract says. |

## Saved formats

| Slice | Deliverable | Check |
| --- | --- | --- |
| Saved formats | Settings with project and readout sections, a schema version, an identity, notes and field metadata. A multi-recording project with ROI parents, inclusion at four scopes, notes, sample exclusions and the after-gap rule, saved with one **Save project**. Generic reader names, with MetaFluor as one recognized layout. Exports built from a column catalog, with a data dictionary, a spectrum table and a copy of the project. The prototype's manufactured project, ported as a test fixture. Export columns use the [landmark measures](design/decisions.md#landmark-measures). | Settings and project round trips. An interrupted save recovers, also inside a synced folder such as OneDrive on Windows. Two readouts with different corrections reopen identically. Script and inspector exports agree byte for byte. Every column has a dictionary entry. |

## Desktop

| Slice | Deliverable | Check |
| --- | --- | --- |
| Desktop frame | A Qt-free view model: selection, background jobs, a result cache keyed by the request, and stale-result rejection. Navigation across recordings, windows and ROIs. Raw, corrected and detector panels for each readout on linked time axes, and an overlay of two readouts. Event points with tooltips, and display preferences. Lift the prototype's trace helpers, plot bundles, overlay, event-point dialog and job pattern. | The prototype's generic desktop tests, ported. A stale result is never drawn. Plotted samples match a script for two readouts. The adapted benchmark meets the [budgets](design/architecture.md#performance-budgets) on a named machine. |
| Desktop settings | A settings editor generated from field metadata, with [live preview](design/desktop.md#settings-preview), **Save** and **Revert**, for the baseline, detector input, detectors and spectrum | A changed setting redraws the selected observation within the budget. One shared value changed for two readouts appears in both detector inputs and in the exported settings. |
| Desktop curation | Draggable bounds with a wide hit area, one-sample steps and numeric entry. Windows proposed from marks and accepted explicitly. Inclusion at four scopes with reasons, notes, undo, redo and **Save project**. | Trim, undo, redo, save and reopen give Python's native indices. Other windows keep their events. Affected markers clear at once. |
| Desktop spectra and availability | A spectrum panel with bands and the search range. Plateau states, segments, bridges and excluded spans. Blanks explained in place. Export from the desktop. | Each drawn element matches its exported record. Pending, failed, excluded, unavailable and zero-event states look different. The desktop responds at least as quickly as the prototype on a project of similar size. |

## After the desktop

| Step | Deliverable | Done when |
| --- | --- | --- |
| Reproduction check | The prototype converts a copy of its project, and the harness compares the full feature table | Its [conditions](design/reproduction.md#done-when) hold |
| Documentation pass | Guides and the glossary for the rebuilt desktop and the final names, with every synonym. A measurement reference with idealized diagrams of a peak cycle and a plateau cycle, drawn by OscarKit from manufactured waveforms so each label matches the code. A settings reference and the column dictionary generated from the catalogs. | The starter walkthrough works from an installed wheel |
| Collaborator handoff and lab session | The user chooses when to hand the study to its collaborator, once the desktop works at the prototype's level. Ask the [lab questions](design/decisions.md#lab-session) in the first session. | The findings have changed or confirmed labels, packaging and priorities |
| Feature inspection | Scope a feature table, feature plots and model results from the exported feature table ([later questions](design/decisions.md#questions-with-a-later-trigger)) | The user has chosen what joins the desktop, and whether before 1.0 |
| Release 1.0 | The changelog, settled citation and credit, and installed distributions tested on the supported platforms | The release is tagged |

**Publish the repository** at any point: the user confirms the name and
pushes. CI then covers Linux, macOS and Windows.
