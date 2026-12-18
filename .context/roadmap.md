# Roadmap to version 1.0

Purpose: order the remaining work into slices, each with a deliverable, a check and a stopping point, and say how a slice is run and when it is done.
Read when: choosing the next task, starting or finishing a slice, or writing a prompt for an implementation agent.
Update when: a slice, a step of one or a work-stream item lands (delete it, and update the statuses in the architecture and the coverage table), or the scope, order or way of working changes.

The calculation and the saved formats are ported: every
[coverage](design/reproduction.md#coverage) row is Done, Deferred or Adopter.
The remaining work settles the library with the audit fixes, rebuilds the
desktop around the prototype's working parts, then checks reproduction on a
full project and prepares the release. Each slice follows the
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
  [glossary's terms](../docs/glossary.md) at once. Earlier names leave with
  the code that used them. The inspector keeps its labels until the desktop
  rebuild. The guides quote them, and the glossary lists them as other names.
- **Formats once.** Settings, project files and export columns change only
  with an explicit schema change. Version 2 of each format stays open to the
  [Foundation](#foundation) slices, and becomes a contract when they land.
  OscarKit reads version-1 settings files and projects. Earlier projects are
  disposable.
- **Guides follow public changes.** The guides describe the current inspector
  and library. A slice that changes a public name, setting, export column or
  documented behavior updates the affected guides and glossary entries in the
  same commit. A desktop slice may leave the walkthrough and its picture for
  the documentation pass, which rewrites the guides for the rebuilt desktop.

## How a slice is run

Run one slice at a time, on `main`; its steps run back to back in one
session. Only one session edits a repository at a time. Commit each step once
items 1–6 below hold and a review agent has checked its diff, then run the
harness on that commit. The user reviews the desktop slices for their look and
feel.

### Definition of done

1. `uv run pytest`, `uv run mypy` and `uv run pre-commit run --all-files` pass.
2. Reproduced values are unchanged, or each change is an intended difference
   with a manufactured case in the [method contract](design/methods.md#intended-differences-from-the-prototype).
3. New tests sit in their layer and state the source of each expected value.
4. The method contract, the [coverage table](design/reproduction.md#coverage)
   and the architecture's statuses describe the code as committed.
5. Tracked files pass the private-pattern check in `.local/reference.md`.
6. The changelog records user-facing changes. The guides and the glossary
   describe every changed public name, setting, column and documented
   behavior. A desktop slice may leave the walkthrough for the documentation
   pass.
7. The harness, run on the step's commit, shows no unexplained difference in
   the columns the step touches. The implementing session runs it from the
   prototype, under that repository's `AGENTS.md`, as its transition plan
   describes. It updates the harness's adapter there, and commits the adapter
   and the result record on the prototype's `main`. Only the pass, and the
   columns the harness now covers, come back here. Fix an unexplained
   difference before the next step.
8. The finished step, slice row or work-stream item is deleted from this
   roadmap. The first remaining item of each stream is then the next task.

### Prompt for an implementation agent

> Implement the *name* slice in `.context/roadmap.md`, step by step. Read
> `AGENTS.md`, `CONTRIBUTING.md`, `.context/project.md`, the slice row, the
> architecture and method-contract sections it names, and the port map in
> `.local/reference.md`. Work on `main`. Meet the definition of done for each
> step, including the harness run from the prototype, before starting the
> next. Then stop, and report what changed, the tests added, every difference
> from the prototype, and any question left open.

### Work streams

Each stream lists its remaining items in order. Whoever finishes an item
deletes it. Work in the prototype is recorded in its transition plan, which
`.local/reference.md` locates.

| Stream | Where | Remaining items, in order |
| --- | --- | --- |
| OscarKit slices | A session here, one slice at a time | The slices below, in order |
| Reader survey (optional) | Any session; public sources only | List the export formats of other acquisition and analysis programs, and whether the generic column mapping reads each. Stop at that list. |

## Foundation

Two library audits were rechecked after the renames, and the user settled the
remaining choices: state each fact once, refuse what does not fit, and keep no
format versions until users need them
([settled choices](design/decisions.md#settled)). Each fix gets a regression
test built from the finding's manufactured trigger, which fails before the fix.

| Slice | Deliverable | Check |
| --- | --- | --- |
| Settings | Settings files carry no `schema` or `schema_version`, and OscarKit reads no earlier form. Each setting is declared once: `ReadoutSettings` holds the `sampling` section, `support` holds `minimum_intervals`, and the baseline has no string shorthand. `analyze` accepts project settings and resolves them by the observation's readout. The other steps and `settings_identity` say to use `for_readout` when given project settings. `Draft.settings` is removed, and `save_settings` takes the settings first. A settings edit for one readout keeps its new note and `based_on`: today a note-only edit through `Draft.set_settings(ReadoutSettings, readout=...)` leaves the draft clean, and a value edit with a new note saves the old note. | Both edits reopen with the new note. The guides, the glossary and the changelog describe every changed name. |
| Formats and names | Project files and the export manifest carry no format version, and OscarKit reads no earlier form. The manifest lists each recording's source once. `period_supported` becomes `enough_adjacent_intervals`, and the occupancy bounds become `plateau_high_state_occupancy_lower` and `_upper`. Each table that can exclude something has a `reason` column, `notes` holds free text, and `Window.note` becomes `notes`. Curation errors name the recording, window or ROI. Spectrum tables leave exports unless requested. A text cell that starts with `=`, `+`, `-` or `@` gets a leading apostrophe. `ConflictError` is removed. The column dictionary defines the top-level `status`, and its wording follows the glossary. A contract test rejects the glossary's earlier names in export headers, settings keys, field labels and help texts, with listed exceptions for other senses, such as the filter's `transition_hz`. The inspector keeps its labels until the desktop rebuild. | The harness adapter reads the new names, and the comparison shows no unexplained difference. The guides, the glossary and the changelog describe every changed name. |
| Structure | The feature projection moves from `export` to `_columns`, so computation never imports export code. The project state moves to `_curation`, so the file codec never imports the session. The public record types move into `results`. | No reproduced value changes. |

## Desktop

| Slice | Deliverable | Check |
| --- | --- | --- |
| Desktop frame | A Qt-free view model: selection, background jobs, a result cache keyed by the request, and stale-result rejection. Navigation across recordings, windows and ROIs. Raw, corrected and detector panels for each readout on linked time axes, and an overlay of two readouts. Event points with tooltips, and display preferences. Lift the prototype's trace helpers, plot bundles, overlay, event-point dialog and job pattern. Before the view model consumes the records, `analyze` composes its steps explicitly, and the public record types move into `results`. Each segment keeps its search range, taken from its duration and sampling interval, and its spectrum is estimated only when guidance or display needs it. | The prototype's generic desktop tests, ported. A stale result is never drawn. Plotted samples match a script for two readouts. The adapted benchmark meets the [budgets](design/architecture.md#performance-budgets) on a named machine. |
| Desktop settings | A settings editor generated from field metadata, with [live preview](design/desktop.md#settings-preview), **Save** and **Revert**, for the baseline, detector input, detectors and spectrum | A changed setting redraws the selected observation within the budget. One shared value changed for two readouts appears in both detector inputs and in the exported settings. |
| Desktop curation | Draggable bounds with a wide hit area, one-sample steps and numeric entry. Windows proposed from marks and accepted explicitly. Inclusion at four scopes with reasons, notes, undo, redo and **Save project**. | Trim, undo, redo, save and reopen give Python's native indices. Other windows keep their events. Affected markers clear at once. Saving a note in a 50-recording project keeps the main thread within its [budget](design/architecture.md#performance-budgets). |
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
