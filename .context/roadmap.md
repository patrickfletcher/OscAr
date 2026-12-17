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
for a lab session. The Foundation slices need the user's
[audit choices](design/decisions.md#library-audit-choices) first.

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

Two library audits were rechecked after the renames. The findings that still
hold are below. Each fix gets a regression test built from the finding's
manufactured trigger, which fails before the fix. Five findings wait for the
user's [choices](design/decisions.md#library-audit-choices).

| Slice | Deliverable | Check |
| --- | --- | --- |
| Measurement fixes | Fixes for the [measurement findings](#measurement-findings), with the user's unit choice | Each finding's check after the fix. The clock-reset rule and the adaptive status of a search range without bin centers are [intended differences](design/methods.md#intended-differences-from-the-prototype) with their manufactured cases, and the adaptive peak's statuses in the method contract gain `NO_FREQUENCIES_IN_BAND`. |
| Interface and format cleanup | `analyze`, the step functions and `settings_identity` accept project settings and resolve them by the observation's readout. `Draft.settings` and `detector_values` are removed, and each setting is declared once. Curation errors name the recording, window or ROI. Each table that can exclude something has a `reason` column, and `notes` holds free text. Each error has one name, and `save_settings` takes the settings first. The occupancy bounds become `plateau_high_state_occupancy_lower` and `_upper`. The column dictionary defines the top-level `status`, and its wording follows the glossary. The manifest lists source rows once per recording. The user's choices on the count flag, spectrum tables, formula-like text and unversioned settings files. A contract test rejects the glossary's earlier names in export headers, settings keys, field labels and help texts, with listed exceptions for other senses, such as the filter's `transition_hz`. The inspector keeps its labels until the desktop rebuild. | Version-1 files still open. The guides, the glossary and the changelog describe every changed name. |

### Measurement findings

| Finding | Manufactured trigger | Check after the fix |
| --- | --- | --- |
| Any mark that contains "clock reset" is read as a clock reset | Six samples at 0–5 s with the mark "No clock reset" at 2 s: the import keeps four samples from 2 s and loses the mark | Only a mark that starts with "Clock reset to" resets the clock. All six samples and the mark remain, and "Clock reset to 0" still resets it. |
| A later recording takes the readout's unit without conversion | A first recording at 1,000 nM and a second at 1 µM export as 1000.0 nM and 1.0 nM | The second recording follows the unit choice |
| The request key ignores which native samples and source rows a window holds | One CSV imported twice, with a time-only row before an 8–31 s window read first as a sample, then as a mark. The window's times and values match, its maximum moves from native sample 10 to 9, and the keys match. A CSV with a duplicated 2 s row, imported twice with a different copy marked each time, gives sample 2 from source row 4, then 5, under one key. | Both pairs of keys differ, and an identical import keeps its key |
| An after-gap rule is skipped when the sampling interval is unknown | Samples at 0, 1 and 11 s with values 0, 0 and 90 a.u. have no unique step. A rule excluding one sample after each gap excludes nothing, and the raw mean is 30 a.u. | The rule is refused while the interval is unknown, and a saved one gives `unknown_sampling_interval`. With a declared 1 s interval the raw mean is 0 a.u. |
| Settings accept an empty primary band name that the project file rejects | `SpectrumSettings(primary_band="")` is saved, and the project then fails to reopen | The constructor refuses the empty name |
| A settings note is lost | A note-only edit in the per-readout form, `Draft.set_settings(ReadoutSettings, readout=...)`, leaves the draft clean. A value edit with a new note in that form saves the old note and `based_on`. | Both edits reopen with the new note |
| An excluded observation whose ROI lacks the readout's channel has no request key | `Draft.request_key` raises `KeyError` for it, while measuring and exporting report it as excluded | It returns a key, and an included observation keeps its missing-input diagnostic |
| A search range without bin centers reports `zero_power` | A unit 0.1 Hz sine sampled at 1 s, with the range 0.09998–0.1 Hz, has positive power and no bin center. The fixed band reports `no_frequencies_in_band`, and the adaptive peak `zero_power`. | Both report `no_frequencies_in_band`, and a zero signal in a range that holds bin centers still reports `zero_power` |
| A channel alias on a sole ratio column has no effect | The alias `ratio → signal` is saved, and the channel stays `ratio` | The channel is `signal`, also after re-import |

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
