# Roadmap to version 1.0

Purpose: order the remaining work into slices, each with a deliverable, a check and a stopping point, and say how a slice is run and when it is done.
Read when: choosing the next task, starting or finishing a slice, or writing a prompt for an implementation agent.
Update when: a slice, a step of one or a work-stream item lands (delete it, and update the statuses in the architecture and the coverage table), or the scope, order or way of working changes.

The calculation and the saved formats are ported: every
[coverage](design/reproduction.md#coverage) row is Done, Deferred or Adopter.
The library audit findings are fixed, or deferred until a measured need. The
remaining work rebuilds the desktop around the prototype's working parts, then
checks reproduction on a full project and prepares the release. Each slice
follows the [three port steps](design/reproduction.md#how-a-port-is-done). No
slice waits for a lab session or for an open decision.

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
- **No format versions yet.** Settings, project and export files carry no
  format version until users need one. The changelog lists each change to a
  file. Files from earlier development builds are disposable, and OscarKit
  reads none of their earlier forms.
- **Guides follow public changes.** The guides describe the current inspector
  and library. A slice that changes a public name, setting, export column or
  documented behavior updates the affected guides and glossary entries in the
  same commit. A desktop slice may leave the walkthrough and its picture for
  the documentation pass, which rewrites the guides for the rebuilt desktop.

## How a slice is run

Run one slice at a time, on `main`; its steps run back to back in one
session. Only one session edits a repository at a time. Commit each step once
items 1–6 below hold and a review agent has checked its diff. Then run the
harness on that commit if item 7 asks for it. The user reviews the desktop
slices for their look and feel.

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
   difference before the next step. A step that changes no library code
   touches no column and needs no run.
8. The finished step, slice or work-stream item is deleted from this
   roadmap. The first remaining item of each stream is then the next task.

### Prompt for an implementation agent

> Implement the *name* slice in `.context/roadmap.md`, step by step. Read
> `AGENTS.md`, `CONTRIBUTING.md`, `.context/project.md`, the slice and the
> design sections it names, and the port map in `.local/reference.md`. Work
> on `main`. Meet the definition of done for each step, including the harness
> run from the prototype when the step changes the library, before starting
> the next. Then stop, and report what changed, the tests added, every
> difference from the prototype, and any question left open.

### Work streams

Each stream lists its remaining items in order. Whoever finishes an item
deletes it. Work in the prototype is recorded in its transition plan, which
`.local/reference.md` locates.

| Stream | Where | Remaining items, in order |
| --- | --- | --- |
| OscarKit slices | A session here, one slice at a time | The slices below, in order |
| Reader survey (optional) | Any session; public sources only | List the export formats of other acquisition and analysis programs, and whether the generic column mapping reads each. Stop at that list. |

## Desktop

The desktop phase rebuilds the inspector on the
[desktop design](design/desktop.md), which names each view, control and
[library call](design/desktop.md#library-calls). The library needs no change
to start it. Each slice lists its steps in order, and each step is one
commit. A step that needs a library change says so.

### Desktop frame

Replace the one-class inspector with a Qt-free view model and thin Qt views.
Every action the inspector offers now keeps working. Read the
[view model](design/desktop.md#a-view-model-without-qt),
[background computation](design/desktop.md#background-computation-and-stale-results)
and [parts to lift](design/desktop.md#parts-to-lift-and-parts-to-leave).

| Step | Deliverable | Check |
| --- | --- | --- |
| View model | `InspectorModel` without Qt: selection, navigation across recordings, windows and ROIs, wanted requests in priority order, a cache keyed by the request and stale-result rejection. A synchronous compute service serves the tests. | Results that arrive out of order never replace the current one. Navigation follows the [key table](design/desktop.md#navigation-and-drawing). A test shows that the model imports no Qt. |
| Views and jobs | A `desktop` package whose Qt views render the model. A thread pool runs one measurement at a time and returns it through a queued signal. Raw, corrected and detector panels for each readout on linked time axes, with the prototype's trace helpers, plot bundles and plot style. Opening a file, the interval prompt, windows, exclusions, undo, redo, saving, re-import and export run through the model. Labels use the glossary's terms. | The inspector tests and the prototype's generic desktop tests pass on the new structure. A stale result is never drawn. Plotted samples match a script for two readouts. |
| Overlay, events and preferences | The overlay of two readouts. Event points with tooltips, and the event-point dialog in step with the **View** menu. Keyboard navigation. [Display preferences](design/desktop.md#display-preferences) saved for each project in the user's configuration folder. | A tooltip gives the window, ROI, time with units, threshold and cycle. Preferences never reach settings, identities, curation or exports. |
| Benchmark | The prototype's latency benchmark, adapted to the manufactured project | The [budgets](design/architecture.md#performance-budgets) hold on a named machine. The machine, versions, workload and median times are kept beside the benchmark. |

A project loads every recording's samples when it opens. If opening misses
its budget, load each recording's samples on first use instead. That is a
library change
([deferred features](design/architecture.md#deferred-with-the-need-that-would-justify-each)).

### Desktop settings

Change a setting and see its effect on the selected observation at once. Read
[settings preview](design/desktop.md#settings-preview) and
[which controls belong together](design/desktop.md#which-controls-belong-together).

| Step | Deliverable | Check |
| --- | --- | --- |
| Editor | A settings editor generated from `SETTING_FIELDS` for the baseline, detector input, detectors and spectrum, with one field for each shared setting. Display units convert to seconds and hertz. **Save** and **Revert**. | One shared value changed for two readouts appears in both detector inputs and in the exported settings. A value typed in minutes is stored in seconds. |
| Live preview | `preview_settings` measures on a preview draft, and its results are labelled **Preview**. Reverting draws the saved result from the cache. | A changed setting redraws the selected observation within the budget. An export during a preview writes the saved settings. |

If the preview misses its budget, profile it first. Then let `analyze` reuse a
prepared input when only detector settings change. Under the `all_segments`
policy, a segment's spectrum can also be skipped when no guide needs it, as
long as the segment keeps its search range
([decision register](design/decisions.md#questions-with-a-later-trigger)).

### Desktop curation

Edit windows and inclusion on the trace. Read the
[researcher workflow](design/workflow.md) and
[navigation and drawing](design/desktop.md#navigation-and-drawing).

| Step | Deliverable | Check |
| --- | --- | --- |
| Bounds | Draggable bounds with a wide hit area, one-sample steps and numeric entry. A cheap preview while a bound moves, and the full calculation after a short pause. | Trim, undo, redo, save and reopen give Python's native indices. Other windows keep their events. Affected markers clear at once. |
| Proposals, scopes and saving | Windows proposed from protocol marks and accepted explicitly. Inclusion at four scopes with reasons, and notes. **Save project** lists the pending changes before writing, and saves run off the main thread. | Each decision survives saving and reopening. Saving a note in a 50-recording project keeps the main thread within its [budget](design/architecture.md#performance-budgets). |

If a moving bound needs a cheaper preview than a full calculation, add the
deferred `steps` argument
([deferred features](design/architecture.md#deferred-with-the-need-that-would-justify-each)).
If a save still blocks, encode only the recordings that changed.

### Desktop spectra and availability

Show what was analyzed, what was not and why, and export from the desktop.

| Step | Deliverable | Check |
| --- | --- | --- |
| Spectrum and availability | A spectrum panel with bands and the search range. Plateau states, segments, bridges and excluded spans. Blanks explained in place. | Each drawn element matches its exported record. Pending, failed, excluded, unavailable and zero-event states look different. |
| Export | Export from the desktop in its own thread pool. The library also writes the feature table as `features.xlsx` on request, with the `excel` extra. Every string cell gets the data type `s`; otherwise openpyxl stores a string that starts with `=` as a formula and `#N/A` as an error. | A note `=1+1`, a value `#N/A` and a genotype `+/+` reopen as string cells, checked by their data type, and numbers stay numbers. The desktop responds at least as quickly as the prototype on a project of similar size. |

## After the desktop

| Step | Deliverable | Done when |
| --- | --- | --- |
| Reproduction check | The prototype converts a copy of its project, and the harness compares the full feature table | Its [conditions](design/reproduction.md#done-when) hold |
| Documentation pass | Guides and the glossary for the rebuilt desktop and the final names, with every synonym. A measurement reference with idealized diagrams of a peak cycle and a plateau cycle, drawn by OscarKit from manufactured waveforms so each label matches the code. The diagrams show where each near-duplicate plateau pair differs: `cycle_up_to_up` against `up_to_up`, and state width against `up_to_down_s`. A settings reference and the column dictionary generated from the catalogs. | The starter walkthrough works from an installed wheel |
| Collaborator handoff and lab session | The user chooses when to hand the study to its collaborator, once the desktop works at the prototype's level. Ask the [lab questions](design/decisions.md#lab-session) in the first session. | The findings have changed or confirmed labels, packaging and priorities |
| Feature inspection | Scope a feature table, feature plots and model results from the exported feature table ([later questions](design/decisions.md#questions-with-a-later-trigger)) | The user has chosen what joins the desktop, and whether before 1.0 |
| Release 1.0 | The changelog, settled citation and credit, and installed distributions tested on the supported platforms | The release is tagged |

**Publish the repository** at any point: the user confirms the name and
pushes. CI then covers Linux, macOS and Windows.
