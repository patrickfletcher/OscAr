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

Use the [task checks](../tests/desktop/README.md#verify-one-task-at-a-time)
for each step. Preserve the distinction between display choices, measurement
settings and curation. Review the changed task at laptop size. Ask for a
design choice when it changes what the next step should do.

### Desktop spectra and availability

Show what was analyzed, what was not and why, and export from the desktop.

| Step | Deliverable | Check |
| --- | --- | --- |
| Plateau states | Show high, low and unknown on demand along the detector input. Distinguish a censored end from a transition. Avoid adding a toolbar button for each layer. | Compare boundaries and censoring with `states.csv` on a manufactured interrupted trace. Check both layouts. Zooming must not turn a clipped edge into a transition. |
| Unavailable values | Explain blank results in place. Distinguish the number of visible markers from complete cycles and usable crossing intervals. | On flat and interrupted traces, trace each explanation to a returned status. Distinguish pending, failed, excluded, unavailable and zero events. |
| Sample exclusions | [Select samples](design/desktop.md#selecting-samples-to-exclude) under **Inclusion and notes**. Require a reason and support restoring samples. | Check readout, ROI and window scope, overlapping rules, undo, save, reopen and export on the interrupted example. |
| Background export | Move the existing CSV export to its own thread pool. Identify the saved revision or single recording being exported and report failures. | Compare the files with a direct export of the same inputs. Navigate during export. The desktop responds at least as quickly as the prototype on a project of similar size. |
| Feature workbook | With the `excel` extra, let the library also write `features.xlsx` on request. Give every string cell type `s`. Otherwise openpyxl stores leading `=` as a formula and `#N/A` as an error. | A note `=1+1`, a value `#N/A` and a genotype `+/+` reopen as string cells, checked by their data type, and numbers stay numbers. |

### Project views to scope with the trace workflow

Review the [proposed views](design/desktop.md#proposed-views) with the
[larger example](../tests/desktop/README.md#browse-a-larger-project).
Keep the same explorer as the recording list grows. Try revisiting one
child in two repeated exposures at laptop size.

Review the [trace controls](design/desktop.md#trace-controls) for clutter
once the diagnostic layers and sample editor work. Keep the segment strip
for now. Compare the current automatic display with an optional **Show
diagnostics** control, including starting with it off. Check whether users
still notice exclusions, find their reasons and distinguish visible markers
from complete cycles. Try moving marker totals to hover text on long protocols.
Keep these display preferences independent of measurement and curation.

Use the [matrix](../tests/desktop/README.md#compare-the-design)
to decide whether to save a biological unit designation. Revisit
[column definitions](design/workflow.md#entering-recording-metadata)
before consuming recording metadata as numbers.

Scope **Diagnostics** and **Features** together on one saved export.
Start with one crossing interval feature for one readout. Reconcile each planned row with its inclusion,
support and availability. Check counts of distinct and paired units against
the contributing IDs. Return to the selected trace and back to the same row.
Keep the [review passes](../tests/desktop/README.md#keep-the-review-passes-separate)
for project persistence and export distinct from layout review.

## After the desktop

| Step | Deliverable | Done when |
| --- | --- | --- |
| Reproduction check | The prototype converts a copy of its project, and the harness compares the full feature table | Its [conditions](design/reproduction.md#done-when) hold |
| Documentation pass | Guides and the glossary for the rebuilt desktop and the final names, with every synonym. A measurement reference with idealized diagrams of a peak cycle and a plateau cycle, drawn by OscarKit from manufactured waveforms so each label matches the code. The diagrams show where each near-duplicate plateau pair differs: `cycle_up_to_up` against `up_to_up`, and state width against `up_to_down_s`. A settings reference and the column dictionary generated from the catalogs. | The starter walkthrough works from an installed wheel |
| Collaborator handoff and lab session | The user chooses when to hand the study to its collaborator, once the desktop works at the prototype's level. Ask the [lab questions](design/decisions.md#lab-session) in the first session. | The findings have changed or confirmed labels, packaging and priorities |
| Feature inspection | Scope a feature table, feature plots and model results from the exported feature table ([later questions](design/decisions.md#questions-with-a-later-trigger)) | The user has chosen what joins the desktop, and whether before 1.0 |
| Release 1.0 | The changelog, settled citation and credit, and installed distributions tested on the supported platforms | The release is tagged |

The user can push the [development code](project.md#sharing-and-reuse)
at any point. Check CI on Linux, macOS and Windows before release.
