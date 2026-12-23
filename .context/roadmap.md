# Roadmap to version 1.0

Purpose: order the remaining work into slices, each with a deliverable, a check and a stopping point, and say how a slice is run and when it is done.
Read when: choosing the next task, starting or finishing a slice, or writing a prompt for an implementation agent.
Update when: a slice, a step of one or a work-stream item lands (delete it, and update the statuses in the architecture and the coverage table), or the scope, order or way of working changes.

The calculation, saved formats and [core inspector workflow](design/desktop.md#working-now)
are in place. Every [coverage](design/reproduction.md#coverage) row is Done,
Deferred or Adopter. The immediate question is whether someone can recover
a comparison from a saved project. Keep that trial small so the
[full-project comparison](#after-the-desktop) can expose remaining
compatibility problems before handoff.

## Working rules

- **Port in [three steps](design/reproduction.md#how-a-port-is-done).** Keep one
  commit per step. The next slice can start before the lab session or
  installation decision.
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

Use the [task checks](../tests/desktop/README.md#verify-one-task-at-a-time)
and [desktop design](design/desktop.md). Review a changed task at laptop size.
Keep display choices, measurement settings and curation separate.

### Project views

**Recommended next slice.** Reconstruct one comparison from the
[saved feature exercise](../tests/desktop/README.md#compare-saved-features).
Ask which ROIs supply values on both sides of the first switch in A → B → A. Repeat at the
second switch. A change in the pool of contributors can look like a reversal.

1. **Make a worked Python example.** Read a fresh export and specify
   the two window IDs for each recording. Start with
   raw mean, corrected window spread and mean peak crossing interval.
   Return the two source keys, values, units, reasons and difference where
   available. Check against the [expected contributors](design/feature-scope.md#which-observations-support-a-contrast)
   and the [two-recording case](design/feature-scope.md#what-a-downstream-script-needs).
   A reader should be able to run the example without Qt or the original traces.
2. **Try the same question in the inspector.** Start in **Features**, follow
   **Window order** and use **Diagnostics** to inspect the IDs behind
   **Available in both**. Explain one missing interval from its trace.
   Switch from ROI to donor counts. Return to the same comparison.
   [Check export separately](../tests/desktop/README.md#keep-the-review-passes-separate)
   after reopening the project. Filter the view and verify the full export.
   Match keys, reasons and values for the same windows at the saved revision.

**Stop when** both routes identify the same ROIs for each switch and the
researcher can explain why **Available in both** can include more IDs.
If a row is lost, duplicated or attributed to the wrong
window, correct that first. If only the meaning of a count is unclear,
try clearer wording with the same example. Try an occurrence selector only
if finding the exact windows remains difficult. If several windows could
represent one exposure, record the unresolved mapping and consult the
recording notes. Avoid guessing from label order.

Then proceed to the [reproduction check](#after-the-desktop). The example
can also inform [selected outputs](design/feature-scope.md#what-should-a-selection-change)
without committing to a new file format, feature set or statistical model.

### Follow-up questions

Keep these checks available when the relevant case arises. They can run
alongside the handoff preparations.

| Trigger | Decision and check |
| --- | --- |
| Known ROI families or a disputed parent | Compare [estimates and recorded outlines](design/desktop.md#optional-roi-map) with known assignments. Separate wrong links, missed children, unresolved cases and small independent ROIs held back. Decide whether to adjust suggestions or allow confirmation of an independent ROI. |
| A support problem is hard to locate | Try [shared diagnostic counts](design/desktop.md#choosing-features-and-diagnostics) with a short window that has timing but no usable spectrum. Add a control if it helps find the contributing observations. |
| A figure is needed for a specific question | Sketch [one intended comparison](design/feature-scope.md#which-observations-would-a-figure-show) and name the unit behind each point. Check missing values and repeated exposures before choosing new axes or feature groups. |
| Recording metadata will drive analysis | Use the [matrix](../tests/desktop/README.md#compare-the-design) to test whether to save the biological unit choice. Revisit [column definitions](design/workflow.md#entering-recording-metadata) before consuming metadata as numbers. |

Collect remaining [workflow questions](design/decisions.md#lab-session)
during use. Keep additional styling and [maintenance](design/desktop.md#maintenance-decisions)
tied to observed difficulty.

## After the desktop

| Step | Deliverable | Done when |
| --- | --- | --- |
| Reproduction check | The prototype converts a copy of its project, and the harness compares the full feature table | Its [conditions](design/reproduction.md#done-when) hold |
| Documentation pass | Guides and the glossary for the rebuilt desktop and the final names, with every synonym. A measurement reference with idealized diagrams of a peak cycle and a plateau cycle, drawn by OscarKit from manufactured waveforms so each label matches the code. The diagrams show where each near-duplicate plateau pair differs: `cycle_up_to_up` against `up_to_up`, and state width against `up_to_down_s`. A settings reference and the column dictionary generated from the catalogs. | The starter walkthrough works from an installed wheel |
| Collaborator handoff and lab session | The user chooses when to hand the study to its collaborator, once the desktop works at the prototype's level. Ask the [lab questions](design/decisions.md#lab-session) in the first session. | The findings have changed or confirmed labels, packaging and priorities |
| Further feature inspection | Scope additional column choices, feature plots and model results ([later questions](design/decisions.md#questions-with-a-later-trigger)) | The user has chosen what joins the desktop, and whether before 1.0 |
| Release 1.0 | The changelog, settled citation and credit, and installed distributions tested on the supported platforms | The release is tagged |

The user can push the [development code](project.md#sharing-and-reuse)
at any point. Check CI on Linux, macOS and Windows before release.
