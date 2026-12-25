# Roadmap to version 1.0

Purpose: order the remaining work into slices, each with a deliverable, a check and a stopping point, and say how a slice is run and when it is done.
Read when: choosing the next task, starting or finishing a slice, or writing a prompt for an implementation agent.
Update when: a slice, a step of one or a work-stream item lands (delete it, and update the statuses in the architecture and the coverage table), or the scope, order or way of working changes.

The calculation, saved formats and [core inspector workflow](design/desktop.md#working-now)
are in place. The [full-project comparison](design/reproduction.md#done-when)
passed. Try the [steady-state bundles](#project-views) and continue the
[documentation pass](#after-the-desktop) alongside first use.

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
7. Use the harness for [numerical ports](design/reproduction.md#checking-a-numerical-port)
   of shared quantities and for explicit compatibility checks. The
   [completed comparison](design/reproduction.md#leaving-the-cross-checks)
   ends routine runs for other changes. Run the harness on the step's
   commit from the prototype, following its `AGENTS.md` and transition plan.
   Update the adapter there as needed. Commit the adapter changes
   and the result record on the prototype's `main`. Bring back only a pass
   or a manufactured counterexample. Resolve unexplained differences
   before the next step.
8. The finished step, slice or work-stream item is deleted from this
   roadmap. The first remaining item of each stream is then the next task.

### Prompt for an implementation agent

> Implement the *name* slice in `.context/roadmap.md`, step by step. Read
> `AGENTS.md`, `CONTRIBUTING.md`, `.context/project.md`, the slice and the
> design sections it names, and the port map in `.local/reference.md`. Work
> on `main`. Meet the definition of done for each step, including any
> comparison required by item 7, before starting the next. Then stop,
> and report what changed, the tests added, every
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

**Try the relationship plot.** Choose one readout and ROI level in a saved
project. Compare the spectral period with both reference intervals.
Follow a match, a mismatch and a [one-sided observation](../tests/desktop/README.md#compare-saved-features)
to their traces when available. Can the reader explain each case and
identify which used spectrum-guided smoothing? Stop with one comparison
worth presenting and its contributing observations. Record what the
reader needed to check before deciding whether to edit the project.

**Choose the next analysis.** If repeat exposures are the difficulty,
try one explicit pair of windows. If a consistent discrepancy is hard to
judge visually, test one [difference plot](design/feature-scope.md#which-observations-would-a-figure-show).
Before a mixed-effects view,
recover a [single contrast](design/workflow.md#cohort-results-and-models)
from the export with its units, contributing keys, omitted rows and reasons.

**Prepare the exercise.** Give a reader the wheel, matching guides, a
fresh [practice project](../docs/compare-windows.md) and the comparison
script from the same checkout. The wheel includes **Open example…**.
Creating the repeated-condition project currently needs the test helpers.
Check the supplied folder on its own, outside the checkout. Stop when a
reader can start with the example and open the project without developer tools.

**Observe first use.** Give the tasks before showing the worked answers.
Record where the reader hesitates or gives a different prediction.

| Task | Check | What could change |
| --- | --- | --- |
| Follow a value to its source | Find the [practice peak](../docs/getting-started.md) in the export. In the saved project, explain a raw zero beside an unavailable spread. | If the reason is hard to find, improve the selected row's details before adding a diagnostic view. |
| Compare A → B → A | Identify the ROIs supplying mean peak crossing intervals at each switch. Explain why **Available in both** can include more ROIs. Count donors and distinguish IDs from rows. | Check the [answer](design/feature-scope.md#which-observations-support-a-contrast). Try an occurrence selector only if finding the windows is difficult. Verify the exposure order against recording notes before generalizing. |
| Predict the export | With the donor count open, predict which observations will appear. Compare the files with **Features** and the [inventory](design/architecture.md#exports). | Try a [scope cue](design/desktop.md#maintenance-decisions) if the prediction is wrong. A request to deliver a subset is a [separate choice](design/feature-scope.md#what-should-a-selection-change). |

If a task fails, change the smallest part that explains the failure and
repeat that task. Continue the reference guides while awaiting a reader.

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
| Documentation pass | Guides and the glossary for the rebuilt desktop and the final names, with every synonym. A measurement reference with idealized diagrams of a peak cycle and a plateau cycle, drawn by OscarKit from manufactured waveforms so each label matches the code. The diagrams show where each near-duplicate plateau pair differs: `cycle_up_to_up` against `up_to_up`, and state width against `up_to_down_s`. A settings reference and the column dictionary generated from the catalogs. | The starter walkthrough works from an installed wheel |
| Collaborator handoff and lab session | The user chooses when to hand the study to its collaborator, once the desktop works at the prototype's level. Ask the [lab questions](design/decisions.md#lab-session) in the first session. | The findings have changed or confirmed labels, packaging and priorities |
| Release 1.0 | The changelog, settled citation and credit, and installed distributions tested on the supported platforms | The release is tagged |

The user can push the [development code](project.md#sharing-and-reuse)
at any point. Check CI on Linux, macOS and Windows before release.
