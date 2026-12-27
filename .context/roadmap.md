# Roadmap to version 1.0

Purpose: order the remaining work and define when an implementation step is complete.
Read when: choosing the next task or starting, reviewing or finishing a slice.
Update when: a task lands or the scope, order or way of working changes. Remove completed tasks.

Run the [saved-project trial](#project-views) alongside the
[documentation pass](#after-the-desktop). Choose
[installation](design/decisions.md#installation) before the lab session.

## Working rules

- For a numerical port, follow the [port modes and checks](design/reproduction.md#how-a-port-is-done).
  Back each numerical test with an analytical or hand-derived answer.
  Resolve discrepancies against the [method contract](design/methods.md).
- For new or adapted work, use the [glossary](../docs/glossary.md).
  Keep guides in step with the inspector under the
  [contributor conventions](../CONTRIBUTING.md#conventions).
- For settings, project or export changes, follow the
  [file compatibility policy](design/architecture.md#public-api-and-conventions).
  Record each format change in the changelog.

## How a slice is run

Run one slice at a time on `main`, with one session editing a repository.
Complete its steps back to back in that session. For each step, meet items
1–6 below and have a review agent check the diff. Make one commit per step.
Run any comparison required by item 7 on that commit before starting the
next step. The user reviews the look and feel of desktop changes.

### Definition of done

1. `uv run pytest`, `uv run mypy` and `uv run pre-commit run --all-files` pass.
2. Reproduced values are unchanged, or each change is an intended difference
   with a manufactured case in the [method contract](design/methods.md#intended-differences-from-the-prototype).
3. New tests follow the [test layers](../CONTRIBUTING.md#tests) and identify
   the source of each expected value.
4. The method contract, the [coverage table](design/reproduction.md#coverage)
   and the architecture's statuses describe the code as committed.
5. Tracked files pass the private-pattern check in `.local/reference.md`.
6. The changelog, guides and glossary meet the
   [public change conventions](../CONTRIBUTING.md#conventions).
7. Run the harness from the prototype for numerical ports of shared
   quantities and explicit compatibility checks. The [completed comparison](design/reproduction.md#done-when)
   ends routine runs for other changes. Follow the prototype's `AGENTS.md`
   and transition plan. Update its adapter as needed. Commit any adapter
   changes and the result record on the prototype's `main`. Bring back only
   a pass or a manufactured counterexample. Resolve unexplained differences
   before the next step.
8. Remove finished steps and items from this roadmap. The first remaining
   item of each stream becomes its next task.

### Prompt for an implementation agent

> Implement the *name* slice in `.context/roadmap.md`, step by step. Read
> `AGENTS.md`, `CONTRIBUTING.md`, `.context/project.md`, the slice and the
> design sections it names, and the port map in `.local/reference.md`. Work
> on `main`. Meet the definition of done for each step, including any
> comparison required by item 7, before starting the next. Then stop,
> and report what changed, the tests added, every
> difference from the prototype, and any question left open.

### Work streams

The OscarKit slices below run in order. The prototype's transition plan
tracks work there. `.local/reference.md` locates that plan.

**Optional reader survey.** In any session, use public sources to list
other programs' export formats and whether the generic column mapping
reads each. Stop at that list.

## Desktop

Use the [task checks](../tests/desktop/README.md#verify-one-task-at-a-time)
and [desktop design](design/desktop.md). Review a changed task at laptop size.
Keep display choices, measurement settings and curation separate.

### Project views

**Try the relationship plot.** Choose one readout and ROI level in a saved
project. Compare the spectral period with both reference intervals.
Follow a harmonic match, a mismatch and a [one-sided observation](../tests/desktop/README.md#compare-saved-features)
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
| Documentation pass | Check the guides, walkthrough and picture against the inspector. List earlier names in the glossary. Draw a peak cycle and a plateau cycle with OscarKit using manufactured waveforms. In the measurement reference, distinguish `cycle_up_to_up` from `up_to_up` and state width from `up_to_down_s`. Generate the settings reference and column dictionary from the catalogs. | The starter walkthrough works from an installed wheel |
| Collaborator handoff and lab session | The user chooses when to hand the study to its collaborator, once the desktop works at the prototype's level. Ask the [lab questions](design/decisions.md#lab-session) in the first session. | The findings have changed or confirmed labels, packaging and priorities |
| Release 1.0 | The changelog, settled citation and credit, and installed distributions tested on the supported platforms | The release is tagged |

The user can push the [development code](project.md#sharing-and-reuse)
at any point. Check CI on Linux, macOS and Windows before release.
