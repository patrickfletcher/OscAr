# Context Index

Purpose: list every context document in this project and when to read it.
Read when: at the start of work, alongside `.context/project.md`, to choose what else a task needs.
Update when: never by hand; `spctx sync-index` regenerates this file when a document under `.context/` is added, renamed, or removed, or its opening lines change.

`.context/project.md` holds the project's current state and `.context/scientific-practice.md` its scientific safeguards. Every other Markdown file under `.context/`, in any folder, is linked below with the `Purpose` and `Read when` lines from its top; a file missing either is listed by its link alone.

To add a document, create it under `.context/` with `Purpose`, `Read when`, and `Update when` lines at the top, then run `spctx sync-index .`. Context describes the project as it is now: a file that is not current context belongs elsewhere in the repository, and history belongs in Git.

<!-- BEGIN GENERATED CONTEXT INVENTORY -->
- [design/architecture.md](design/architecture.md)
  - Purpose: define library boundaries, data flow, file formats and the reasons behind them.
  - Read when: implementing or restructuring a feature, or checking whether a change fits the design.
- [design/comparison.md](design/comparison.md)
  - Purpose: define a comparison between windows, the evidence that stays beside each value, and what OscarKit hands to a figure or a statistical model.
  - Read when: working on the comparison, choosing or grouping features, adding a cohort plot, or preparing data for a model.
- [design/decisions.md](design/decisions.md)
  - Purpose: hold the choices still open, the ideas set aside and what would bring each back.
  - Read when: planning work that depends on an open choice, or considering an idea that may have come up before.
- [design/desktop.md](design/desktop.md)
  - Purpose: state what each view is for, the interaction rules that protect measurements and the reasons behind them.
  - Read when: changing the inspector's views, controls, navigation, drawing or background computation.
- [design/methods.md](design/methods.md)
  - Purpose: define the calculations, when each result is available and how to check it.
  - Read when: implementing or checking a measurement, interpreting its status or assessing a change in a result.
- [design/oscillations.md](design/oscillations.md)
  - Purpose: work out how OscarKit should help someone answer "does it oscillate?" and "how many oscillate?".
  - Read when: changing how detector and spectrum evidence is combined, named, displayed or counted, or writing guidance about it.
- [design/sources.md](design/sources.md)
  - Purpose: keep one list of the outside work behind design choices, with what was read and what OscarKit takes from it.
  - Read when: checking the basis for a design choice, citing a source or adding one.
- [design/workflow.md](design/workflow.md)
  - Purpose: explain how a recording becomes curated windows and observations, what each saved decision means and at which scope it acts.
  - Read when: changing import, windows, metadata, exclusions, saving or the cohort view.
- [known-issues.md](known-issues.md)
  - Purpose: list what can block, mislead or slow someone using OscarKit today.
  - Read when: planning work, preparing a trial or explaining unexpected behavior.
- [roadmap.md](roadmap.md)
  - Purpose: show what is ready, what waits and on what, and when each item is done.
  - Read when: choosing the next task or starting, reviewing or finishing one.
<!-- END GENERATED CONTEXT INVENTORY -->
