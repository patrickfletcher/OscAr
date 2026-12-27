# Context Index

Purpose: list every context document in this project and when to read it.
Read when: at the start of work, alongside `.context/project.md`, to choose what else a task needs.
Update when: never by hand; `spctx sync-index` regenerates this file when a document under `.context/` is added, renamed, or removed, or its opening lines change.

`.context/project.md` holds the project's current state and `.context/scientific-practice.md` its scientific safeguards. Every other Markdown file under `.context/`, in any folder, is linked below with the `Purpose` and `Read when` lines from its top; a file missing either is listed by its link alone.

To add a document, create it under `.context/` with `Purpose`, `Read when`, and `Update when` lines at the top, then run `spctx sync-index .`. Context describes the project as it is now: a file that is not current context belongs elsewhere in the repository, and history belongs in Git.

<!-- BEGIN GENERATED CONTEXT INVENTORY -->
- [design/architecture.md](design/architecture.md)
  - Purpose: define library boundaries, data flow, public interfaces and file formats.
  - Read when: implementing or restructuring a feature, or checking whether a change fits the design.
- [design/decisions.md](design/decisions.md)
  - Purpose: identify open choices, when to revisit them and what evidence would help.
  - Read when: planning work that depends on an open choice or preparing the lab session.
- [design/desktop.md](design/desktop.md)
  - Purpose: define what the desktop shows, how a researcher navigates and edits, and how the desktop uses the library.
  - Read when: changing the inspector's views, controls, navigation, drawing or background computation.
- [design/feature-scope.md](design/feature-scope.md)
  - Purpose: choose which research questions need space in the inspector, which the library already answers and which need new work.
  - Read when: choosing a feature group, comparing interface designs or considering a new measurement or contrast.
- [design/methods.md](design/methods.md)
  - Purpose: state the numerical rules, availability conditions, statuses, intended differences and comparison tolerances that each calculation follows.
  - Read when: implementing, porting or checking a calculation, or judging whether a change alters a reproduced value.
- [design/reproduction.md](design/reproduction.md)
  - Purpose: define the version 1.0 reproduction target, coverage and checks.
  - Read when: porting or restructuring a method, comparing results or converting a prototype project.
- [design/workflow.md](design/workflow.md)
  - Purpose: describe the researcher's path from one recording to an export of many, what each saved decision means and at which scope it acts.
  - Read when: designing the starter, file mapping, adding recordings, saving, the measurability preview or the cohort view.
- [roadmap.md](roadmap.md)
  - Purpose: order the remaining work and define when an implementation step is complete.
  - Read when: choosing the next task or starting, reviewing or finishing a slice.
<!-- END GENERATED CONTEXT INVENTORY -->
