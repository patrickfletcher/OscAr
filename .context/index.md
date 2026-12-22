# Context Index

Purpose: list every context document in this project and when to read it.
Read when: at the start of work, alongside `.context/project.md`, to choose what else a task needs.
Update when: never by hand; `spctx sync-index` regenerates this file when a document under `.context/` is added, renamed, or removed, or its opening lines change.

`.context/project.md` holds the project's current state and `.context/scientific-practice.md` its scientific safeguards. Every other Markdown file under `.context/`, in any folder, is linked below with the `Purpose` and `Read when` lines from its top; a file missing either is listed by its link alone.

To add a document, create it under `.context/` with `Purpose`, `Read when`, and `Update when` lines at the top, then run `spctx sync-index .`. Context describes the project as it is now: a file that is not current context belongs elsewhere in the repository, and history belongs in Git.

<!-- BEGIN GENERATED CONTEXT INVENTORY -->
- [design/architecture.md](design/architecture.md)
  - Purpose: describe the design OscarKit is built to: layers, data model, settings, computation, results, readers, projects, exports and what the desktop needs from the library.
  - Read when: implementing or restructuring a package feature, or judging whether a change fits the design.
- [design/decisions.md](design/decisions.md)
  - Purpose: list the choices still open, with options, a recommendation and a due point; the questions scoped for later; pointers to settled choices; and the questions for a lab session.
  - Read when: before a slice that a listed decision affects, when naming anything, or when resolving a decision.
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
  - Purpose: state what version 1.0 must reproduce from the prototype, how a port is done and checked, what is captured and covered now, and how a prototype project is converted.
  - Read when: choosing the next method, porting or checking one, or judging whether a redesign may change a value.
- [design/workflow.md](design/workflow.md)
  - Purpose: describe the researcher's path from one recording to an export of many, what each saved decision means and at which scope it acts.
  - Read when: designing the starter, file mapping, adding recordings, saving, the measurability preview or the cohort view.
- [roadmap.md](roadmap.md)
  - Purpose: order the remaining work into slices, each with a deliverable, a check and a stopping point, and say how a slice is run and when it is done.
  - Read when: choosing the next task, starting or finishing a slice, or writing a prompt for an implementation agent.
<!-- END GENERATED CONTEXT INVENTORY -->
