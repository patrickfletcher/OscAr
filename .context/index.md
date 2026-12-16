# Context Index

Purpose: list every context document in this project and when to read it.
Read when: at the start of work, alongside `.context/project.md`, to choose what else a task needs.
Update when: never by hand; `spctx sync-index` regenerates this file when a document under `.context/` is added, renamed, or removed, or its opening lines change.

`.context/project.md` holds the project's current state and `.context/scientific-practice.md` its scientific safeguards. Every other Markdown file under `.context/`, in any folder, is linked below with the `Purpose` and `Read when` lines from its top; a file missing either is listed by its link alone.

To add a document, create it under `.context/` with `Purpose`, `Read when`, and `Update when` lines at the top, then run `spctx sync-index .`. Context describes the project as it is now: a file that is not current context belongs elsewhere in the repository, and history belongs in Git.

<!-- BEGIN GENERATED CONTEXT INVENTORY -->
- [design/api.md](design/api.md)
  - Purpose: specify the data model, numerical behavior and interfaces for the port.
  - Read when: implementing a package feature or checking its result against a reference.
- [design/desktop.md](design/desktop.md)
  - Purpose: define the single-recording desktop workflow and its acceptance checks.
  - Read when: implementing file opening, navigation, editing or saved sessions.
- [design/reproduction.md](design/reproduction.md)
  - Purpose: state what version 1.0 must reproduce from the prototype, how a port is checked, and what is covered now.
  - Read when: choosing the next method, porting one, or judging whether a redesign may change a value.
- [design/trace-inspector.md](design/trace-inspector.md)
  - Purpose: describe navigation, traces, settings and editing in one recording.
  - Read when: changing what the inspector shows or how a researcher selects and edits an observation.
- [design/vocabulary.md](design/vocabulary.md)
  - Purpose: propose one term for each concept in code, exports, settings and guides, with alternatives and a recommendation for the user to resolve.
  - Read when: naming a type, field, export column, setting or control, or resolving one of its decisions.
- [design/workflow.md](design/workflow.md)
  - Purpose: define the first lab exercise, session persistence and the scope of project edits.
  - Read when: designing the installed example, file mapping, reopening or cohort export.
<!-- END GENERATED CONTEXT INVENTORY -->
