# AGENTS.md

## Start Here

<!-- BEGIN SPCTX PROJECT CONTEXT ROUTING v1 -->
Read `.context/project.md` at the start of work. It gives the project's current state. `.context/index.md` lists every other context document and when to read it. Open only what the task needs.

Work is exploratory unless `.context/project.md` lists it under what later work depends on. For exploratory work:

- Move quickly, and keep negative and odd results.
- Give each consequential choice a one-line reason where you make it.
- No review marker, review document, or formal evidence record is required; do not add them by default. Keep useful observations and requested research notes. Say in your reply what the work showed and that it is provisional.
- Before a side investigation, name the decision it could change. If it could change none, list it as a lead.

Update context only when work changes an answer, the current focus, a protected input, or what later work depends on. Rewrite that part in place. Keep run history, unchanged items, and approvals in Git and the conversation. After you add, rename, or remove a document under `.context/`, run `spctx sync-index .`. The index is generated; never edit it by hand.

Use these procedures:

- `.agents/skills/spctx-project-context/SKILL.md` to set up, refresh, review, or upgrade context.
- `.agents/skills/spctx-scientific-change/SKILL.md`, with `.context/scientific-practice.md`, to change what later work depends on or to prepare a result for publication.
- `.agents/skills/spctx-literature/SKILL.md` to find, check, and cite outside sources.
- `.agents/skills/spctx-public-writing/SKILL.md` to write for readers outside this work.

Change a protected input only when the request clearly means to. If a change would touch one as a side effect, say what would change and ask once. If an instruction conflicts with the scientific safeguards about what later work depends on, ask the user.
<!-- spctx 0.1.0.dev29 -->
<!-- END SPCTX PROJECT CONTEXT ROUTING v1 -->

## Project Essentials

Use **OscarKit** for the application, `oscarkit` for the Python package
and **OscAr** for the MATLAB toolbox and repository.

- **Environment.** From the repository root, run `uv sync --all-extras`.
  This creates `.venv` with the Python in `.python-version`, the desktop
  dependencies and the `dev` and `context` groups. Run tools through
  `uv run` in this project. Never use system Python or another project's environment.
- **Checks.** Run `uv run pytest`, `uv run mypy`, `uv run pre-commit run --all-files`
  and `uv build`. Set `QT_QPA_PLATFORM=offscreen` for desktop tests without a display.
- **Context tools.** Use `uv run spctx` from the `context` group.
  `uv run spctx check . --inventory` reports structure only. Also run
  `uv run spctx sync-index .` when a document's opening lines change.
  To upgrade, change the tag in `pyproject.toml`,
  run `uv lock --upgrade-package scientific-project-context` and
  `uv sync --all-extras`, then inspect `uv run spctx upgrade . --dry-run`.
- **Conventions.** Follow [CONTRIBUTING.md](CONTRIBUTING.md) and the
  [architecture](.context/design/architecture.md). The numerical library
  never imports Qt. Use the [glossary](docs/glossary.md) in code, labels,
  guides and replies. Use its first column for new and adapted work.
  Quote existing controls exactly. Keep other names for translation only.
  Do not introduce synonyms.

### Before changing a method or starting an item

- **Numerical changes.** Start with the [method contract](.context/design/methods.md).
  Check the rule against an independent expected result and the relevant
  [manufactured cases](tests/reference/README.md). Compare the same samples,
  settings and units. Restructuring preserves every measurement and status.
- **Roadmap items.** Follow the [working rules](.context/roadmap.md#working-rules)
  and [definition of done](.context/roadmap.md#definition-of-done).
  They specify the checks, review and commit sequence.

### Protected inputs and private material

- Check the [protected inputs](.context/project.md#scientific-work-evidence-and-outputs)
  before editing. Keep `matlab/` frozen. Test with manufactured data.
- This repository is public. Never commit experimental recordings,
  acquisition files, exports from experiments or absolute paths from a computer.
  Keep private study names, people's names, recording identities, paths, data and
  results out of tracked files and commit messages. Results include any
  finding, count or value measured on those recordings.
- Keep comparisons on experimental data outside this repository. Reduce a
  discrepancy to a manufactured case before adding it here. General methods,
  recording designs, settings and probe properties can inform the work.
- Check tracked files and the commit message for private material before
  committing. Where a local pattern list is configured, also run
  `git grep --untracked -n -i -E -f .git/info/private-patterns -- . ":!matlab" ":!uv.lock" ":!.local"`
  and review each match. Repeat the check before a public push.

## Writing

Write public guides for the biologist who performed the recording. Assume
they know their acquisition software and Excel. Give them a route through
the inspector before offering Python. The [starter walkthrough](docs/getting-started.md)
is the example. These rules adapt ASD-STE100 Simplified Technical English:

- One statement per sentence. Keep sentences under about 20 words for instructions and 25 for descriptions.
- Use active voice. Write instructions as commands.
- Give every value its units. Define abbreviations on first use.
- Use tables for comparisons and numbered lists for sequences. Keep paragraphs to five sentences or fewer.
- Lead guides and reports with the task or the observed behavior.
- Teach a practice through an example, a question or a step, with its reason.
  Leave out slogans and statements of what OscarKit always or never does.
- For a working feature, give the control's on-screen name, one result the
  reader can verify and the meaning of a blank or unavailable value. Keep
  future controls and implementation plans in the project context.

## Method Work

- Before a new method study, name the decision it can change and its stop rule.
- Prefer data-derived references, such as other ROIs, other recordings or time shifts, over new fitted background models.
- Develop versioned working rules while exploring, and measure their performance on named references. The user decides whether to rely on one.
- Extend a method marked parked only for a named question that could change a decision.

## Where Facts Live

Give each fact one home. Keep operational instructions here and their
scientific reasons in `.context/`. The generated index is the only list
of context documents.

- A new problem goes in [known issues](.context/known-issues.md).
- A new idea or open choice goes in the [decision register](.context/design/decisions.md).
- Work that closes a break in the route goes on the [roadmap](.context/roadmap.md).
- Leave the context alone when only the code changed. It must
  [earn its place](CONTRIBUTING.md#keeping-documentation-current).

Use the ignored `.scratch/` directory for temporary plans.

Follow the [documentation conventions](CONTRIBUTING.md#keeping-documentation-current)
as you work. Edit a single stale answer directly. Use `spctx-project-context`
to reconcile repeated or contradictory guidance across documents.
Limit cleanup to the topic at hand.

## When Guidance Conflicts

If an instruction conflicts with the safeguards in `.context/scientific-practice.md` about what later work depends on, rank does not settle it: ask the user. For exploratory work, follow the user's current instructions and note the conflict in one line. For other conflicts, use this order:

1. The user's current instructions.
2. This file.
3. Current project facts in `.context/project.md` and the other context documents.
4. Existing data, methods, code, tests, public docs, and established project conventions.
5. Your judgment, with important uncertainty visible.

Treat saved memories as shortcuts to check against current project evidence. If they disagree, follow the conflict guidance above and report the discrepancy.

## Working Style

1. Inspect this project before you ask. Ask directly when a missing answer about scientific meaning, permission, safety, or scope blocks safe work.
2. Take the smallest coherent step, and check it in proportion to what it could get wrong. The strictest standard applies only to publication: a public version that reproduces a published result for any reader.
3. Lead with what you found and what it means. Put logistics last and state each limit once.
   - Name things by what they are. Avoid numbered codes and role titles.
     Refer to people by name or as "the user".
   - Leave out what did not happen, what stayed unchanged and who approved it.
   - Avoid chains of negative qualifiers.
4. Treat clean structure as ready for review. Scientific, ethical, legal, release and publication decisions remain separate.
