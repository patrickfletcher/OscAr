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

For a numerical port, follow the [method checks](.context/design/reproduction.md#checking-a-numerical-port) and the [method contract](.context/design/methods.md). For a roadmap slice, meet its [definition of done](.context/roadmap.md#definition-of-done).
Use an independently expected result. Compare with the prototype where it measures the same quantity.

- **Reproduction first**: Version 1.0 must reproduce the prototype's measurements under its settings. Before porting or restructuring a method, read [the reproduction target](.context/design/reproduction.md) and the untracked `.local/reference.md`. That file locates the private prototype on this workstation and maps each of its modules to a [port mode](.context/design/reproduction.md#how-a-port-is-done). Keep OscarKit's verified code. Adapt the prototype's source for the rest, and redesign only where OscarKit's design differs. A restructuring change leaves every reproduced value unchanged.
- **Private material**: Keep the prototype's names and results out of tracked files and commit messages. Names cover the study, people, recording identities and paths. Results cover its recordings and any finding, count or value measured on them. Its methods, code, settings, recording designs and technical knowledge, such as probe properties, are fine to use. Run the private-pattern check in `.local/reference.md` before committing. Comparisons on real recordings run in the prototype. Bring back only a pass or a manufactured counterexample.
- **What this project is**: The Python successor to the MATLAB OscAr toolbox: a library and an optional desktop application that measure oscillations in imaging time series. Use OscarKit for the application and `oscarkit` for the Python package. `.context/project.md` gives the current state.
- **Environment**: From the repository root, `uv sync --all-extras` creates `.venv` with Python from `.python-version`, the `gui` extra, and the `dev` and `context` dependency groups. Run every tool through `uv run`. Do not use system Python or another project's environment.
- **Run and test**: From the repository root: `uv run pytest`, `uv run mypy`, `uv run pre-commit run --all-files` and `uv build`. Set `QT_QPA_PLATFORM=offscreen` for desktop tests without a display.
- **Protected inputs**: This repository is public. Never commit recordings, acquisition files or exports from experiments, absolute paths from a computer, or the names, data or results of private research projects; test with manufactured data. `matlab/` is frozen.
- **Conventions**: [CONTRIBUTING.md](CONTRIBUTING.md) holds the code, design, test and commit conventions. Keep durable interface decisions in `.context/` and disposable plans in the ignored `.scratch/` directory. Reserve `docs/` for public guides and reference. The tracked context is visible in the public repository and must be suitable for sharing. Use the terms in the first column of [docs/glossary.md](docs/glossary.md), in code and in text; its other names are for translation only. New and adapted code uses them at once; the [roadmap's working rules](.context/roadmap.md#working-rules) say when the inspector and guides follow. Add no other synonyms. Design work follows the [architecture](.context/design/architecture.md). The numerical library never imports Qt.
- **Context tools**: `spctx` is in this project's `context` dependency group; run it as `uv run spctx`. To upgrade it, change its tag in `pyproject.toml`, then run `uv lock --upgrade-package scientific-project-context` and `uv sync --all-extras`. `spctx check .` reports what this project has set up; it passes no judgment. `spctx upgrade . --dry-run` shows what a newer `spctx` would change in packaged text. `spctx sync-index .` regenerates the context index.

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
- For a working feature, give the control's on-screen name, one result the
  reader can verify and the meaning of a blank or unavailable value. Keep
  future controls and implementation plans in the project context.

## Method Work

- Before a new method study, name the decision it can change and its stop rule.
- Prefer data-derived references, such as other ROIs, other recordings or time shifts, over new fitted background models.
- Develop versioned working rules while exploring, and measure their performance on named references. The user decides whether to rely on one.
- Extend a method marked parked only for a named question that could change a decision.

## Where Facts Live

Keep each durable fact in one place, and link to it from every other place.

- **This file**: what to follow before acting: environment, commands, protected inputs, conventions, and routes.
- **`README.md` and other public docs**: what the project is for and how to run it, for any reader.
- **`.context/project.md` and other context documents**: where the science stands, what it rests on, and what is undecided.
- **`.context/index.md`**: the index, the one place that lists context documents. `spctx sync-index` generates it. Keep no other list.
- **Reference material, tool manuals, and test protocols**: Keep public guides in `docs/`, durable internal design in `.context/`, and implementation checks beside the code.

If a fact is operational and scientifically material, put its one-line rule here and its reasons in context.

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
3. Write in this project's vocabulary, also in your own summaries. If the project keeps a glossary, use its terms and avoid its listed words.
   - Lead with what you found and what it means. Put logistics last, and state each limit once.
   - Leave out what did not happen, what stayed unchanged, and who approved it.
   - Name things by what they are, not by numbered codes. Call people by name or "the user", not by role titles.
   - Avoid chains of "not a …" qualifiers.
4. Treat clean structure as ready for review. It is not scientific, ethical, legal, release, or publication approval.
