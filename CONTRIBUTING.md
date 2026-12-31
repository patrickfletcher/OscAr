# Contributing

This guide covers the development environment, the checks and the project
conventions.

## Set up

1. Install [uv](https://docs.astral.sh/uv/).
2. From the repository root, run `uv sync --all-extras`. It creates `.venv`
   with the Python version in `.python-version`, installs the package in
   editable mode, and adds the desktop dependencies and development tools.
3. Run `uv run pre-commit install` so that each commit is checked.

`uv sync` keeps `.venv` identical to `uv.lock`. Run it again after pulling
changes or editing dependencies.

## Checks

| Check | Command |
| --- | --- |
| Tests | `uv run pytest` |
| Tests with coverage | `uv run pytest --cov` |
| Type check | `uv run mypy` |
| Lint, format and repository checks | `uv run pre-commit run --all-files` |
| Build the sdist and wheel | `uv build` |

On pushes to `main` and on pull requests, [CI](.github/workflows/ci.yml)
runs the full test suite on Windows, including the offscreen desktop tests.
It uses the Python version in [`.python-version`](.python-version) and the
dependencies in [`uv.lock`](uv.lock). Ubuntu runs the pre-commit checks and
checks the built distributions.

For a compatibility check, select **Actions → CI → Run workflow** on GitHub.
This runs the suite with coverage on Linux, Windows and macOS with Python
3.13 and 3.14. It also tests the oldest supported direct dependencies on
Linux with Python 3.13.

## Tests

Tests check that OscarKit implements each rule on the cases exercised.
Validating a measurement for a scientific use needs evidence from the intended
signals and conditions. Keep the suite small and organize it under `tests/`.

| Folder | What it holds |
| --- | --- |
| `numerics/` | Each method's rules, checked against answers known from analysis, an identity or a hand calculation, and a few property tests |
| `contracts/` | The data model, readers, settings, project files and the export schema |
| `integration/` | `analyze` and exports end to end on manufactured recordings, and agreement between a script and the desktop |
| `desktop/` | The desktop's view model without widgets, and a few offscreen widget tests |
| `reference/` | [Manufactured signals and captured results](tests/reference/README.md) that check complete records and summaries. |

- State where each expected value comes from: an analytical result, an
  identity, a hand calculation or an independent implementation.
- Prefer one decisive case for each rule. Add an edge case only when plausible
  implementations would disagree on it, or when a bug showed that it matters.
- Use manufactured data only. Keep the numerics layer fast enough to run on
  every change, for example with `uv run pytest tests/numerics`.
- In a desktop test, wait for a worker with `app.processEvents()` or a
  `QEventLoop` driven by a timer. A loop of `QTest.qWait(50)` made one
  export take 52 s against 0.81 s in a real event loop.

## Design

These are guidelines, not rules. Each serves a purpose. Depart from one when
the code is clearer for it, and say why in a comment or the commit message, as
[PEP 8](https://peps.python.org/pep-0008/#a-foolish-consistency-is-the-hobgoblin-of-little-minds)
advises for its own guidance. The
[architecture's principles](.context/design/architecture.md#principles) are
the system-level rules these serve.

- **Calculations are pure functions.** A numerical step takes its inputs and
  settings and returns a new record. It keeps no state and does no reading,
  writing or drawing. A result then depends only on what was passed, a test
  needs no setup, and the desktop can run the step in a worker thread.
- **Split by concern.** Split a function or class when it mixes concerns that
  change for different reasons, such as a numerical rule, its bookkeeping and
  its presentation, or when a stage needs its own name or test. A long
  function that reads top to bottom as one algorithm can stay whole.
- **Prefer deep functions.** A function should hide more than it exposes.
  Avoid wrappers that only rename or forward their arguments, and keep public
  signatures small.
- **One place for each rule.** A tolerance, setting or export column is
  defined once, in `_rules` or a catalog, and other code refers to it.
- **Records, not loose dictionaries.** Pass results between modules as frozen
  dataclasses with named fields, so that a reader and the type checker can see
  what a value holds.
- **Checkable against the method contract.** Prefer the plain form of a
  calculation, which a scientist can compare with its definition. Use a faster
  or cleverer form only for a measured need, and test it against the plain one.
- **Comments say why.** Explain a choice, a source or a trap. The code shows
  what it does.

## Conventions

- Keep the package in `src/oscarkit/` and tests in the [layers](#tests) under `tests/`.
- Name code, labels and text with the terms in the [glossary](docs/glossary.md).
  Use the first column for new work. Quote existing controls exactly in guides.
  Reserve the last column for translating other names readers may encounter.
- The numerical library never imports Qt. Desktop code needs the `gui` extra.
- Pass settings explicitly. Nothing reads configuration at import time.
- Keep units and observation identity with every result. Report an
  unavailable measurement with its reason; never substitute zero.
- Give public functions and classes type hints and
  [numpydoc](https://numpydoc.readthedocs.io/en/latest/format.html) docstrings.
- Test with manufactured data. Never commit recordings, acquisition files or
  exports from experiments, or absolute paths from your computer.
- Use the ignored `.scratch/` directory for temporary plans.
- For a lab trial, build the wheel into an empty folder and pair it with the
  guide from the same commit. Local builds can share a version number.
- Write commit messages as
  [Conventional Commits](https://www.conventionalcommits.org/en/v1.0.0/), for
  example `feat: detect plateau cycles` or `docs: describe window bounds`.
- Keep the unreleased section of [CHANGELOG.md](CHANGELOG.md) as a short summary
  of what OscarKit offers. After the first release, record each change that a user
  would notice. Leave out changes between development builds.

## Keeping documentation current

When a decision or behavior changes, search for the old label, field or rule.
Check claims about working features against the code and a relevant test.
Replace outdated explanations in place. Where a reader needs a reminder,
give the short answer and link to the definition.

| What readers need | Where to keep it | Example |
| --- | --- | --- |
| What OscarKit is for, what it does, where to begin and its status | `README.md`, kept short. The line in bold also opens the package docstring and the description in `pyproject.toml`. Change them together. | [Status](README.md#status) |
| Which page to read, and in what order | [The guide map](docs/README.md), the only complete list of guides | [Work in the inspector](docs/README.md#work-in-the-inspector) |
| How to design a study, and what to decide before comparing | [Plan your study](docs/plan.md). Other pages link to it. | [Count the right samples](docs/plan.md#count-the-right-samples) |
| What is measured, and what each value needs | [What OscarKit measures](docs/measurements.md). Other pages link to it. | [Does it oscillate?](docs/measurements.md#does-it-oscillate) |
| How to do a task in the inspector | The page for that step of the workflow, in `docs/` | [Preview a settings change](docs/settings.md) |
| How to do it in a script | [Use OscarKit in Python](docs/python.md), and no other guide | [Create a project](docs/python.md#create-a-project) |
| What a label or column means | [Glossary](docs/glossary.md) | [Landmark measures](docs/glossary.md#landmark-measures) |
| What the library or inspector guarantees and why | Find the design document in the [context index](.context/index.md). Check its `Update when` line and record the interface change there. | [Which commands can act on the saved project](.context/design/desktop.md#command-availability) |
| What is ready, waiting or done | [Roadmap](.context/roadmap.md). Each item says what finishes it and what it waits for. | [Ready items](.context/roadmap.md#now) |
| A choice still open, or an idea for later | [Decision register](.context/design/decisions.md). Give an idea the event that would bring it back. | [Parked ideas](.context/design/decisions.md#parked-ideas) |
| A defect or limit someone could meet | [Known issues](.context/known-issues.md). Remove the entry when the fix lands. | [Breaks in the route](.context/known-issues.md#breaks-in-the-route) |
| How to verify the behavior | Keep the procedure beside the relevant tests. | [Compare the exported settings with the saved settings](tests/desktop/test_settings.py) |

**Give each guide one job.** A guide covers one step for one reader. Start with
the task, keep the reasons short and link to the page that owns a fact. Leave
out rare cases that the inspector already explains on screen. Name a limit where
a reader would meet it. A guide can say what is planned in one sentence. The
design belongs in the context.

**Redraw the pictures** with `uv run python -m tests.desktop.pictures` when the
inspector's layout changes. The [script](tests/desktop/pictures.py) uses
manufactured recordings and follows the walkthrough.

**What a context passage must earn.** Keep it if it states a goal, a reason, a
boundary, a rule, a limit, evidence or an open choice that a reader could not
recover from the code, catalogs, tests or guides. Link to those instead of
repeating their field lists, defaults, control names or status. A change to the
code alone needs no context edit.

When a proposal becomes a decision, remove the superseded plan.
Keep the reason, limits and links to supporting or conflicting evidence.
Give a topic its own page only when readers need it separately and it
changes independently.

After moving text or renaming a heading, check that existing links still
lead to the right section. `uv run spctx check .` can flag missing files
and repeated passages in context. It skips heading targets and can miss
a rule stated two ways.

Before version 1.0, update the affected guides and glossary entries in the
same commit as a public name, setting, export column or behavior change.
A desktop change may leave the starter walkthrough and picture for the
[release](.context/roadmap.md#next).

When a control or export field changes in a released version, follow the
[practice recording](docs/getting-started.md) with the installed package.
Check its button labels, picture and example spreadsheet row. Keep the
Python example runnable from the same recording.

## MATLAB code

The MATLAB toolbox in `matlab/` is frozen. Do not change it.
