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

The CI workflow runs the tests on Linux, Windows and macOS with each supported
Python version. It also tests the oldest supported dependency versions and
checks the built distributions.

## Conventions

- Keep the package in `src/oscarkit/` and tests in `tests/`.
- The numerical library never imports Qt. Desktop code needs the `gui` extra.
- Pass settings explicitly. Nothing reads configuration at import time.
- Keep units and observation identity with every result. Report an
  unavailable measurement with its reason; never substitute zero.
- Give public functions and classes type hints and
  [numpydoc](https://numpydoc.readthedocs.io/en/latest/format.html) docstrings.
- Test with manufactured data. Never commit recordings, acquisition files or
  exports from experiments, or absolute paths from your computer.
- Describe changes to the programming interface in the tracked project context.
  Use `docs/` for public guides and reference. Use the ignored `.scratch/`
  directory for temporary plans.
- When a control or export field changes in a released version, follow the
  [practice recording](docs/getting-started.md) with the installed package.
  Check its button labels, picture and example spreadsheet row. Keep the
  Python example runnable from the same recording. Before version 1.0, one
  documentation pass updates the guides together.
- For a lab trial, build the wheel into an empty folder and pair it with the
  guide from the same commit. Local builds can share a version number.
- Write commit messages as
  [Conventional Commits](https://www.conventionalcommits.org/en/v1.0.0/), for
  example `feat: detect plateau cycles` or `docs: describe window bounds`.
- Record user-facing changes in [CHANGELOG.md](CHANGELOG.md).

## MATLAB code

The MATLAB toolbox in `matlab/` is frozen. Do not change it.
