# OscarKit

Measure and inspect recurring activity in imaging time series, from a script or
a desktop application.

OscarKit is the Python successor to OscAr, a MATLAB toolbox for oscillation
analysis. It is in early development. There is no release yet, and the
programming interface will change.

## Planned scope

The package will:

- read recordings with many regions of interest (ROIs), and define readouts
  from acquired channels, such as the ratio of two excitation channels;
- correct slow trends, estimate power spectra, and detect peak and plateau
  events, reporting why a measurement is unavailable instead of a zero;
- curate time windows and ROI exclusions, each with a recorded reason;
- export per-observation features with their units, settings and provenance;
- offer an optional desktop application built on the same programming
  interface.

The [design documents](docs/design/) describe the proposed interface and the
desktop workflow.

## Develop

Install [uv](https://docs.astral.sh/uv/). Then, from the repository root:

```console
uv sync
uv run pytest
uv run pre-commit install
```

`uv sync` creates `.venv` with the Python version in `.python-version` and
installs the package with its development tools. [CONTRIBUTING.md](CONTRIBUTING.md)
describes the checks and conventions.

## MATLAB version

The MATLAB OscAr toolbox is frozen in [matlab/](matlab/). The tag
`matlab-final` marks the last commit with it at the repository root.

## License

MIT. See [LICENSE](LICENSE).
