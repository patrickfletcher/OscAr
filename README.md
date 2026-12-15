# OscarKit

Measure and inspect recurring activity in imaging time series, from a script or
a desktop application.

OscarKit is the Python successor to OscAr, a MATLAB toolbox for oscillation
analysis. It is in early development. There is no release yet, and the
programming interface will change.

Open an original MetaFluor Excel file, an edited ratio-only sheet or a CSV
from Python. The reader keeps the original samples and protocol marks.
[Open a recording](docs/import.md)

Scripts can measure unsmoothed peaks on a source channel and inspect the
sample and confirmation time for each event. [Measure peaks](docs/peaks.md)

The library can infer the nominal sampling interval and select the
original samples in a time window. Both calls take seconds.

```python
from oscarkit import infer_cadence
from oscarkit.model import window_slice

times = [0.0, 15.0, 30.0, 45.0]
infer_cadence(times)             # 15.0 seconds between samples
window_slice(times, 15.0, 45.0)  # slice(1, 4) includes the sample at 45 s
```

## Planned scope

The planned starter project uses a manufactured recording that a researcher can open in
the desktop application or measure from Python.

The library will add slow-trend correction, power spectra and plateau
detection for each region of interest (ROI). Researchers will be
able to save window edits and exclusions, reopen a project and export each
measurement with its units, settings and any reason it is unavailable. The
desktop will use the same calculations as a script. [Glossary](docs/glossary.md)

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
