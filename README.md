# OscarKit

OscarKit lets you open a fluorescence recording, pick a region of interest
(ROI) and inspect the peaks in its trace. You can see a mark you made during
acquisition, hover over a detected peak and find that same point in a table you
can open in Excel. The desktop and Python use the same calculation. Each
export also includes plateau states, and the power spectrum of the trace on
request.

- **First time?** Follow a practice recording from a peak on screen to its
  row in Excel. [Inspect your first recording](docs/getting-started.md)
- **Have your own file?** Open an original MetaFluor `.xls`, an edited
  ratio-only `.xlsx`, or a CSV. [Open a recording](docs/import.md)
- **Working with several recordings?** Check conditions and biological
  units together. [Check a cohort](docs/import.md#check-a-cohort)
- **Comparing steady-state windows?** Choose related measurements and follow
  individual values [by condition](docs/peaks.md#compare-observations-by-condition).
- **Do the detectors and spectrum agree?** [Plot two features](docs/peaks.md#compare-two-features)
  and check a mismatch on the original trace.
- **Comparing repeated conditions?** Find which ROIs have values at each
  switch. [Compare windows in the inspector and Python](docs/compare-windows.md)
- **Interpreting a result?** Find out how a peak is confirmed, what each
  reported interval measures and why a cell can be blank. [Understand the peak measurements](docs/peaks.md)
- **Comparing pulse amplitudes?** Choose original signal units or a fraction
  of baseline fluorescence. [Choose a baseline correction](docs/baseline.md)
- **Comparing timescales?** Measure how much variation occurs at different
  frequencies in one trace. [Measure power across frequencies](docs/spectrum.md)
- **Unfamiliar label or column?** Look up the term and its other names.
  [Glossary](docs/glossary.md)

OscarKit is the Python successor to the MATLAB OscAr toolbox. The Python
version is available as a local development build. [Install and open the inspector](docs/install.md)

## Develop

With `uv` installed, run these commands from the repository root.

```console
uv sync --all-extras
uv run pytest
uv run pre-commit install
```

The [contributor guide](CONTRIBUTING.md) describes the development
environment and checks.

## MATLAB version

The MATLAB OscAr toolbox is frozen in [matlab/](matlab/). The tag
`matlab-final` marks the last commit with it at the repository root.

## License

MIT. See [LICENSE](LICENSE).
