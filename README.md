# OscarKit

**Analyze oscillations and other activity in biological time series.**

[![CI](https://github.com/patrickfletcher/OscAr/actions/workflows/ci.yml/badge.svg)](https://github.com/patrickfletcher/OscAr/actions/workflows/ci.yml)
[![Python 3.13 or later](https://img.shields.io/badge/python-3.13%2B-116782)](docs/install.md)
[![MIT license](https://img.shields.io/badge/license-MIT-116782)](LICENSE)

OscarKit helps biologists measure signals recorded over time, such as calcium imaging
or membrane voltage, and compare them between conditions. You work in a desktop
inspector, without writing code. It takes over the repetitive work of reading files,
applying the same settings to every recording and keeping track of what you excluded
and why. You can then spend your time on the traces and on what they mean. The guides
also help you plan recordings that can support a conclusion.

![The inspector shows one region of interest under Control, Drug and Washout. Its pulses come faster and grow larger under Drug.](docs/images/inspector-traces.png)

## What it does

- Opens Excel workbooks, including MetaFluor exports, and CSV files.
- Finds pulses with two detectors and calculates the power spectrum, to help you judge
  whether a signal oscillates.
- Measures level and variation, for signals that change without oscillating.
- Overlays two readouts from the same cells, such as calcium and ATP/ADP.
- Keeps the recordings of a study in one project, with their conditions, donors and
  settings.
- Shows each value by condition and links it to its trace.
- Exports tables for Excel or a statistical model.

## Where to go next

**Get started**

Install [uv](https://docs.astral.sh/uv/getting-started/installation/), a free tool that
runs Python programs. Then run this command in a terminal to open the inspector.

```console
uvx --python 3.13 --from "oscarkit[gui] @ https://github.com/patrickfletcher/OscAr/archive/refs/heads/main.zip" oscarkit-inspect
```

- [Inspect a practice recording](docs/getting-started.md)
- [Install OscarKit](docs/install.md), with each step and other ways to do it

**Work with your own recordings**

- [Open your recordings](docs/import.md)
- [Curate a project](docs/curate.md)
- [Compare conditions](docs/compare.md)

**Go deeper**

- [Plan your study](docs/plan.md)
- [What OscarKit measures](docs/measurements.md), and how to judge an oscillation
- [Use OscarKit in Python](docs/python.md)
- [All the guides](docs/README.md)

## Status

OscarKit is in development and is not on PyPI yet. Use so far has been internal, and
on Windows. No settings have been validated for a particular signal, so check them on
your own traces. The change between two windows needs a script today. File formats can
change before version 1.0, so keep your original recordings.

OscarKit is the Python successor to OscAr, the *Oscillation Analyzer* toolbox for
MATLAB. The [MATLAB code](matlab/) is frozen. To work on OscarKit, read the
[contributor guide](CONTRIBUTING.md). The license is [MIT](LICENSE).
