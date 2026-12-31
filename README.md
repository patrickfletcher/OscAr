# OscarKit

**Analyze oscillations and other activity in biological time series.**

[![CI](https://github.com/patrickfletcher/OscAr/actions/workflows/ci.yml/badge.svg)](https://github.com/patrickfletcher/OscAr/actions/workflows/ci.yml)
[![Python 3.13 or later](https://img.shields.io/badge/python-3.13%2B-116782)](docs/install.md)
[![MIT license](https://img.shields.io/badge/license-MIT-116782)](LICENSE)

OscarKit measures how a signal behaves in each condition of an experiment. It
reports the level, the variation, the size and timing of pulses, and the power
spectrum. Use it for calcium imaging, voltage recordings or another signal
sampled over time. Work in a desktop inspector without code, or in Python.

![The inspector shows one region of interest under Control, Drug and Washout. Its pulses come faster and grow larger under Drug.](docs/images/inspector-traces.png)

## From recordings to a comparison

| Step | What you do |
| --- | --- |
| **Open** | Load MetaFluor and other Excel workbooks, or CSV files. Your protocol marks divide each recording into windows. |
| **Curate** | Trim the windows, label their conditions and exclude data with a reason. Your original files stay unchanged. |
| **Measure** | Preview the settings on a trace, then apply them to every recording. |
| **Explore** | See each value by condition. Select a value to return to its trace. |
| **Compare** | Calculate the change between two windows for each region of interest (ROI). *This step uses a script today.* |
| **Model** | Take one table to your statistics software, with a row for each ROI and window. |

## What it offers

- **Two signals at once.** Measure calcium and ATP/ADP, or calcium and voltage, in
  the same regions and windows. [Overlay them](docs/traces.md#compare-two-readouts) on
  one plot, each with its own scale, baseline and thresholds.
- **Projects that keep your decisions.** A project saves your windows, conditions,
  exclusions, notes and settings with a copy of the data. Close it and
  [continue later](docs/curate.md#save-the-project).
- **Cohorts, not only cells.** [Add donor, treatment or batch](docs/curate.md#describe-the-recordings)
  to each recording. Check the design for gaps, and count donors as well as ROIs.
- **Regions within regions.** [Link a subregion to its cell](docs/rois.md) and
  measure both without counting the cell twice.
- **Help with "does it oscillate?"** See the evidence from two detectors and the
  spectrum [side by side](docs/measurements.md#does-it-oscillate). A trace that
  does not oscillate still has a level and a variation to compare.
- **Results you can trace.** Every blank value has a reason. Each export records
  the settings, source files and version behind it.
- **Your data stay with you.** OscarKit runs on your computer and sends nothing
  anywhere. Projects and exports are folders of ordinary files, such as CSV.

![Calcium and ATP/ADP from one region, overlaid on separate scales. Fast calcium events are blue. A slower ATP/ADP wave in red lags behind them. Both repeat faster under Drug.](docs/images/inspector-readouts.png)

## Start here

1. [Install OscarKit](docs/install.md).
2. [Inspect a practice recording](docs/getting-started.md), from a peak on
   screen to its row in Excel.
3. Follow the [guides](docs/README.md) with your own recordings.

In Python, one call measures one trace.

```python
import numpy as np
from oscarkit import analyze
from oscarkit.model import Observation

t = np.arange(0, 600, 2.0)  # seconds
voltage = -60 + 5 * np.sin(2 * np.pi * t / 100)
trace = Observation.from_arrays(t, voltage, sampling_interval_s=2, unit="mV")
row = analyze(trace).features()
print(round(row["peak_crossing_to_crossing_mean_s"], 1), "s")  # 100.0 s
```

[Use OscarKit in Python](docs/python.md) shows how to read files, choose
settings and export a project.

## Status

OscarKit is in development and is not on PyPI yet. Use so far has been
internal, and on Windows.

- The change between windows will move into the inspector before version 1.0.
  A worked example for mixed-effects models will join it.
- No settings have been validated for a particular signal. Check them on your
  own traces.
- Some traces can draw at the wrong scale, and plots cannot be saved. Check
  the values in **Features** or the export.
- File formats can change before version 1.0. Keep your original recordings.

## About

OscarKit is the Python successor to OscAr, the *Oscillation Analyzer* toolbox
for MATLAB. The [MATLAB code](matlab/) is frozen, and the tag `matlab-final`
marks its last commit at the repository root. To work on OscarKit, read the
[contributor guide](CONTRIBUTING.md). The license is [MIT](LICENSE).
