# Use OscarKit in Python

The library runs the same calculation as the inspector. The same samples and
settings give the same values. It needs NumPy and SciPy, and the `excel` extra to
[read workbooks](install.md#without-the-desktop).

## Measure a trace

These two traces have nearly the same mean. The first repeats every 100 s. The
second steps up once and returns.

```python
import numpy as np
from oscarkit import analyze
from oscarkit.model import Observation

t = np.arange(0, 600, 2.0)  # seconds
pulses = 1 + np.clip(np.sin(2 * np.pi * t / 100), 0, None)
step = np.where((t > 200) & (t < 420), 2.0, 1.0)

for signal in (pulses, step):
    trace = Observation.from_arrays(t, signal, sampling_interval_s=2, unit="ratio")
    row = analyze(trace).features()
    print(
        round(row["raw_mean"], 2),
        round(row["plateau_high_state_occupancy"], 2),
        row["peak_crossing_to_crossing_mean_s"],
        row["peak_timing_status"],
    )
# 1.32 0.35 100.0 ok
# 1.36 0.36 None no_crossings
```

`features()` returns the same measured values as `features.csv`. The step has no
crossing interval, and its status says why. Its level and occupancy are still
measured.

To leave samples out, pass a mask as `excluded=`. A missing sample is `NaN`.

## Choose settings

Pass the choices from [Choose settings](settings.md) as one object. Any setting you
omit keeps its default.

```python
from oscarkit.settings import (
    BaselineSettings,
    DetectorInputSettings,
    PolynomialFit,
    ReadoutSettings,
)

settings = ReadoutSettings(
    baseline=BaselineSettings(fit=PolynomialFit(degree=1), correction="subtract"),
    detector_input=DetectorInputSettings(minimum_range=0.2, lowpass_cutoff_hz=0.05),
)
result = analyze(trace, settings)
```

`load_settings("settings.toml")` reads a settings file, and `save_settings` writes
one.

## Read a file

`read_workbook` reads `.xls` and `.xlsx` files. `read_csv` reads text files.

```python
from oscarkit import read_workbook

rec = read_workbook("example.xls", recording_id="trial").recording
print([(c.roi_id, c.channel) for c in rec.columns])
print([(m.time_s, m.label) for m in rec.marks])
```

**Check the sampling interval** in `rec.timebase.sampling_interval_s`.
The [estimate](import.md#check-the-sampling-interval) uses the full recording.
To give the interval yourself, pass `sampling_interval_s` in seconds.

For a table without MetaFluor headings, name the columns. This example reads a
voltage recording sampled every 10 ms.

```python
from oscarkit import read_csv
from oscarkit.io import ColumnMapping

mapping = ColumnMapping(
    header=True,
    time_column="Time",
    time_unit="s",
    channels={"voltage": {"cell1": "Vm"}},
    units={"voltage": "mV"},
    time_only="mark",
)
rec = read_csv(
    "cell.csv", mapping, recording_id="cell", sampling_interval_s=0.01
).recording
```

Without headings, set `header=False` and use column numbers that start at 1.
`load_column_mapping` in `oscarkit.io` reads the same mapping from a TOML file.

## Create a project

A draft holds recordings, settings and decisions. Each edit returns a new draft.

```python
from oscarkit import Draft, Project

draft = Draft.start(rec, settings)  # additional_recordings=(second, third)
draft = draft.edit_metadata(
    {"cell": {"donor_id": "001"}}, add_fields=("donor_id",)
)
project = Project.create("my-project", draft)
```

Open `my-project` in the inspector to set windows and exclusions by eye. To do it
in Python, start from `project.draft`. Then use `set_window`, `exclude`,
`set_sample_exclusions` or `set_roi_parents`.

```python
from dataclasses import replace

draft = project.draft
window = draft.windows[0]
draft = draft.set_window(replace(window, condition="Control"))
draft = project.save(draft)
```

An older project keeps its saved interval. Check
`draft.recording.timebase.uses_rounded_interval` for an earlier estimate that
differs from the current one. Use `draft = draft.set_sampling_interval(None)`
to estimate it again, or pass the interval in seconds. Check gaps and
exclusions before saving. Export the results again after a correction.

## Export a project

This writes the [same tables](export.md) as **File → Export project…**.

```python
folder = Project.open("my-project").export("exports", include_workbook=False)
```

To measure without writing files, go through the planned observations.

```python
for selected, window, roi, readout in draft.planned():
    measured = selected.measure(window.window_id, roi.roi_id, readout.key)
    if measured.result is not None:
        print(roi.roi_id, window.condition, measured.result.features()["raw_mean"])
```

## Run one step

`analyze` runs every step. You can also call each one.

| Step | Function |
| --- | --- |
| Fit and apply a baseline | `fit_baseline` |
| Find the segments | `find_support` |
| Calculate the spectrum | `estimate_spectrum` |
| Prepare the detector input once, then try several thresholds | `prepare_detector_input` |
| Run one detector | `detect_peaks`, `detect_plateaus` |

### Calculate a spectrum

This signal repeats every 16 s and has its strongest peak at 8 s.

```python
from oscarkit import estimate_spectrum

t = np.arange(256) * 0.5  # seconds
y = 2 * np.sin(2 * np.pi * t / 16) + 3 * np.cos(2 * np.pi * t / 8)
trace = Observation.from_arrays(t, y, sampling_interval_s=0.5, unit="ratio")
spectrum = estimate_spectrum(trace)
print(spectrum.frequency_hz[np.argmax(spectrum.psd)])  # 0.125 Hz
band = spectrum.band_power(0.10, 0.15)
print(band.status, round(band.power, 1), band.unit)  # ok 4.5 ratio^2
```

## Practice script

**Open example…** in the inspector creates a folder with `measure.py`. It measures
both ROIs in the [practice recording](getting-started.md) and writes an export. Run
it with the Python that has OscarKit installed. Without the inspector,
`oscarkit.create_example("oscarkit-example")` makes the same folder.
