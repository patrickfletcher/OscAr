"""Check the exported correction units, settings and grid against the calculation."""

import csv
import json
from pathlib import Path

import numpy as np
import pytest

from oscarkit import analyze, export_results, load_settings
from oscarkit.model import Observation


def test_fractional_export_keeps_source_and_measurement_units(tmp_path: Path) -> None:
    settings_file = tmp_path / "settings.toml"
    settings_file.write_text(
        '[readouts.signal.baseline]\nfit = { method = "polynomial", degree = 0 }\n'
        'correction = "fractional"\n',
        encoding="utf-8",
    )
    obs = Observation.from_arrays(
        np.arange(5.0), [120, 80, 120, 80, 120], unit="counts", sampling_interval_s=1
    )
    result = analyze(obs, load_settings(settings_file))
    run = export_results(result, tmp_path)
    manifest = json.loads((run / "manifest.json").read_bytes())["observations"][0]
    assert (manifest["raw_unit"], manifest["unit"]) == ("counts", "1")
    assert manifest["baseline_level"] == 104
    assert manifest["baseline"]["pieces"][0]["n_support"] == 5
    assert manifest["settings"]["detector_input"]["minimum_range"] == 0.0
    with (run / "features.csv").open(newline="") as stream:
        (feature,) = csv.DictReader(stream)
    assert feature["unit"] == "1"
    assert float(feature["peak_amplitude_mean"]) == pytest.approx(40 / 104)
    with (run / "events.csv").open(newline="") as stream:
        assert all(row["unit"] == "1" for row in csv.DictReader(stream))


def test_filtered_baseline_and_grid_diagnostics_in_exports(tmp_path: Path) -> None:
    path = tmp_path / "settings.toml"
    path.write_text(
        '[readouts.signal.baseline]\ncorrection = "subtract"\n'
        "[readouts.signal.baseline.fit]\n"
        'method = "anchored_butterworth"\ntransition_hz = 0.1\n'
        "grid_interval_s = 1.0\nmax_interpolation_gap_s = 2\n",
        encoding="utf-8",
    )
    settings = load_settings(path).for_readout("signal")
    time = np.arange(30.0)
    obs = Observation.from_arrays(
        time, np.cos(time) + 5, unit="ratio", sampling_interval_s=1
    )
    out = analyze(obs, settings)
    folder = export_results(out, tmp_path)
    row = json.loads((folder / "manifest.json").read_bytes())["observations"][0]
    assert row["baseline"]["pieces"][0]["n_grid"] == len(time)
    assert row["settings"]["baseline"]["fit"]["method"] == "anchored_butterworth"
    assert row["settings"]["baseline"]["fit"]["transition_hz"] == 0.1
    assert row["unit"] == row["raw_unit"] == "ratio"
