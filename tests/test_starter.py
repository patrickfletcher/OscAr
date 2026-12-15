"""Exercise the installed starter script and publication of complete exports."""

import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest

from oscarkit import analyze, create_example, export_results
from oscarkit.model import Observation
from oscarkit.settings import AnalysisSettings


def run_starter(folder: Path, filename: str) -> Path:
    run = subprocess.run(
        [sys.executable, "-I", str(folder / "measure.py"), filename],
        cwd=folder.parent,
        check=True,
        capture_output=True,
        text=True,
    )
    return Path(run.stdout.strip())


def records(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def test_excel_csv_and_original_starter_script(tmp_path: Path) -> None:
    folder = create_example(tmp_path / "starter")
    subprocess.run(
        [
            sys.executable,
            str(Path(__file__).with_name("make_original_example.py")),
            str(folder),
        ],
        check=True,
    )
    excel = run_starter(folder, "recording.xlsx")
    text = run_starter(folder, "recording.csv")
    legacy = run_starter(folder, "original.xls")
    assert excel != text
    assert (excel / "features.csv").read_bytes() == (text / "features.csv").read_bytes()
    assert (excel / "events.csv").read_bytes() == (text / "events.csv").read_bytes()
    features = records(excel / "features.csv")
    assert [(r["roi_id"], r["n_cycles"], r["status"]) for r in features] == [
        ("R1", "3", "ok"),
        ("R2", "0", "below_minimum_range"),
    ]
    assert features[1]["timing_period_mean_s"] == ""
    for original, edited in zip(
        records(legacy / "events.csv"), records(excel / "events.csv"), strict=True
    ):
        for key in (
            "kind",
            "sample_index",
            "time_s",
            "value",
            "confirmed_s",
            "censored",
        ):
            assert original[key] == edited[key]
    manifest = json.loads((excel / "manifest.json").read_text())
    assert (
        manifest["observations"][0]["settings"]["detector_input"]["minimum_range"]
        == 0.5
    )
    options = manifest["observations"][0]["source"]["options"]
    assert options["channels"] == {"ratio": {"R1": 2, "R2": 3}}
    assert options["column_selection"]["channels"] == {
        "ratio": {"R1": "R1 R1", "R2": "R2 R1"}
    }
    with pytest.raises(FileExistsError):
        create_example(folder)


def test_failed_snapshot_keeps_previous_run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    settings = AnalysisSettings()
    obs = Observation.from_arrays([1, 2, 3], [1, 3, 1], cadence_s=1)
    result = analyze(obs, settings)
    first = export_results(result, tmp_path)
    saved = (first / "manifest.json").read_bytes()

    def fail(*args: object, **kwargs: object) -> None:
        raise OSError("write failed")

    monkeypatch.setattr("oscarkit._exports._table", fail)
    with pytest.raises(OSError, match="write failed"):
        export_results(result, tmp_path)
    assert list(tmp_path.iterdir()) == [first]
    assert (first / "manifest.json").read_bytes() == saved
