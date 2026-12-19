"""Exercise the installed starter script and publication of complete exports."""

import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest

from oscarkit import Status, analyze, create_example, export_results
from oscarkit.model import Observation
from oscarkit.settings import ReadoutSettings, SupportSettings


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
            str(Path(__file__).parents[1] / "make_original_example.py"),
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
    # The mark at 195 s splits the second pulse. W1 has one complete
    # maximum and W2 contains intact pulses at 315 and 435 s.
    assert [
        (r["window_id"], r["roi_id"], r["peak_n_cycles"], r["peak_status"])
        for r in features
    ] == [
        ("W1", "R1", "0", "no_complete_cycles"),
        ("W1", "R2", "0", "below_minimum_range"),
        ("W2", "R1", "2", "ok"),
        ("W2", "R2", "0", "below_minimum_range"),
    ]
    assert features[1]["peak_crossing_to_crossing_mean_s"] == ""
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
    observation = manifest["observations"][0]["observation"]
    source = manifest["sources"][observation["recording_id"]]
    assert (source["header_row"], source["time_column"], source["time_unit"]) == (
        1,
        1,
        "min",
    )
    assert source["sample_rows"]
    assert "reset_row" in source
    selection = source["selection"]
    assert [
        (c["roi_id"], c["requested"], c["column"]) for c in selection["columns"]
    ] == [("R1", "R1 R1", 2), ("R2", "R2 R1", 3)]
    with pytest.raises(FileExistsError):
        create_example(folder)


def test_export_keeps_a_measured_zero_and_counts_the_skipped_segment(
    tmp_path: Path,
) -> None:
    # Three constant samples give zero events. The gap leaves one isolated sample.
    obs = Observation.from_arrays([0, 1, 2, 8], [4, 4, 4, 9], sampling_interval_s=1)
    settings = ReadoutSettings(support=SupportSettings(policy="all_segments"))
    result = analyze(obs, settings)
    assert result.peak.status is Status.BELOW_MINIMUM_RANGE
    run = export_results(result, tmp_path)
    (feature,) = records(run / "features.csv")
    assert feature["peak_status"] == "below_minimum_range"
    assert (feature["peak_n_events"], feature["peak_n_cycles"]) == ("0", "0")
    assert feature["peak_n_unanalyzed_segments"] == "1"
    assert (feature["peak_cycle_status"], feature["peak_amplitude_mean"]) == (
        "no_complete_cycles",
        "",
    )


def test_failed_export_keeps_the_previous_export(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    settings = ReadoutSettings()
    obs = Observation.from_arrays([1, 2, 3], [1, 3, 1], sampling_interval_s=1)
    result = analyze(obs, settings)
    first = export_results(result, tmp_path)
    saved = (first / "manifest.json").read_bytes()

    def fail(*args: object, **kwargs: object) -> None:
        raise OSError("write failed")

    monkeypatch.setattr("oscarkit.export._table", fail)
    with pytest.raises(OSError, match="write failed"):
        export_results(result, tmp_path)
    assert list(tmp_path.iterdir()) == [first]
    assert (first / "manifest.json").read_bytes() == saved
