"""Run the standalone example on fresh project exports, without site packages."""

import csv
import json
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from tests.desktop.traces import create_feature_project
from tests.workbooks import write_book

from oscarkit import (
    Draft,
    ExcludedTimeSpan,
    LayoutOptions,
    Project,
    Recording,
    read_workbook,
)
from oscarkit.model import ProtocolMark
from oscarkit.settings import ReadoutSettings, SamplingSettings

EXAMPLE = Path(__file__).resolve().parents[2] / "docs/examples/compare_windows.py"
PEAK = "peak_crossing_to_crossing_mean_s"
SWITCHES = ("--pair", "switches", "W1", "W2", "--pair", "switches", "W2", "W3")


def _run(
    folder: Path,
    output: Path,
    *args: str,
    readout: str = "intensity",
    fail: bool = False,
) -> str:
    run = subprocess.run(
        [
            sys.executable,
            "-I",
            "-S",
            "-X",
            "utf8",
            str(EXAMPLE),
            str(folder),
            str(output),
            "--readout",
            readout,
            *args,
        ],
        capture_output=True,
        encoding="utf-8",
        cwd=folder.parent,
        check=False,
    )
    if fail:
        assert run.returncode == 2, run.stderr
        return run.stderr
    assert run.returncode == 0, run.stderr
    return run.stdout


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def test_distinct_switches_in_one_donor(tmp_path: Path) -> None:
    project = create_feature_project(tmp_path / "practice")
    saved = Project.open(project.path)
    export = saved.export(tmp_path)
    output = tmp_path / "switches.csv"
    summary = _run(export, output, *SWITCHES)
    rows = _rows(output)
    assert len(rows) == 2 * 4 * 3  # switches, ROIs and features
    assert {r["project_revision"] for r in rows} == {saved.draft.base_revision}
    assert {r["metadata.donor"] for r in rows} == {"D01"}
    assert {r["recording_id"] for r in rows} == {"switches"}
    assert {r["readout_key"] for r in rows} == {"intensity"}
    assert len({r["settings_id"] for r in rows}) == 1
    # The 10 s sine precedes a 20 s sine in R1 and follows it in R2.
    timing = [r for r in rows if r["feature"] == PEAK and r["availability"] == "both"]
    assert [
        (r["first_window_id"], r["second_window_id"], r["roi_id"]) for r in timing
    ] == [("W1", "W2", "R1"), ("W2", "W3", "R2")]
    assert [float(r["second_minus_first"]) for r in timing] == pytest.approx([10, -10])
    assert {r["unit"] for r in timing} == {"s"}
    assert "both 1 (R1)" in summary
    assert "both 1 (R2)" in summary
    assert all(
        r["second_minus_first"] == "" for r in rows if r["availability"] != "both"
    )

    # R2's first raw window is all zeros. Its fractional change cannot divide by zero.
    first = {
        (r["roi_id"], r["feature"]): r for r in rows if r["first_window_id"] == "W1"
    }
    raw = first["R2", "raw_mean"]
    assert float(raw["first_value"]) == 0
    assert float(raw["second_minus_first"]) == pytest.approx(3)
    assert raw["unit"] == "counts"
    spread = first["R2", "spread_p95_p5"]
    assert spread["first_reason"] == "zero_denominator"
    assert spread["availability"] == "second_only"
    assert spread["unit"] == "1"
    assert first["R2", PEAK]["first_reason"] == "zero_denominator"
    assert "Movement" in first["R3", "raw_mean"]["second_reason"]
    assert "One complete cycle" in first["R4", PEAK]["second_reason"]
    assert float(first["R4", "spread_p95_p5"]["second_value"]) == 0
    # R1's last window is constant. The range check explains why it has no timing.
    flat = next(
        r
        for r in rows
        if r["second_window_id"] == "W3"
        and r["roi_id"] == "R1"
        and r["feature"] == PEAK
    )
    assert flat["second_reason"] == "Signal range at or below minimum"


def test_interruptions_with_and_without_complete_cycles(tmp_path: Path) -> None:
    # Peaks alternate with troughs every second. A 2 s bridge rejects
    # the only cycle in W1 and separates the two surviving cycles in W2.
    recording = Recording.from_arrays(
        np.arange(20.0),
        {"intensity": {"R1": np.tile([4.0, 0.0], 10)}},
        recording_id="pulses",
        units={"intensity": "counts"},
        sampling_interval_s=1,
        marks=(ProtocolMark(source_row=9, time_s=8, label="B"),),
    )
    settings = ReadoutSettings(sampling=SamplingSettings(bridge_max_s=2))
    draft = Draft.start(recording, settings).set_sample_exclusions(
        tuple(
            ExcludedTimeSpan(
                readout="intensity", roi_id="R1", start_s=t, end_s=t, reason="Flare"
            )
            for t in (2, 12)
        )
    )
    export = Project.create(tmp_path / "saved", draft).export(tmp_path)
    out = tmp_path / "pulses.csv"
    _run(export, out, "--pair", "pulses", "W1", "W2")
    timing = next(r for r in _rows(out) if r["feature"] == PEAK)
    assert timing["availability"] == "neither"
    assert "Cycles crossed excluded samples" in timing["first_reason"]
    assert "timing_intervals.csv" in timing["second_reason"]
    assert any(
        r["window_id"] == "W2"
        and r["detector"] == "peak"
        and r["status"] == "crosses_exclusion"
        for r in _rows(export / "timing_intervals.csv")
    )


def test_timing_minimum_qualifies_a_value(tmp_path: Path) -> None:
    project = create_feature_project(tmp_path / "practice")
    settings = project.draft.settings_file
    # 240 s can supply 15 intervals of 10 s but fewer than 15 of 20 s.
    support = replace(settings.support, minimum_intervals=15)
    project.save(project.draft.set_settings(replace(settings, support=support)))
    out = tmp_path / "results.csv"
    _run(project.export(tmp_path), out, *SWITCHES)
    timing = [
        r for r in _rows(out) if r["feature"] == PEAK and r["availability"] == "both"
    ]
    assert {r["minimum_intervals"] for r in timing} == {"15"}
    assert [(r["first_meets_minimum"], r["second_meets_minimum"]) for r in timing] == [
        ("true", "false"),
        ("false", "true"),
    ]


def test_recording_specific_pairs_and_pending_parents(tmp_path: Path) -> None:
    path = tmp_path / "boxes.xlsx"
    data: list[list[object]] = [
        [f"Region {i}: [Location: ({x}, 0), Size: ({s}, {s})]"]
        for i, x, s in ((1, 0, 100), (2, 150, 90), (3, 260, 40), (4, 20, 30))
    ]
    data.append(["Time (s)", "R1 R1", "R2 R1", "R3 R1", "R4 R1"])
    for i in range(90):
        if i in (30, 60):
            data.append([i - 0.5])
        data.append([i, 1 + i // 30, 2, 3, 4])
    write_book(path, {"Signals": data})
    rec = read_workbook(
        path, LayoutOptions(time_only="mark"), recording_id="east"
    ).recording
    draft = Draft.start(rec, additional_recordings=(replace(rec, recording_id="west"),))
    draft = draft.set_roi_parents(
        {"east": {"R4": "R1"}, "west": {"R4": "R1", "R3": "R2"}}
    )
    project = Project.create(tmp_path / "saved", draft.exclude("W2", "R2", "Moved"))
    export = Project.open(project.path).export(tmp_path)
    # Of 24 keys, east R3 is pending in all three windows. West R3 is a child.
    assert len(_rows(export / "inventory.csv")) == 24
    assert len(_rows(export / "features.csv")) == 21
    pairs = ("--pair", "east", "W1", "W2", "--pair", "west", "W3", "W2")
    top, child = tmp_path / "top.csv", tmp_path / "child.csv"
    summary = _run(export, top, *pairs, readout="R1")
    assert summary.count("Pending | R3") == 1
    assert "neither 2" in summary  # constant samples give no timing in either window
    assert len(_rows(top)) == 4 * 3
    level = {
        (r["recording_id"], r["roi_id"]): r
        for r in _rows(top)
        if r["feature"] == "raw_mean"
    }
    # R1 goes 1, 2, 3. Each pair specifies its own direction.
    assert float(level["east", "R1"]["second_minus_first"]) == 1
    assert float(level["west", "R1"]["second_minus_first"]) == -1
    assert level["east", "R2"]["availability"] == "first_only"
    assert level["west", "R2"]["availability"] == "both"
    _run(export, child, *pairs, "--level", "child", readout="R1")
    assert len(_rows(child)) == 3 * 3
    assert {(r["recording_id"], r["roi_id"], r["parent_id"]) for r in _rows(child)} == {
        ("east", "R4", "R1"),
        ("west", "R4", "R1"),
        ("west", "R3", "R2"),
    }


def test_unmatched_or_ambiguous_inputs_stop_the_example(tmp_path: Path) -> None:
    export = create_feature_project(tmp_path / "practice").export(tmp_path)
    dest = tmp_path / "changes.csv"
    assert "window IDs" in _run(export, dest, "--pair", "switches", "A", "B", fail=True)
    path = export / "features.csv"
    rows = _rows(path)

    def write() -> None:
        with path.open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)

    # Row order is arbitrary. Missing or repeated keys are errors.
    rows.reverse()
    write()
    _run(export, dest, *SWITCHES)
    previous = dest.read_bytes()
    _run(export, dest, *SWITCHES, fail=True)
    assert dest.read_bytes() == previous
    other = tmp_path / "other.csv"
    rows.append(rows[0])
    write()
    assert "duplicate" in _run(export, other, *SWITCHES, fail=True)
    rows.pop()
    last = rows.pop()
    write()
    assert "missing feature" in _run(export, other, *SWITCHES, fail=True)
    rows.append(dict(last, settings_id="different"))
    write()
    assert "disagree" in _run(export, other, *SWITCHES, fail=True)
    rows[-1] = last
    write()
    metadata = export / "manifest.json"
    manifest = json.loads(metadata.read_text(encoding="utf8"))
    manifest["observations"][0]["parent_review"] = "Unresolved"
    metadata.write_text(json.dumps(manifest), encoding="utf8")
    assert "disagree" in _run(export, other, *SWITCHES, fail=True)
    assert not other.exists()
