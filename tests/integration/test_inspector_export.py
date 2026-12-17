"""Match the inspector's plotted samples and events to a script and its export."""

import csv
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from oscarkit import (
    Draft,
    Project,
    analyze,
    create_example,
    export_results,
    load_settings,
    read_csv,
)
from oscarkit.io import ColumnMapping, load_column_mapping


def test_loaded_fixed_cutoff_uses_the_returned_detector_line(tmp_path: Path) -> None:
    pytest.importorskip("PySide6")
    pg = pytest.importorskip("pyqtgraph")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication

    from oscarkit.desktop import Inspector

    folder = create_example(tmp_path / "starter")
    recipe = tmp_path / "fixed.toml"
    recipe.write_text("[detector_input]\nlowpass_cutoff_hz = 0.01\n", encoding="utf-8")
    settings = load_settings(recipe, legacy_readout="ratio")
    app = QApplication.instance() or QApplication([])
    view = Inspector()
    try:
        assert view.open_path(
            folder / "recording.xlsx",
            load_column_mapping(folder / "mapping.toml"),
            recipe,
        )
        app.processEvents()
        assert "0.01 Hz" in view.summary.text()
        assert view.result is not None
        direct = analyze(view.result.observation, settings.for_readout("ratio"))
        assert direct == view.result
        lines = [
            item.getData()[1]
            for item in view.plot.listDataItems()
            if isinstance(item, pg.PlotDataItem)
        ]
        np.testing.assert_array_equal(lines[0], direct.baseline.corrected)
        np.testing.assert_allclose(lines[1], direct.detector_values)
        assert not np.allclose(lines[0], lines[1])
        output = export_results(direct, tmp_path / "export")
        row = json.loads((output / "manifest.json").read_bytes())["observations"][0]
        assert row["support_segments"][0]["filter_grid"]["status"] == "ok"
        assert "detect.prepare@1" in row["peak_rule_versions"]
    finally:
        view.close()


@pytest.mark.parametrize("filename", ["recording.xlsx", "original.xls"])
def test_plotted_event_matches_export_and_failed_rerun_clears_view(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, filename: str
) -> None:
    pytest.importorskip("PySide6")
    pg = pytest.importorskip("pyqtgraph")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication

    from oscarkit.desktop import Inspector

    app = QApplication.instance() or QApplication([])
    folder = create_example(tmp_path / "starter")
    if filename == "original.xls":
        subprocess.run(
            [
                sys.executable,
                str(Path(__file__).parents[1] / "make_original_example.py"),
                str(folder),
            ],
            check=True,
        )
    measured = subprocess.run(
        [sys.executable, "-I", str(folder / "measure.py"), filename],
        cwd=tmp_path,
        check=True,
        capture_output=True,
        text=True,
    )
    script_export = Path(measured.stdout.strip())
    view = Inspector()
    try:
        assert view.open_path(
            folder / filename,
            load_column_mapping(folder / "mapping.toml"),
            load_settings(folder / "settings.toml"),
        )
        view.show()
        app.processEvents()
        initial = view.result
        assert initial is not None
        with (script_export / "events.csv").open(
            newline="", encoding="utf-8"
        ) as stream:
            rows = [r for r in csv.DictReader(stream) if r["roi_id"] == "R1"]
        gui_folder = tmp_path / "inspector-export"
        monkeypatch.setattr(
            "PySide6.QtWidgets.QFileDialog.getExistingDirectory",
            lambda *_: str(gui_folder),
        )
        view.choose_export()
        (gui_run,) = gui_folder.iterdir()
        with (gui_run / "events.csv").open(newline="", encoding="utf-8") as stream:
            assert list(csv.DictReader(stream)) == rows
        rows = [row for row in rows if row["detector"] == "peak"]
        view.crossings.setChecked(True)
        xs, ys = view.markers.getData()
        np.testing.assert_allclose(
            xs, [float(row["time_s"]) for row in rows], atol=1e-9
        )
        np.testing.assert_allclose(
            ys, [float(row["value"]) for row in rows], atol=1e-12
        )
        assert [(e.kind, e.sample) for e in view.visible_events] == [
            (r["kind"], int(r["sample_index"])) for r in rows
        ]
        view.events.setCurrentIndex(3)
        chosen_x, chosen_y = view.selected_marker.getData()
        assert chosen_x[0] == float(rows[3]["time_s"])
        assert chosen_y[0] == float(rows[3]["value"])
        view.columns.setCurrentIndex(1)
        control = view.result
        assert control is not None
        assert control.peak.status == "below_minimum_range"
        assert len(view.markers.points()) == 0
        assert view.export_action.isEnabled()
        view.columns.setCurrentIndex(0)

        def fail(*args: object, **kwargs: object) -> None:
            raise ValueError("test rerun failed")

        monkeypatch.setattr("oscarkit.session.analyze", fail)
        view.baseline.setCurrentIndex(1)
        assert view.result is None
        assert len(view.markers.points()) == 0
        assert not view.export_action.isEnabled()
        assert "test rerun failed" in view.summary.text()
        (raw,) = [
            item
            for item in view.plot.listDataItems()
            if isinstance(item, pg.PlotDataItem)
        ]
        times, values = raw.getData()
        np.testing.assert_array_equal(times, initial.observation.time_s)
        np.testing.assert_array_equal(values, initial.observation.values)
        marks = [
            item.value()
            for item in view.plot.items()
            if isinstance(item, pg.InfiniteLine)
        ]
        assert marks == [195.0]
    finally:
        view.baseline.setCurrentIndex(0)
        view.close()


@pytest.mark.parametrize("fractional", [False, True])
def test_reopened_project_draws_and_exports_the_two_stretches(
    tmp_path: Path, *, fractional: bool
) -> None:
    pytest.importorskip("PySide6")
    pg = pytest.importorskip("pyqtgraph")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication

    from oscarkit.desktop import Inspector

    times = [0, 15, 30, 45, 60, 150, 165, 180, 195, 210]
    csv_path = tmp_path / "pulses.csv"
    with csv_path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["Time", "Ratio"])
        writer.writerows(zip(times, [4, 0, 4, 0, 4] * 2, strict=True))
    mapping = ColumnMapping(
        header=True,
        time_column="Time",
        time_unit="s",
        channels={"ratio": {"R1": "Ratio"}},
    )
    rec = read_csv(csv_path, mapping, recording_id="pulses").recording
    recipe = tmp_path / "settings.toml"
    settings_text = '[support]\npolicy = "all_segments"\n'
    if fractional:
        settings_text += (
            '[baseline]\ntrend = {method="polynomial", degree=0}\n'
            'correction="fractional"\n'
        )
    recipe.write_text(settings_text, encoding="utf-8")
    project = Project.create(
        tmp_path / "saved",
        Draft.start(rec, load_settings(recipe, legacy_readout="ratio")),
    )
    app = QApplication.instance() or QApplication([])
    view = Inspector()
    try:
        assert view.open_project(project.path)
        app.processEvents()
        result = view.result
        assert result is not None
        lines = [
            item.getData()
            for item in view.plot.listDataItems()
            if isinstance(item, pg.PlotDataItem)
        ]
        assert [t.tolist() for t, _ in lines] == [times, times[:5], times[5:]]
        if fractional:
            expected = (np.array([4, 0, 4, 0, 4]) - 2.4) / 2.4
            assert (
                view.baseline.currentData()
                == load_settings(recipe, legacy_readout="ratio")
                .for_readout("ratio")
                .baseline
            )
            assert view.plot.getAxis("left").labelText.endswith("(1)")
            np.testing.assert_allclose(lines[0][1], np.tile(expected, 2))
            np.testing.assert_allclose(lines[1][1], expected)
        assert result.peak.n_cycles == 2
        assert result.peak.timing.crossing_to_crossing_mean_s is None
        output = export_results(result, tmp_path / "exports")
        manifest = json.loads((output / "manifest.json").read_text())["observations"][0]
        assert manifest["settings"]["support"]["policy"] == "all_segments"
        assert manifest["reference_segment"] == 0
        assert manifest["peak_rule_versions"] == [
            "support.gap@1",
            "support.reference@1",
            "detect.prepare@1",
            "detect.percentiles@1",
            "detect.peak@1",
            "cycles.values@1",
            "detector.summaries@1",
            "timing.edges@2",
        ]
        assert manifest["support_slice"] == [0, 5]
        assert [s["sample_slice"] for s in manifest["support_segments"]] == [
            [0, 5],
            [5, 10],
        ]
        with (output / "events.csv").open(newline="") as stream:
            peaks = [
                (int(r["segment"]), int(r["sample_index"]))
                for r in csv.DictReader(stream)
                if r["detector"] == "peak"
                and r["kind"] == "maximum"
                and r["censored"] == "false"
            ]
        assert peaks == [(0, 2), (1, 7)]
    finally:
        view.close()
