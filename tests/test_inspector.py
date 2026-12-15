"""Use the actual plotted marker coordinates, writer and rerun behavior."""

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
    settings = load_settings(recipe)
    app = QApplication.instance() or QApplication([])
    view = Inspector()
    try:
        assert view.open_path(
            folder / "recording.xlsx",
            load_column_mapping(folder / "mapping.toml"),
            settings,
        )
        app.processEvents()
        assert "0.01 Hz" in view.summary.text()
        assert view.result is not None
        direct = analyze(view.result.observation, settings)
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
        assert "detect.fixed_lowpass@1" in row["peak_rule_versions"]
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
                str(Path(__file__).with_name("make_original_example.py")),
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
        view.crossings.setChecked(True)
        xs, ys = view.markers.getData()
        np.testing.assert_allclose(
            xs, [float(row["time_s"]) for row in rows], atol=1e-9
        )
        np.testing.assert_allclose(
            ys, [float(row["value"]) for row in rows], atol=1e-12
        )
        assert [(e.kind, e.sample_index) for e in view.visible_events] == [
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

        monkeypatch.setattr("oscarkit.desktop.analyze", fail)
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
        tmp_path / "saved", Draft.start(rec, load_settings(recipe))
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
            assert view.baseline.currentData() == load_settings(recipe).baseline
            assert view.plot.getAxis("left").labelText.endswith("(1)")
            np.testing.assert_allclose(lines[0][1], np.tile(expected, 2))
            np.testing.assert_allclose(lines[1][1], expected)
        assert result.peak.n_cycles == 2
        assert result.peak.timing.period_mean_s is None
        output = export_results(result, tmp_path / "exports")
        manifest = json.loads((output / "manifest.json").read_text())["observations"][0]
        assert manifest["settings"]["support"]["policy"] == "all_segments"
        assert manifest["reference_segment"] == 0
        assert manifest["peak_rule_versions"] == [
            "support.gap@1",
            "support.reference@1",
            "detect.peak@1",
            "timing.edges@1",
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
                if r["kind"] == "maximum" and r["censored"] == "False"
            ]
        assert peaks == [(0, 2), (1, 7)]
    finally:
        view.close()


def test_open_dialogs_keep_headerless_first_sample_and_resolve_time_only_rows(
    tmp_path: Path,
) -> None:
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    import openpyxl  # type: ignore[import-untyped]
    from PySide6 import QtWidgets as W
    from PySide6.QtCore import QTimer

    from oscarkit.desktop import Inspector

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    app = W.QApplication.instance() or W.QApplication([])
    folder = create_example(tmp_path / "example")
    view = Inspector()

    def accept_roles() -> None:
        dialog = W.QApplication.activeModalWidget()
        assert isinstance(dialog, W.QDialog)
        dialog.accept()

    def map_columns() -> None:
        dialog = W.QApplication.activeModalWidget()
        assert isinstance(dialog, W.QDialog)
        unit = dialog.findChild(W.QComboBox)
        assert unit is not None
        unit.setCurrentText("min")
        dialog.accept()

    try:
        QTimer.singleShot(0, accept_roles)
        assert view.open_path(folder / "recording.xlsx")
        labeled = view.recording
        assert labeled is not None
        assert [m.time_s for m in labeled.marks] == [195.0]
        book = openpyxl.Workbook()
        book.active.append([0.25, 4])
        book.save(folder / "unnamed.xlsx")
        book.close()
        QTimer.singleShot(0, map_columns)
        assert view.open_path(folder / "unnamed.xlsx")
        single = view.result
        assert single is not None
        assert single.observation.time_s.tolist() == [15.0]
        assert single.peak.status == "too_few_samples"
        app.processEvents()
    finally:
        view.close()


def test_save_close_reopen_and_reimport_through_inspector(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    import openpyxl
    from PySide6 import QtWidgets as W
    from PySide6.QtCore import QTimer

    from oscarkit.desktop import Inspector

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    app = W.QApplication.instance() or W.QApplication([])
    folder = create_example(tmp_path / "example")
    source = folder / "recording.xlsx"
    project_path = tmp_path / "practice"
    view = Inspector()
    errors: list[str] = []
    monkeypatch.setattr(
        W.QMessageBox,
        "warning",
        lambda _parent, _title, message: errors.append(message),
    )
    monkeypatch.setattr(
        W.QMessageBox,
        "information",
        lambda _parent, _title, message: errors.append(message),
    )

    def dialog() -> W.QDialog:
        active = W.QApplication.activeModalWidget()
        assert isinstance(active, W.QDialog)
        return active

    def enter_bounds(name: str, start: str, end: str, note: str = "") -> None:
        active = dialog()
        fields = active.findChildren(W.QLineEdit)
        for field, value in zip(fields, (name, start, end, note), strict=True):
            field.setText(value)
        active.accept()

    def accept_reimport_rows() -> None:
        QTimer.singleShot(0, lambda: dialog().accept())
        dialog().accept()

    reopened = Inspector()
    try:
        assert view.open_path(
            source,
            load_column_mapping(folder / "mapping.toml"),
            load_settings(folder / "settings.toml"),
        )
        view.show()
        app.processEvents()
        QTimer.singleShot(0, lambda: enter_bounds("First", "15", "180"))
        view.add_window_button.click()
        QTimer.singleShot(0, lambda: enter_bounds("Second", "195", "555"))
        view.add_window_button.click()
        second = view.result
        assert second is not None
        view.windows.setCurrentIndex(view.windows.findData("First"))
        QTimer.singleShot(0, lambda: enter_bounds("First", "30", "165", "Trim edges."))
        view.edit_window_button.click()
        first = view.result
        assert first is not None
        assert first.observation.sample_offset == 1
        assert first.observation.time_s.tolist() == list(range(30, 166, 15))
        assert any(e.sample_index == 4 and e.time_s == 75 for e in first.peak.events)

        view.columns.setCurrentText("R2 · ratio")
        monkeypatch.setattr(
            W.QInputDialog, "getText", lambda *_, **__: ("Movement.", True)
        )
        view.exclude_button.click()
        assert view.result is not None
        assert view.result.peak.status == "excluded"
        assert "Movement." in view.summary.text()
        view.undo_action.trigger()
        assert view.result is not None
        assert view.result.peak.status == "below_minimum_range"
        view.redo_action.trigger()
        assert view.result is not None
        assert view.result.peak.status == "excluded"

        answers = W.QMessageBox.StandardButton
        monkeypatch.setattr(W.QMessageBox, "question", lambda *_: answers.Cancel)
        assert not view.close()
        assert view.isVisible()
        monkeypatch.setattr(W.QFileDialog, "getSaveFileName", lambda *_: ("", ""))
        monkeypatch.setattr(W.QMessageBox, "question", lambda *_: answers.Save)
        assert not view.close()
        monkeypatch.setattr(
            W.QFileDialog, "getSaveFileName", lambda *_: (str(project_path), "")
        )
        view.save_action.trigger()
        assert project_path.is_dir()
        view.plot.setXRange(20, 180, padding=0)
        assert view.close()
        monkeypatch.setattr(
            W.QFileDialog, "getExistingDirectory", lambda *_: str(project_path)
        )
        reopened.choose_project()
        assert reopened.columns.currentText() == "R2 · ratio"
        assert reopened.windows.currentData() == "First"
        np.testing.assert_allclose(reopened.plot.viewRange()[0], (20, 180))
        assert "Movement." in reopened.summary.text()
        reopened.columns.setCurrentText("R1 · ratio")
        assert reopened.result == first
        reopened.windows.setCurrentIndex(reopened.windows.findData("Second"))
        assert reopened.result == second

        reordered = folder / "reordered.xlsx"
        book = openpyxl.load_workbook(source)
        try:
            for row in book.active.iter_rows():
                row[1].value, row[2].value = row[2].value, row[1].value
            book.save(reordered)
        finally:
            book.close()
        monkeypatch.setattr(
            W.QFileDialog, "getOpenFileName", lambda *_: (str(reordered), "")
        )
        QTimer.singleShot(0, accept_reimport_rows)
        reopened.reimport_action.trigger()
        reopened.columns.setCurrentText("R2 · ratio")
        reopened.windows.setCurrentIndex(reopened.windows.findData("First"))
        assert "Movement." in reopened.summary.text()
        reopened.save_action.trigger()
        saved = Project.open(project_path).draft
        assert saved.recording.columns[0].roi_id == "R2"
        assert saved.exclusion_reason("First", "R2") == "Movement."
        assert errors == []
    finally:
        monkeypatch.setattr(
            W.QMessageBox, "question", lambda *_: W.QMessageBox.StandardButton.Discard
        )
        view.close()
        reopened.close()
