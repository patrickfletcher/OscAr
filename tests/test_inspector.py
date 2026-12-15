"""Use the actual plotted marker coordinates, writer and rerun behavior."""

import csv
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from oscarkit import create_example, load_settings
from oscarkit.io import load_column_mapping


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
