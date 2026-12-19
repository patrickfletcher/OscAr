"""Exercise the desktop's display choices independently of project data."""

import os
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from tests.desktop.traces import create_trace_project

from oscarkit import Project
from oscarkit.desktop.model import SynchronousCompute


def test_keyboard_and_local_view_round_trip(
    manufactured_project: Project,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # The fixture's first two windows and ROIs are w1, w2 and R1, R2.
    # The next recording is south. A view change cannot alter a saved file.
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6.QtCore import QSettings, Qt
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication, QLineEdit

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.display import _store

    app = QApplication.instance() or QApplication([])
    local = tmp_path / "display.ini"
    assert _store().format() == QSettings.Format.IniFormat
    monkeypatch.setattr(
        "oscarkit.desktop.display._store",
        lambda: QSettings(str(local), QSettings.Format.IniFormat),
    )
    ctrl = Qt.KeyboardModifier.ControlModifier
    alt = Qt.KeyboardModifier.AltModifier
    view = Inspector(SynchronousCompute())
    folder = manufactured_project.path
    try:
        assert view.open_project(folder)
        # Project.open creates the shared lock file on the first read.
        before = {p: p.read_bytes() for p in folder.rglob("*") if p.is_file()}
        view.show()
        app.processEvents()
        model = view.model
        assert model is not None
        plots = view.plots["ratio"]
        first = plots._regions[0][0]
        # The first window spans minutes 1 to 17. Its edges stay in seconds.
        assert first.getRegion() == (60, 1020)
        QTest.keyClick(view, Qt.Key.Key_Right, ctrl)
        QTest.keyClick(view.rois, Qt.Key.Key_Down, ctrl)
        assert model.selection.window_id == "w2"
        assert model.selection.roi_id == "R2"
        assert plots._regions[0][0] is first
        assert plots._context["R2"][0].getData()[0] is None
        for roi in ("R1", "R3"):
            raw, corrected = plots._context[roi]
            np.testing.assert_array_equal(
                raw.getData()[1], model.draft.recording.channel_values("ratio", roi)
            )
            expected = model.draft.measure("w2", roi, "ratio").result
            assert expected is not None
            np.testing.assert_array_equal(
                corrected.getData()[1], expected.baseline.corrected
            )
        draft = model.draft
        requests = model.wanted()
        result = model.current
        menu = view.view_menu
        menu.show_points.trigger()
        dialog = menu.dialog
        assert dialog.isVisible()
        dialog.checkboxes["up"].click()
        assert menu.options["up"].isChecked()
        menu.options["censored"].trigger()
        assert not dialog.checkboxes["censored"].isChecked()
        menu.options["plateau"].trigger()
        dialog.close()
        for action in menu._units.actions():
            if action.data() == "min":
                action.trigger()
        assert plots.corrected.getAxis("bottom").scale == 1 / 60
        point = next(p for p in plots.points if p.window == "w2")
        assert f"Time {point.event.time_s / 60:.6g} min" in point.tooltip
        assert model.draft is draft
        assert model.wanted() == requests
        assert model.current is result
        assert not draft.dirty

        view.time_axis.setXRange(1350, 1650, padding=0)
        QTest.keyClick(view, Qt.Key.Key_Right, alt)
        assert model.selection.recording_id == "south"
        # The next recording starts at minute 2 and has no R4.
        assert first.getRegion() == (120, 1620)
        assert len(plots._regions) == 2
        for curve in plots._context["R4"]:
            assert curve.getData()[0] is None
        menu.follow.trigger()
        assert menu.follow.isChecked()
        QTest.keyClick(view, Qt.Key.Key_Left, alt)
        assert not menu.follow.isChecked()
        assert model.selection.roi_id == "R2"
        np.testing.assert_allclose(view.time_axis.viewRange()[0], (1350, 1650))
        field = QLineEdit("one two", view)
        field.show()
        field.setFocus()
        app.processEvents()
        QTest.keyClick(field, Qt.Key.Key_Left, ctrl)
        assert model.selection.window_id == "w2"
    finally:
        view.close()
    assert local.exists()
    assert before == {p: p.read_bytes() for p in folder.rglob("*") if p.is_file()}

    reopened = Inspector(SynchronousCompute())
    try:
        assert reopened.open_project(folder)
        assert reopened.model is not None
        assert reopened.model.selection == model.selection
        assert reopened.model.time_unit == "min"
        assert reopened.view_menu.dialog.checkboxes["up"].isChecked()
        assert reopened.model.views["south"].follow
        np.testing.assert_allclose(reopened.time_axis.viewRange()[0], (1350, 1650))
    finally:
        reopened.close()


def test_event_layers_and_hover_preserve_edit_target(tmp_path: Path) -> None:
    # Adapt the prototype's event inspection task. The edit target is
    # A / R3 / ratio. The point belongs to B / R3 / intensity.
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication

    from oscarkit.desktop import Inspector

    app = QApplication.instance() or QApplication([])
    project = create_trace_project(tmp_path / "traces")
    view = Inspector(SynchronousCompute())
    try:
        assert view.open_project(project.path)
        view.show()
        view.rois.setCurrentIndex(view.rois.findData("R3"))
        model = view.model
        assert model is not None
        selection, result, requests = model.selection, model.current, model.wanted()
        assert selection.window_id == "A"
        assert selection.readout == "ratio"
        plots = view.plots["intensity"]
        assert {p.window for p in plots.points} == {"A", "B"}
        assert {p.event.kind for p in plots.points} == {"minimum", "maximum"}
        assert all(p.event.detector == "peak" for p in plots.points)
        for window in ("A", "B"):
            shown = sum(p.window == window for p in plots.points)
            assert f"{window} · {shown} markers shown" in plots.title.text()
        assert any(p.event.censored for p in plots.points)
        view.overlay_button.click()
        menu = view.view_menu
        menu.show_points.trigger()
        dialog = menu.dialog
        assert dialog.isVisible()
        assert not dialog.isModal()
        assert plots.isVisible()
        assert not menu.options["overlay"].isChecked()
        dialog.checkboxes["up"].click()
        dialog.checkboxes["censored"].click()
        menu.options["plateau"].trigger()
        assert {p.event.detector for p in plots.points} == {"peak", "plateau"}
        assert not any(p.event.censored for p in plots.points)
        assert not any(p.event.kind == "down" for p in plots.points)
        dialog.close()
        app.processEvents()
        spot = next(
            s
            for s in plots.markers.points()
            if s.data().window == "B"
            and s.data().event.kind == "up"
            and s.data().event.detector == "peak"
        )
        event = spot.data().event
        other = project.draft.measure("B", "R3", "intensity").result
        assert other is not None
        assert event in other.peak.events
        assert event.threshold is not None
        plots.markers.hoverEvent(SimpleNamespace(exit=False, pos=spot.pos))
        assert model.selection == selection
        tip = plots.corrected.getViewBox().toolTip()
        for label in (
            "Window B",
            "ROI R3",
            "intensity",
            f"Sample {event.sample}",
            f"Time {event.time_s:.6g} s",
            f"Threshold {event.threshold:.6g} 1",
            f"Cycle {event.cycle}",
        ):
            assert label in tip
        hits = []
        plots.markers.sigClicked.connect(lambda *_: hits.append(True))
        pos = plots.corrected.mapFromScene(plots.markers.mapToScene(spot.pos()))
        QTest.mouseClick(plots.corrected.viewport(), Qt.MouseButton.LeftButton, pos=pos)
        assert hits
        assert model.selection == selection
        menu.options["events"].setChecked(False)
        assert not plots.points
        assert "markers hidden" in plots.title.text()
        assert not plots.corrected.getViewBox().toolTip()
        assert model.current is result
        assert model.wanted() == requests
        assert not model.draft.dirty
    finally:
        view.close()


def test_overlay_reuses_curves_and_locks_independent_scales(
    manufactured_project: Project,
) -> None:
    # Both readouts share times but one has counts and one a ratio. The
    # overlay may change the axis scales only, never either set of samples.
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6.QtWidgets import QApplication

    from oscarkit.desktop import Inspector

    app = QApplication.instance() or QApplication([])
    view = Inspector(SynchronousCompute())
    try:
        assert view.open_project(manufactured_project.path)
        view.show()
        view.overlay_button.click()
        app.processEvents()
        overlay = view.overlay
        assert overlay is not None
        assert overlay.isVisible()
        for axis, name in (
            (overlay.raw, "raw_line"),
            (overlay.corrected, "corrected_line"),
        ):
            for layer, plots in zip(axis.curves, view.plots.values(), strict=True):
                np.testing.assert_equal(layer.getData(), getattr(plots, name).getData())
        assert "counts" in overlay.raw.plot.getAxis("right").labelText
        assert "(1)" in overlay.corrected.plot.getAxis("right").labelText
        view.view_menu.options["lock"].setChecked(True)
        ranges = [box.viewRange()[1] for box in overlay.raw.views]
        view.rois.setCurrentIndex(1)
        app.processEvents()
        for box, bounds in zip(overlay.raw.views, ranges, strict=True):
            np.testing.assert_allclose(box.viewRange()[1], bounds)
        view.view_menu.options["lock"].setChecked(False)
        app.processEvents()
        assert all(
            box.viewRange()[1][0] > original[0]
            for box, original in zip(overlay.raw.views, ranges, strict=True)
        )
        view.resize(940, 650)
        app.processEvents()
        left, right = overlay.corrected.views
        np.testing.assert_allclose(left.viewRange()[0], right.viewRange()[0], atol=5)
        view.view_menu.options["overlay"].setChecked(False)
        view.view_menu.options["fit_y"].setChecked(False)
        view.view_menu.options["dark"].trigger()
        app.processEvents()
        lo, hi = view.plots["intensity"].raw.viewRange()[1]
        # R2's intensity is 102 counts plus a sine wave of amplitude 1.
        assert lo <= 101 < 103 <= hi
        assert view.plots["ratio"].plot_style.background != "#ffffff"
    finally:
        view.close()
