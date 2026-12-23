"""Exercise the desktop's display choices independently of project data."""

import csv
import os
from collections.abc import Iterator
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
from typing import TYPE_CHECKING, Any
from unittest.mock import Mock

import numpy as np
import pytest
from tests.desktop.traces import create_roi_workbook, create_trace_project

from oscarkit import Draft, Project, Recording, export_results
from oscarkit.desktop.model import ComputeService, SynchronousCompute
from oscarkit.model import Window
from oscarkit.settings import BaselineSettings, FrequencyBand, PolynomialFit

if TYPE_CHECKING:
    from oscarkit.desktop import Inspector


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
        first = plots.guides.regions[0][0]
        # The first window spans minutes 1 to 17. Its edges stay in seconds.
        assert first.getRegion() == (60, 1020)
        QTest.keyClick(view, Qt.Key.Key_Right, ctrl)
        tree = view.explorer.rois
        tree.setFocus()
        QTest.keyClick(tree, Qt.Key.Key_Down, ctrl)
        assert model.selection.window_id == "w2"
        assert model.selection.roi_id == "R2"
        # Qt's default tree navigation also accepts modified arrows.
        for arrow in (Qt.Key.Key_Up, Qt.Key.Key_Down):
            QTest.keyClick(tree, arrow, alt)
            assert tree.currentItem() is view.explorer.roi_items["R2"]
            assert model.selection.roi_id == "R2"
        assert plots.guides.regions[0][0] is first
        assert plots._context["R2"][0].getData()[0] is None
        for roi in ("R1", "R3"):
            raw, corrected = plots._context[roi]
            np.testing.assert_array_equal(
                raw.getData()[1], model.draft.recording.channel_values("ratio", roi)
            )
            # Top-level peers supply raw context only.
            assert corrected.getData()[0] is None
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
        view.point_toggle.click()
        assert not plots.points

        view.time_axis.setXRange(1350, 1650, padding=0)
        QTest.keyClick(view, Qt.Key.Key_Right, alt)
        assert model.selection.recording_id == "south"
        # The next recording starts at minute 2 and has no R4.
        assert first.getRegion() == (120, 1620)
        assert len(plots.guides.regions) == 2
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
        assert not reopened.point_toggle.isChecked()
        assert not reopened.plots["ratio"].points
        assert reopened.model.views["south"].follow
        np.testing.assert_allclose(reopened.time_axis.viewRange()[0], (1350, 1650))
    finally:
        reopened.close()


@pytest.fixture
def child_view(tmp_path: Path) -> Iterator["Inspector"]:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6.QtWidgets import QApplication

    from oscarkit.desktop import Inspector

    app = QApplication.instance() or QApplication([])
    project = create_trace_project(tmp_path / "traces")
    view = Inspector(SynchronousCompute())
    try:
        assert view.open_project(project.path)
        view.show()
        view.activateWindow()
        tree = view.explorer.rois
        tree.setCurrentItem(view.explorer.roi_items["R3"])
        app.processEvents()
        yield view
    finally:
        view.close()


def test_roi_map_tracks_signals_and_releases_space(
    child_view: "Inspector", tmp_path: Path
) -> None:
    # This workbook has seven boxes with measured signals. R8 has no box,
    # R9 has no signal and the first column belongs to R3.
    from PySide6.QtCore import QRectF, Qt
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication

    from oscarkit.desktop.roi_map import _fit

    view, explorer = child_view, child_view.explorer
    panel = explorer.roi_map
    assert panel.isHidden()
    path = tmp_path / "Trial.xlsx"
    create_roi_workbook(path)
    assert view.open_path(path)
    QApplication.processEvents()
    assert explorer.recordings.count() == 1
    assert explorer.recordings.item(0).text() == "Trial"
    assert explorer.windows.count() == 1
    assert panel.isVisible()
    assert panel.selected == "R1"
    top = panel.mapTo(explorer, panel.rect().topLeft()).y()
    assert top > explorer.rois.mapTo(explorer, explorer.rois.rect().bottomLeft()).y()
    boxes = _fit(panel.boxes, QRectF(0, 0, 200, 130))
    assert set(boxes) == {f"R{i}" for i in range(1, 8)}
    assert boxes["R1"].width() / boxes["R1"].height() == pytest.approx(170 / 145)
    assert boxes["R1"].x() < boxes["R2"].x()
    assert boxes["R1"].y() > boxes["R2"].y()
    first = panel.grab().toImage().scaled(panel.size())
    QTest.keyClick(explorer.rois, Qt.Key.Key_Down, Qt.KeyboardModifier.ControlModifier)
    assert panel.selected == "R2"
    assert "(240, 15)" in panel.toolTip()
    second = panel.grab().toImage().scaled(panel.size())
    # Ignore the title. Both outlines must change as the selection moves.
    top = panel.fontMetrics().height() + 3
    area = _fit(panel.boxes, QRectF(panel.rect()).adjusted(10, top + 10, -10, -10))
    for key in ("R1", "R2"):
        region = area[key].toAlignedRect()
        assert first.copy(region) != second.copy(region)
    explorer.rois.setCurrentItem(explorer.roi_items["R8"])
    assert panel.selected == "R8"
    assert "No matching box" in panel.toolTip()
    assert panel.grab().toImage().scaled(panel.size()) != second

    rec = view.recording
    assert rec is not None
    plain = replace(rec, source=replace(rec.source, attributes=()))
    draft = Draft.start(rec).add_recording(replace(plain, recording_id="plain"))
    project = Project.create(tmp_path / "mixed", draft.select_recording("plain"))
    assert view.open_project(project.path)
    model = view.model
    assert model is not None
    model.select(recording_id="plain")
    QApplication.processEvents()
    assert panel.isHidden()
    assert explorer.splitter.sizes()[-1] == 0
    assert not panel.boxes
    assert not panel.toolTip()
    model.select(recording_id="Trial")
    QApplication.processEvents()
    assert panel.isVisible()
    assert panel.height() > 0
    assert panel.selected == model.selection.roi_id
    model.apply(lambda d: d.reimport_recording(plain))
    assert panel.isHidden()
    model.undo()
    assert panel.isVisible()
    assert panel.selected == model.selection.roi_id


def test_map_clicks_use_the_visible_shape_and_resolve_overlaps(
    child_view: "Inspector", tmp_path: Path
) -> None:
    # The R4 ellipse lies inside R1. R2 has no neighbours. Coordinates
    # here are in logical widget pixels so the same clicks work at high DPI.
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication, QMenu

    from oscarkit import Roi, read_workbook

    path = tmp_path / "clicks.xlsx"
    create_roi_workbook(path)
    rec = read_workbook(path, recording_id="clicks").recording
    draft = Draft.start(rec).set_roi(Roi(roi_id="R4", label="R4", parent_id="R1"))
    project = Project.create(tmp_path / "mapped", draft)
    view = child_view
    assert view.open_project(project.path)
    model = view.model
    assert model is not None
    explorer = view.explorer
    panel = explorer.roi_map
    panel.grab()
    first = model.selection
    rect = panel._paths["R2"].boundingRect()
    left = Qt.MouseButton.LeftButton
    QTest.mouseClick(panel, left, pos=rect.topLeft().toPoint())
    QTest.mouseClick(panel, Qt.MouseButton.RightButton, pos=rect.center().toPoint())
    assert model.selection == first
    QTest.mouseClick(panel, left, pos=rect.center().toPoint())
    assert model.selection == replace(first, roi_id="R2")
    assert explorer.rois.currentItem() is explorer.roi_items["R2"]
    view.resize(950, 650)
    QApplication.processEvents()
    panel.grab()
    child = panel._paths["R4"].boundingRect().center().toPoint()
    QTest.mouseClick(panel, left, pos=child)
    menu = panel.findChild(QMenu)
    assert menu is not None
    assert menu.isVisible()
    assert {a.data() for a in menu.actions()} == {"R1", "R4"}
    QTest.keyClick(menu, Qt.Key.Key_Escape)
    assert panel.selected == "R2"
    QTest.mouseClick(panel, left, pos=child)
    action = next(a for a in menu.actions() if a.data() == "R4")
    QTest.mouseClick(menu, left, pos=menu.actionGeometry(action).center())
    assert model.selection == replace(first, roi_id="R4")
    assert explorer.roi_items["R1"].isExpanded()
    assert explorer.rois.currentItem() is explorer.roi_items["R4"]
    explorer.roi_items["R1"].setExpanded(False)
    panel.grab()
    QTest.mouseClick(
        panel, left, pos=panel._paths["R4"].boundingRect().center().toPoint()
    )
    action = next(a for a in menu.actions() if a.data() == "R4")
    QTest.mouseClick(menu, left, pos=menu.actionGeometry(action).center())
    assert explorer.roi_items["R1"].isExpanded()
    assert not model.draft.dirty


def test_explorer_keeps_one_family_across_windows(child_view: "Inspector") -> None:
    # In comparison R3 and R4 belong to R1. The controls recording reuses
    # those first three identifiers as unrelated top-level ROIs.
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication, QListWidget

    view = child_view
    model, explorer = view.model, view.explorer
    assert model is not None
    tree = explorer.rois
    root = explorer.roi_items["R1"]
    child = explorer.roi_items["R3"]
    assert tree.topLevelItemCount() == 2
    assert child.parent() is root
    assert tree.currentItem() is child
    # Curation always has an active target, even after a Ctrl-click.
    before = model.selection
    for items in (explorer.recordings, explorer.windows, tree):
        rect = items.visualRect(items.currentIndex())
        QTest.mouseClick(
            items.viewport(),
            Qt.MouseButton.LeftButton,
            Qt.KeyboardModifier.ControlModifier,
            rect.center(),
        )
        assert items.selectionModel().isSelected(items.currentIndex())
        assert model.selection == before

    def click(items: QListWidget, row: int) -> None:
        rect = items.visualItemRect(items.item(row))
        QTest.mouseClick(items.viewport(), Qt.MouseButton.LeftButton, pos=rect.center())
        QApplication.processEvents()

    assert explorer.windows.count() == 2
    click(explorer.windows, 1)
    assert model.selection.window_id == "B"
    assert tree.currentItem() is child
    assert view.bounds.fields[0].text() == "1920.0"
    root.setExpanded(False)
    assert "comparison · B · R3" in view.windowTitle()
    QTest.keyClick(tree, Qt.Key.Key_Down, Qt.KeyboardModifier.ControlModifier)
    assert root.isExpanded()
    assert tree.currentItem() is explorer.roi_items["R4"]
    assert model.selection.roi_id == "R4"
    assert {"ratio", "intensity"} == {
        line.split()[0] for line in view.summary.text().splitlines()
    }
    previous = model.selection
    click(explorer.recordings, 1)
    assert model.selection.recording_id == "controls"
    assert tree.topLevelItemCount() == 3
    assert explorer.roi_items["R3"].parent() is None
    assert explorer.windows.currentItem().text().startswith("long")
    click(explorer.recordings, 0)
    assert model.selection == previous
    assert tree.currentItem() is explorer.roi_items["R4"]
    assert explorer.windows.currentRow() == 1
    click(explorer.windows, 0)
    assert model.selection.window_id == "A"
    assert model.selection.roi_id == "R4"
    assert view.condition.isEnabled()
    assert not model.draft.dirty
    # Blank space belongs to the right of the time fields on a wide screen.
    view.resize(1800, 700)
    QApplication.processEvents()
    click(explorer.windows, 1)
    start, end = view.bounds.fields
    assert end.x() - start.x() < 350
    assert start.x() < 130
    click(explorer.windows, 0)
    # The numeric editor may need a line of its own at large font sizes.
    view.resize(960, 700)
    QApplication.processEvents()
    click(explorer.windows, 1)
    assert view.width() <= 960
    assert view.bounds.isVisible()
    assert view.bounds.mapTo(view, view.bounds.rect().bottomRight()).x() < view.width()


def test_view_toolbar_and_hidden_explorer_keep_the_same_edit_target(
    child_view: "Inspector",
) -> None:
    # On the manufactured 60 min clock the first window ends at 27 min.
    # Fitting the view should never select the full recording for analysis.
    from PySide6.QtCore import Qt
    from PySide6.QtGui import QAction
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication, QMenu, QToolButton

    view = child_view
    model = view.model
    assert model is not None
    view.resize(960, 700)
    QApplication.processEvents()

    def click(action: QAction) -> None:
        button = view.view_bar.widgetForAction(action)
        assert isinstance(button, QToolButton)
        assert button.isVisible()
        button.click()
        QApplication.processEvents()

    assert view.explorer.isVisible()
    assert not view.explorer.windows.horizontalScrollBar().isVisible()
    assert "261 samples" in view.summary.text()
    assert "The measurement is available" not in view.summary.text()
    assert not view.file_bar.isVisible()
    menu = view.view_menu
    assert view.settings_action not in view.view_bar.actions()
    assert view.tabs.cornerWidget() is view.project_settings
    assert view.project_settings.isVisible()
    assert view.project_settings.text() == "Measurement settings…"
    assert menu.follow.text() == "Fit window"
    assert menu.show_points.text() == "Point types…"
    assert menu.show_points.iconText() == "Point types…"
    assert menu.options["events"].text() == "Show points"
    assert menu.options["overlay"].iconText() == "Overlay"
    assert view.settings_action in view.settings_menu.actions()
    assert menu.show_points in view.settings_menu.actions()
    assert set(view.baselines) == {"ratio", "intensity"}
    for key, group in view.baselines.items():
        submenu = group.parent()
        assert isinstance(submenu, QMenu)
        assert submenu.menuAction() in view.settings_menu.actions()
        assert key in submenu.title()
    # Font metrics vary across platforms. On narrow screens every control
    # can also be reached by its ordinary View menu action.
    for action in (
        view.panel_action,
        menu.fit,
        menu.follow,
        menu.options["overlay"],
        menu.options["separate"],
        menu.options["spectrum"],
        menu.options["events"],
        menu.show_points,
    ):
        assert action in menu.actions()
        assert action in view.view_bar.actions()
    selection, result = model.selection, model.current
    click(menu.follow)
    np.testing.assert_allclose(view.time_axis.viewRange()[0], [-2.4, 1682.4], atol=1)
    width = view.plots["ratio"].width()
    click(view.panel_action)
    assert not view.explorer.isVisible()
    assert view.bounds.isVisible()
    assert view.selection_caption.isVisible()
    assert "R3" in view.selection_caption.text()
    assert view.plots["ratio"].width() > width
    np.testing.assert_allclose(view.time_axis.viewRange()[0], [-2.4, 1682.4], atol=1)
    click(menu.fit)
    np.testing.assert_allclose(view.time_axis.viewRange()[0], [-72, 3672], atol=1)
    assert model.selection == selection
    assert model.current is result
    view.resize(max(960, view.view_bar.sizeHint().width() + 32), 700)
    QApplication.processEvents()
    click(menu.options["overlay"])
    click(menu.options["separate"])
    click(menu.options["spectrum"])
    assert view.overlay is not None
    assert view.overlay.isVisible()
    assert view.overlay.detector.plot.isVisible()
    assert view.overlay.spectra[0].plot.isVisible()
    QTest.keyClick(view, Qt.Key.Key_Right, Qt.KeyboardModifier.ControlModifier)
    assert model.selection.window_id == "B"
    assert "B" in view.selection_caption.text()
    click(view.panel_action)
    assert view.explorer.isVisible()
    assert not view.selection_caption.isVisible()
    assert view.explorer.windows.currentItem().data(Qt.ItemDataRole.UserRole) == "B"
    assert not model.draft.dirty


def test_overlay_shares_the_applied_baselines_and_shortcuts(
    child_view: "Inspector",
) -> None:
    # Both fitted baselines already appear on the individual raw plots.
    # Toggling them in the overlay must change only the display.
    from PySide6.QtCore import Qt

    view = child_view
    overlay = view.overlay
    assert overlay is not None
    draft = view.draft
    view.overlay_button.click()
    fits = overlay.raw.baselines
    for i, source in enumerate(view.plots.values()):
        for axes in (overlay.raw, overlay.corrected, overlay.detector):
            line = axes.curves[i].opts["pen"]
            assert line.style() == Qt.PenStyle.SolidLine
            assert line.color().name() == view.plot_style.readouts[i]
        assert fits[i].getViewBox() is overlay.raw.views[i]
        assert fits[i].opts["pen"].style() == Qt.PenStyle.DashLine
        assert fits[i].opts["pen"].color().name() == view.plot_style.readouts[i]
        assert fits[i].xData is not None
        np.testing.assert_allclose(fits[i].getData(), source.baseline.getData())
    menu = view.settings_menu.baseline_menu
    assert menu.menuAction() in view.view_bar.actions()
    # Native Windows menus discard the text on section separators.
    labels = [a.text() for a in menu.actions() if not a.isSeparator()]
    assert labels[0] == "ratio · all recordings"
    assert "intensity · all recordings" in labels
    assert "Display only" in labels
    visible = view.view_menu.options["baseline"]
    assert visible in menu.actions()
    visible.trigger()
    assert all(fit.xData is None for fit in fits)
    assert "hidden" in overlay.caption.text()
    visible.trigger()
    assert all(fit.xData is not None for fit in fits)
    edit = [a for a in menu.actions() if a.text() == "Edit baseline…"]
    edit[1].trigger()
    dialog = view.settings_dialog
    assert dialog is not None
    assert dialog.tabs.currentIndex() == 1
    assert not menu.isEnabled()
    dialog.reject()
    assert view.draft is draft
    assert menu.isEnabled()
    off = view.baselines["intensity"].actions()[0]
    assert off in menu.actions()
    off.trigger()
    assert fits[0].xData is not None
    assert fits[1].xData is None
    view.undo_action.trigger()
    assert fits[1].xData is not None


def test_overlay_distinguishes_failed_fits_from_zero(child_view: "Inspector") -> None:
    # One observation cannot fit a straight line. The other readout can
    # fit the zero line, even though it cannot divide by that baseline.
    from oscarkit.settings import ReadoutSettings

    recording = Recording.from_arrays(
        [0, 1, 2, 3],
        {"sparse": {"R1": [np.nan, 1, np.nan, np.nan]}, "flat": {"R1": [0, 0, 0, 0]}},
        recording_id="fits",
    )
    setting = ReadoutSettings(
        baseline=BaselineSettings(fit=PolynomialFit(degree=1), correction="fractional")
    )
    view = child_view
    view._open(Draft.start(recording, settings=setting), None)
    view.overlay_button.click()
    overlay = view.overlay
    assert overlay is not None
    sparse, flat = overlay.raw.baselines
    assert sparse.xData is None
    np.testing.assert_array_equal(flat.yData, np.zeros(4))
    view.baselines["flat"].actions()[0].trigger()
    try:
        assert "fitted baselines" not in overlay.caption.text()
        view.view_menu.options["baseline"].trigger()
        assert "hidden" not in overlay.caption.text()
    finally:
        view.undo_action.trigger()


def test_baseline_shortcut_returns_to_each_readouts_fit(
    child_view: "Inspector",
) -> None:
    # The two traces have the same filter but different correction rules.
    # An excursion to constant subtraction must restore all filter parameters.
    view = child_view
    model = view.model
    assert model is not None
    before = model.draft.settings_file
    original = view.result
    assert original is not None
    ratio = original.settings.baseline
    _, constant, custom = view.baselines["ratio"].actions()
    try:
        constant.trigger()
        assert view.result is not None
        assert view.result.settings.baseline.fit == PolynomialFit()
        assert custom.isVisible()
        assert custom.data() == ratio
        other = view.baselines["intensity"]
        intensity = other.checkedAction().data()
        assert intensity.correction == "fractional"
        other.actions()[0].trigger()
        assert other.actions()[2].data() == intensity
        other.actions()[2].trigger()
        assert constant.isChecked()
        # Canceling a preview must not replace the shortcut's saved fit.
        fit = BaselineSettings(fit=PolynomialFit(degree=2), correction="subtract")
        settings = replace(model.draft.settings_for("ratio"), baseline=fit)
        model.preview_settings(
            model.draft.settings_file.with_readout("ratio", settings)
        )
        assert view.baselines["ratio"].checkedAction().data() == fit
        model.finish_settings(None)
        assert custom.data() == ratio
        custom.trigger()
        assert model.draft.settings_file == before
        assert not model.draft.dirty
        assert view.result == original
        view.undo_action.trigger()
        assert constant.isChecked()
        view.redo_action.trigger()
        assert view.baselines["ratio"].checkedAction().data() == ratio
    finally:
        model.finish_settings(None)
        while model.draft.dirty and model.draft.can_undo:
            model.undo()


def test_baseline_shortcuts_cover_unselected_and_disabled_fits(
    child_view: "Inspector",
) -> None:
    # The settings dialog can change intensity independently of ratio.
    # The saved ratio has no fit but does specify where a fit would split.
    view = child_view
    assert view.model is not None
    project = view.model.project
    assert project is not None
    ratio = replace(
        project.draft.settings_for("ratio"),
        baseline=BaselineSettings(split="at_breaks"),
    )
    project.save(project.draft.set_settings(ratio, readout="ratio"))
    assert view.open_project(project.path)
    model = view.model
    assert model is not None
    before = model.draft.settings_file
    intensity = model.draft.settings_for("intensity")
    changed = replace(intensity, baseline=BaselineSettings())
    off, constant, custom = view.baselines["ratio"].actions()
    try:
        model.finish_settings(before.with_readout("intensity", changed))
        other_off, _, other_custom = view.baselines["intensity"].actions()
        assert other_off.isChecked()
        assert other_custom.data() == intensity.baseline
        other_custom.trigger()
        assert not custom.isVisible()
        constant.trigger()
        off.trigger()
        assert view.baselines["ratio"].checkedAction().data() == ratio.baseline
        assert model.draft.settings_file == before
        assert not model.draft.dirty
    finally:
        while model.draft.dirty and model.draft.can_undo:
            model.undo()


def test_reference_spectrum_and_export(child_view: "Inspector", tmp_path: Path) -> None:
    # R3 repeats every 3 min in A. Its extra harmonic is at 2/3 cycles/min.
    from PySide6.QtWidgets import QApplication

    view = child_view
    model = view.model
    assert model is not None
    plots = view.plots["ratio"]
    assert view.plots["ratio"].spectrum is None
    result = view.result
    assert result is not None
    folder = export_results(result, tmp_path / "bins", include_spectra=True)
    with (folder / "spectra.csv").open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    frequencies = np.array([float(row["frequency_hz"]) for row in rows])
    density = np.array([float(row["density"]) for row in rows])
    view.overlay_button.click()
    menu = view.view_menu
    menu.options["spectrum"].trigger()
    QApplication.processEvents()
    overlay = view.overlay
    assert overlay is not None
    assert overlay.isVisible()
    assert overlay.frequency is not None
    assert overlay.frequency.plot.isVisible()
    left, right = overlay.spectra
    assert left.view is overlay.frequency.views[0]
    assert right.view is overlay.frequency.views[1]
    np.testing.assert_allclose(left.curve.getData(), (frequencies, density))
    intensity = model.draft.measure("A", "R3", "intensity").result
    assert intensity is not None
    np.testing.assert_allclose(
        right.curve.getData(), (intensity.spectrum.frequency_hz, intensity.spectrum.psd)
    )
    assert intensity.spectrum.psd_unit in right.caption.text()
    assert left.marker.getData()[0][0] == pytest.approx(1 / 180, abs=0.0001)
    clock = view.time_axis.viewRange()[0]
    left.plot.setXRange(0.002, 0.01, padding=0)
    QApplication.processEvents()
    np.testing.assert_allclose(right.view.viewRange()[0], [0.002, 0.01], atol=0.0001)
    np.testing.assert_allclose(view.time_axis.viewRange()[0], clock)
    right.view.setYRange(1, 2, padding=0)
    menu.fit.trigger()
    assert right.view.viewRange()[1][0] <= 0
    assert left.plot.viewRange()[0][1] >= 1 / 12
    assert view.result is result
    view.overlay_button.click()
    QApplication.processEvents()
    spec = plots.spectrum
    other = view.plots["intensity"].spectrum
    assert spec is not None
    assert other is not None
    assert spec.plot.isVisible()
    assert other.plot.isVisible()
    assert rows[0]["density_unit"] in spec.caption.text()
    np.testing.assert_allclose(spec.curve.getData(), (frequencies, density))
    for action in menu._units.actions():
        if action.data() == "min":
            action.trigger()
    # Bins become 60 times wider. The power in each bin stays the same.
    np.testing.assert_allclose(spec.curve.getData(), (frequencies * 60, density / 60))
    assert "cycles/min" in spec.caption.text()
    assert "1 cycle/min" in view.summary.text()
    assert spec.marker.getData()[0][0] == pytest.approx(1 / 3, abs=0.005)
    assert spec.marker.getData()[1][0] == pytest.approx(max(density) / 60)
    assert view.result is result
    clock = view.time_axis.viewRange()[0]
    spec.plot.setXRange(0.15, 0.45, padding=0)
    QApplication.processEvents()
    np.testing.assert_allclose(other.plot.viewRange()[0], [0.15, 0.45], atol=0.002)
    np.testing.assert_allclose(view.time_axis.viewRange()[0], clock)
    spec.plot.setYRange(1, 2, padding=0)
    menu.fit.trigger()
    assert spec.plot.viewRange()[1][0] <= 0
    assert spec.plot.viewRange()[0][1] >= 5  # Nyquist on the 6 s sample clock.
    saved = model.draft.settings_file
    updated = replace(
        saved.spectrum,
        bands=(FrequencyBand(name="primary", low_hz=0.18 / 60, high_hz=0.43 / 60),),
        target_hz=(0.1 / 60, 1 / 60),
    )
    model.preview_settings(replace(saved, spectrum=updated))
    assert spec.search.getRegion() == pytest.approx([0.1, 1])
    assert spec.bands[0].getRegion() == pytest.approx([0.18, 0.43])
    assert "primary" in spec.caption.toolTip()
    model.finish_settings(None)
    assert not spec.bands[0].isVisible()
    assert not model.draft.dirty
    view.overlay_button.click()
    np.testing.assert_allclose(left.curve.getData(), (frequencies * 60, density / 60))
    menu.options["spectrum"].trigger()
    assert overlay.isVisible()
    assert not overlay.frequency.plot.isVisible()


def test_spectrum_distinguishes_an_interruption_from_zero(
    child_view: "Inspector",
) -> None:
    # The missing part of R2 exceeds the 60 s interpolation limit. R3 is flat.
    view = child_view
    model = view.model
    assert model is not None
    view.view_menu.options["spectrum"].trigger()
    plots = view.plots["ratio"]
    spec = plots.spectrum
    assert spec is not None
    assert spec.peers["R1"].getData()[0] is not None
    model.select(recording_id="controls", window_id="long", roi_id="R2")
    assert plots.raw_line.getData()[0] is not None
    assert spec.curve.getData()[0] is None
    assert spec.marker.getData()[0] is None
    assert spec.peers["R1"].getData()[0] is None
    assert not spec.search.isVisible()
    assert "gap exceeds" in view.summary.text()
    assert "gap exceeds" in spec.caption.text()
    model.select(roi_id="R3")
    assert "0 complete cycles" in view.summary.text()
    assert "zero" in spec.caption.text()
    assert spec.marker.getData()[0] is None
    assert spec.curve.getData()[0].size > 0
    np.testing.assert_allclose(spec.curve.getData()[1], 0, atol=1e-20)


def test_spectrum_zoom_with_late_and_missing_readouts(tmp_path: Path) -> None:
    # A spans 90 s. Two cycles need at least 2/90 Hz, above the 1/50 Hz
    # limit for five samples per cycle. There is no range to shade.
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6.QtWidgets import QApplication

    from oscarkit.desktop import Inspector

    app = QApplication.instance() or QApplication([])
    samples = np.arange(20)
    wave = {"R1": np.sin(samples)}
    slow = Recording.from_arrays(
        samples * 10,
        {"x": wave, "y": wave},
        recording_id="slow",
        sampling_interval_s=10,
    )
    fast = Recording.from_arrays(
        samples, {"x": wave}, recording_id="fast", sampling_interval_s=1
    )
    draft = Draft.start(
        slow,
        windows=(
            Window(window_id="A", start_s=0, end_s=90),
            Window(window_id="B", start_s=100, end_s=190),
        ),
    )
    project = Project.create(tmp_path / "clocks", draft.add_recording(fast))
    view = Inspector(Mock(spec=ComputeService))
    try:
        assert view.open_project(project.path)
        view.show()
        view.view_menu.options["spectrum"].trigger()
        model = view.model
        assert model is not None
        first = view.plots["x"].spectrum
        assert first is not None
        request = model.request("A", "R1", "x")
        assert request is not None
        assert model.accept(request.key, request.measure())
        app.processEvents()
        assert "No supported frequency range" in first.caption.text()
        assert not first.search.isVisible()
        assert "Search" not in first.caption.toolTip()
        first.plot.setRange(xRange=(0.01, 0.03), yRange=(0.5, 1.5), padding=0)
        for window, readout in (("A", "y"), ("B", "x")):
            late = model.request(window, "R1", readout)
            assert late is not None
            assert model.accept(late.key, late.measure())
            app.processEvents()
            np.testing.assert_allclose(
                first.plot.viewRange(), [[0.01, 0.03], [0.5, 1.5]]
            )
        model.select(recording_id="fast")
        active = model.request("W1", "R1", "x")
        assert active is not None
        assert model.accept(active.key, active.measure())
        view.view_menu.fit.trigger()
        app.processEvents()
        # A missing y must not restore the old clock's 0.05 Hz limit.
        assert first.curve.getData()[0][-1] == 0.5
        assert first.plot.viewRange()[0][1] >= 0.5
        view.overlay_button.click()
        assert view.overlay is not None
        left, right = view.overlay.spectra
        assert left.curve.getData()[0][-1] == 0.5
        assert right.curve.getData()[0] is None
        assert "Missing channel" in right.caption.text()
    finally:
        view.close()


def test_window_guides_follow_selection_in_both_layouts(
    child_view: "Inspector",
) -> None:
    # The two exposures are separated by a protocol mark at 30 minutes.
    from PySide6.QtCore import QEvent, QPointF, Qt
    from PySide6.QtGui import QHelpEvent
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication, QToolTip

    view = child_view
    model, overlay = view.model, view.overlay
    assert model is not None
    assert overlay is not None
    view.overlay_button.click()
    QApplication.processEvents()
    guides = [p.guides for p in view.plots.values()] + [overlay.guides]
    for guide in guides:
        (mark,) = guide.marks
        assert mark.value() == 1800
        assert getattr(mark, "label", None) is None
        assert "Change" in mark.toolTip()
        a, b = guide.regions
        for first, second in zip(a, b, strict=True):
            assert first.getRegion() == (60, 1620)
            assert second.getRegion() == (1920, 3480)
            assert 0 < second.brush.color().alpha() < first.brush.color().alpha()
            assert all(edge.pen.color().alpha() for edge in second.lines)
    raw = overlay.raw.plot
    point = raw.getViewBox().mapViewToScene
    pos = raw.mapFromScene(point(QPointF(2300, 0.78)))
    QTest.mouseClick(raw.viewport(), Qt.MouseButton.LeftButton, pos=pos)
    assert model.selection.window_id == "B"
    for guide in guides:
        a, b = guide.regions
        assert a[0].brush.color().alpha() < b[0].brush.color().alpha()
    assert not model.draft.dirty
    # A 24-pixel grip otherwise obscures protocol marks underneath it.
    try:
        model.trim(1800, 3480)
        for plot in (raw, view.plots["ratio"].raw):
            QApplication.processEvents()
            pos = plot.mapFromScene(
                plot.getViewBox().mapViewToScene(QPointF(1800, 0.78))
            )
            viewport = plot.viewport()
            event = QHelpEvent(QEvent.Type.ToolTip, pos, viewport.mapToGlobal(pos))
            QApplication.sendEvent(viewport, event)
            assert "Change · 1800 s" in QToolTip.text()
            assert "Drag the start" in QToolTip.text()
            QToolTip.hideText()
            view.overlay_button.click()
    finally:
        model.undo()


def test_coincident_mark_tooltips_retain_each_source_label() -> None:
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from oscarkit.desktop.guides import mark_tooltips
    from oscarkit.model import ProtocolMark

    marks = (
        ProtocolMark(source_row=3, time_s=60, label="Wash"),
        ProtocolMark(source_row=4, time_s=60, label="Start"),
    )
    assert mark_tooltips(marks, "min") == ((60, "Wash · 1 min\nStart · 1 min"),)


def test_detector_panel_owns_its_markers_in_both_layouts(
    child_view: "Inspector",
) -> None:
    # The comparison uses a fixed filter in both windows. Each detector
    # panel must use the same input times and values as its overlay.
    view = child_view
    model, overlay = view.model, view.overlay
    assert model is not None
    assert overlay is not None
    selection, result = model.selection, model.current
    menu = view.view_menu
    for plots in view.plots.values():
        signal = plots.corrected_line.opts["pen"]
        filtered = plots.detector_line.opts["pen"]
        assert signal.widthF() > filtered.widthF()
        assert signal.color().alpha() < filtered.color().alpha()
    menu.options["separate"].trigger()
    for plots in view.plots.values():
        assert plots.detector.isVisible()
        assert not plots.detector_line.isVisible()
        assert plots.markers.getViewBox() is plots.detector.getViewBox()
        assert plots.corrected_line.opts["pen"].color().alpha() == 255
        assert [p.data() for p in plots.markers.points()] == plots.points
    view.overlay_button.click()
    assert overlay.detector.plot.isVisible()
    for i, plots in enumerate(view.plots.values()):
        assert overlay.corrected.inputs[i].getData()[0] is None
        assert not len(overlay.corrected.markers[i].points())
        np.testing.assert_equal(
            overlay.detector.curves[i].getData(), plots.input_line.getData()
        )
        points = overlay.detector.markers[i].points()
        assert len(points)
        assert [p.data() for p in points] == plots.points
    menu.options["separate"].trigger()
    assert not overlay.detector.plot.isVisible()
    for i, plots in enumerate(view.plots.values()):
        assert not len(overlay.detector.markers[i].points())
        assert len(overlay.corrected.markers[i].points())
        np.testing.assert_equal(
            overlay.corrected.inputs[i].getData(), plots.input_line.getData()
        )
        assert plots.markers.getViewBox() is plots.corrected.getViewBox()
    menu.options["detector"].trigger()
    assert all(c.getData()[0] is None for c in overlay.corrected.inputs)
    assert all(c.opts["pen"].color().alpha() == 255 for c in overlay.corrected.curves)
    assert model.selection == selection
    assert model.current is result
    assert not model.draft.dirty


def test_edit_window_on_raw_traces(child_view: "Inspector") -> None:
    # Adapt the prototype drag: grab 8 pixels away from either line. The
    # 6 s clock has a sample at each integer multiple from 0 through 3600 s.
    import pyqtgraph as pg  # type: ignore[import-untyped]
    from PySide6 import QtCore as C
    from PySide6 import QtGui
    from PySide6 import QtWidgets as W
    from PySide6.QtTest import QTest

    view = child_view
    model = view.model
    assert model is not None
    assert model.window is not None
    plot = view.plots["ratio"]
    other = model.measurement("B", "R3", "ratio")
    # The two labelled intervals are 60 to 1620 s and 1920 to 3480 s.
    assert plot.guides.labels == [(840, "A"), (2700, "B")]
    left = C.Qt.MouseButton.LeftButton

    def point(panel: Any, t: float) -> C.QPoint:
        box = panel.getViewBox()
        y = sum(box.viewRange()[1]) / 2
        return C.QPoint(panel.mapFromScene(box.mapViewToScene(pg.Point(t, y))))

    def drag(
        panel: Any, origin: float, target: float, offset: int, *, switch: bool = False
    ) -> None:
        start = point(panel, origin) + C.QPoint(offset, 0)
        end = point(panel, target) + C.QPoint(offset, 0)
        viewport = panel.viewport()
        QTest.mouseMove(viewport, start)
        W.QApplication.processEvents()
        previous = pg.getConfigOption("mouseRateLimit")
        pg.setConfigOption("mouseRateLimit", 0)
        QTest.mousePress(viewport, left, pos=start)

        def move() -> None:
            event = QtGui.QMouseEvent(
                C.QEvent.Type.MouseMove,
                C.QPointF(end),
                C.QPointF(viewport.mapToGlobal(end)),
                C.Qt.MouseButton.NoButton,
                left,
                C.Qt.KeyboardModifier.NoModifier,
            )
            W.QApplication.sendEvent(viewport, event)

        try:
            move()
            assert "Preview" in view.summary.text()
            assert model.current is None
            assert model.measurement("B", "R3", "ratio") is other
            assert {p.window for p in plot.points} == {"B"}
            if view.overlay is not None and view.overlay.isVisible():
                for markers in view.overlay.corrected.markers:
                    assert {p.data().window for p in markers.points()} == {"B"}
            for grips in view._grips:
                assert (
                    tuple(line.value() for line in grips.lines) == model.moving_bounds
                )
            # The drag has no undo entry until release. A shortcut must not
            # consume a previous edit or abandon the unfinished gesture.
            draft = model.draft
            if draft.can_undo:
                QTest.keySequence(view, view.undo_action.shortcut())
            if draft.can_redo:
                QTest.keySequence(view, view.redo_action.shortcut())
            assert model.draft is draft
            assert model.moving_bounds is not None
            assert not view.undo_action.isEnabled()
            assert not view.redo_action.isEnabled()
            assert not view.open_action.isEnabled()
            assert not view.save_as_action.isEnabled()
            if switch:
                # With the explorer hidden the summary is the only visible count.
                before = view.bounds.sample_text
                assert before in view.summary.text()
                end = point(panel, 1320)
                move()
                assert before != view.bounds.sample_text
                assert view.bounds.sample_text in view.summary.text()
                QTest.keyClick(
                    view, C.Qt.Key.Key_Right, C.Qt.KeyboardModifier.ControlModifier
                )
                end = point(panel, 3000)
                move()
        finally:
            QTest.mouseRelease(viewport, left, pos=end)
            pg.setConfigOption("mouseRateLimit", previous)
            W.QApplication.processEvents()

    try:
        # A keyboard selection between mouse moves must cancel that drag.
        view.panel_action.trigger()
        W.QApplication.processEvents()
        assert not view.explorer.isVisible()
        drag(plot.raw, 1620, 1440, -8, switch=True)
        assert model.selection.window_id == "B"
        assert model.window.end_s == 3480
        assert not model.draft.dirty
        view.panel_action.trigger()
        model.select(window_id="A")
        view.view_menu.follow.trigger()
        W.QApplication.processEvents()
        original = plot.raw.viewRange()[0]
        drag(plot.raw, 60, 180, 8)
        assert view.open_action.isEnabled()
        assert view.save_as_action.isEnabled()
        assert model.window.start_s == pytest.approx(180, abs=6)
        assert model.window.end_s == 1620
        assert plot.guides.labels == [((model.window.start_s + 1620) / 2, "A")]
        assert plot.raw.viewRange()[0] == pytest.approx(original)
        drag(view.plots["intensity"].raw, 1620, 1440, -8)
        assert model.window.end_s == pytest.approx(1440, abs=6)
        assert model.selection.roi_id == "R3"
        assert model.measurement("B", "R3", "ratio") is other
        view.undo_action.trigger()
        assert model.window.end_s == 1620
        assert model.window.start_s == pytest.approx(180, abs=6)
        view.redo_action.trigger()
        assert model.window.end_s == pytest.approx(1440, abs=6)
        # Crossing the mark at 1800 s leaves the next window untouched.
        before = model.draft
        view.bounds.entered.emit(60, 1810)
        assert model.window.allow_mark_crossing
        assert model.draft.windows[1] == before.windows[1]
        view.undo_action.trigger()
        view.overlay_button.click()
        W.QApplication.processEvents()
        assert view.overlay is not None
        assert view.overlay.guides.labels == plot.guides.labels
        drag(view.overlay.raw.plot, model.window.start_s, 300, 8)
        assert model.window.start_s == pytest.approx(300, abs=6)
        view.overlay_button.click()
        view.view_menu.fit.trigger()
        W.QApplication.processEvents()
        QTest.mouseClick(plot.raw.viewport(), left, pos=point(plot.raw, 2300))
        assert model.selection.window_id == "B"
        assert model.selection.roi_id == "R3"
        # Numeric minutes and the sample arrows share the same native clock.
        model.select(recording_id="controls", roi_id="R1", window_id="long")
        for action in view.view_menu._units.actions():
            if action.data() == "min":
                action.trigger()
        field = view.bounds.fields[0]
        field.setFocus()
        field.selectAll()
        QTest.keyClicks(field, "5.9")
        QTest.keyClick(field, C.Qt.Key.Key_Return)
        assert model.window.start_s == 354
        buttons = view.bounds.findChildren(W.QToolButton)
        buttons[1].click()
        assert model.window.start_s == 366  # No sample at 360 s.
        buttons[2].click()
        assert model.window.end_s == 1494
        assert model.current is not None
        assert model.current.observation is not None
        assert model.current.observation.time_s.tolist() == list(range(366, 1495, 6))
        # An invalid pending edit cannot silently save the prior bounds.
        field.setFocus()
        field.selectAll()
        QTest.keyClicks(field, "90")
        assert not view.save_project()
        assert view.save_action.isEnabled()
        # Ctrl+S keeps focus in the field. Include the typed 7 min.
        field.selectAll()
        QTest.keyClicks(field, "7")
        from tests.desktop.saving import confirm_save

        confirm_save()
        QTest.keyClick(field, C.Qt.Key.Key_S, C.Qt.KeyboardModifier.ControlModifier)
        assert not model.draft.dirty
        assert view.project is not None
        reopened = Project.open(view.project.path).draft.select_recording("controls")
        measured = reopened.measure("long", "R1", "ratio")
        assert measured.observation is not None
        assert measured.observation.time_s.tolist() == list(range(420, 1495, 6))
    finally:
        while model.draft.dirty and model.draft.can_undo:
            model.undo()


def test_event_layers_and_hover_preserve_edit_target(child_view: "Inspector") -> None:
    # The edit target is A / R3 / ratio. The point belongs to B / R3 / intensity.
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication

    view = child_view
    model = view.model
    assert model is not None
    selection, result, requests = model.selection, model.current, model.wanted()
    assert selection.window_id == "A"
    plots = view.plots["intensity"]
    assert {p.window for p in plots.points} == {"A", "B"}
    assert {p.event.kind for p in plots.points} == {"minimum", "maximum"}
    assert all(p.event.detector == "peak" for p in plots.points)
    for window in ("A", "B"):
        shown = sum(p.window == window for p in plots.points)
        assert f"{window} · {shown} markers" in plots.title.text()
    assert any(p.event.censored for p in plots.points)
    view.overlay_button.click()
    menu = view.view_menu
    assert view.overlay is not None
    overlay = view.overlay.corrected
    view.time_axis.setXRange(120, 900, padding=0)
    spans = [(-0.15, 0.16), (-0.2, 0.2)]
    for box, span in zip(overlay.views, spans, strict=True):
        box.setYRange(*span, padding=0)
    menu.show_points.trigger()
    dialog = menu.dialog
    assert dialog.isVisible()
    assert not dialog.isModal()
    assert view.overlay.isVisible()
    assert not plots.isVisible()
    assert {"events", "detector"}.isdisjoint(dialog.checkboxes)
    assert view.point_toggle.isChecked()
    dialog.checkboxes["up"].click()
    dialog.checkboxes["censored"].click()
    menu.options["plateau"].trigger()
    QApplication.processEvents()
    # Each overlay axis must show the same coordinates and event identities
    # as its separate readout. Layer changes take effect before Close.
    for markers, source, box in zip(
        overlay.markers, view.plots.values(), overlay.views, strict=True
    ):
        assert markers.getViewBox() is box
        assert [s.data() for s in markers.points()] == source.points
        np.testing.assert_allclose(markers.getData(), source.markers.getData())
        assert any(p.event.detector == "plateau" for p in source.points)
        spot = next(
            s
            for s in markers.points()
            if 120 < s.pos().x() < 900 and s.data().event.kind == "up"
        )
        markers.hoverEvent(SimpleNamespace(exit=False, pos=spot.pos))
        assert source.spec.key in box.toolTip()
    view.point_toggle.click()
    assert not menu.options["events"].isChecked()
    assert dialog.checkboxes["up"].isChecked()
    assert all(not box.toolTip() for box in overlay.views)
    dialog.checkboxes["down"].click()
    assert all(not len(m.points()) for m in overlay.markers)
    assert not plots.points
    menu.options["events"].trigger()
    assert view.point_toggle.isChecked()
    assert all(
        any(s.data().event.kind == "down" for s in m.points()) for m in overlay.markers
    )
    dialog.checkboxes["down"].click()
    dialog.close()
    QApplication.processEvents()
    assert view.overlay.isVisible()
    assert menu.options["overlay"].isChecked()
    for box, span in zip(overlay.views, spans, strict=True):
        np.testing.assert_allclose(box.viewRange()[1], span)
    np.testing.assert_allclose(view.time_axis.viewRange()[0], (120, 900))
    view.overlay_button.click()
    assert plots.isVisible()
    assert not menu.options["overlay"].isChecked()
    np.testing.assert_allclose(view.time_axis.viewRange()[0], (120, 900))
    menu.fit.trigger()
    assert {p.event.detector for p in plots.points} == {"peak", "plateau"}
    assert not any(p.event.censored for p in plots.points)
    assert not any(p.event.kind == "down" for p in plots.points)
    QApplication.processEvents()
    spot = next(
        s
        for s in plots.markers.points()
        if s.data().window == "B"
        and s.data().event.kind == "up"
        and s.data().event.detector == "peak"
    )
    event = spot.data().event
    other = model.draft.measure("B", "R3", "intensity").result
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
    assert not view.point_toggle.isChecked()
    assert not plots.points
    assert "markers hidden" in plots.title.text()
    assert not plots.corrected.getViewBox().toolTip()
    assert model.current is result
    assert model.wanted() == requests
    assert not model.draft.dirty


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
        tree = view.explorer.rois
        tree.setCurrentItem(view.explorer.roi_items["R2"])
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


def test_parent_and_sibling_traces(child_view: "Inspector") -> None:
    from PySide6.QtCore import Qt

    view = child_view
    model = view.model
    assert model is not None
    p = view.plots["ratio"]
    # R3 shares R1 with R4. R2 and R5 are unrelated.
    for i in (0, 1):
        assert {
            roi for roi, pair in p._context.items() if pair[i].getData()[0] is not None
        } == {"R1", "R4"}
    for roi in ("R1", "R4"):
        raw, corrected = p._context[roi]
        np.testing.assert_array_equal(
            raw.getData()[1], model.draft.recording.channel_values("ratio", roi)
        )
        expected = model.draft.measure("A", roi, "ratio").result
        assert expected is not None
        np.testing.assert_array_equal(
            corrected.getData()[1], expected.baseline.corrected
        )
    assert p._context["R1"][0].opts["pen"].style() == Qt.PenStyle.DashLine
    # Zoom reveals the individual samples without replacing them.
    dense = p.raw_line.opts["symbolSize"]
    view.time_axis.setXRange(120, 180, padding=0)
    assert p.raw_line.opts["symbolSize"] > dense
    np.testing.assert_array_equal(
        p.raw_line.getData()[1], model.draft.recording.channel_values("ratio", "R3")
    )
    model.select(roi_id="R5")
    assert {
        roi for roi, pair in p._context.items() if pair[1].getData()[0] is not None
    } == {"R2"}
    model.select(roi_id="R1")
    assert all(pair[1].getData()[0] is None for pair in p._context.values())


def test_fit_commands_follow_the_window_in_one_recording(
    child_view: "Inspector",
) -> None:
    # Use the prototype's clipped-axis check on exposures with different
    # signal amplitudes. The active window has a 4% time margin per side.
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication

    view = child_view
    model = view.model
    assert model is not None
    p = view.plots["ratio"]
    ctrl = Qt.KeyboardModifier.ControlModifier
    # Fit the weaker window using its own data even after manual clipping.
    view.view_menu.options["separate"].setChecked(True)
    for panel in p.panels:
        panel.setYRange(1e6, 1e6 + 1, padding=0)
    QTest.keyClick(view, Qt.Key.Key_9, ctrl)
    QApplication.processEvents()
    assert view.view_menu.follow.isChecked()
    for panel, curve in zip(
        p.panels, (p.raw_line, p.corrected_line, p.input_line), strict=True
    ):
        x, y = curve.getData()
        a = y[(x >= 60) & (x <= 1620)]
        b = y[(x >= 1920) & (x <= 3480)]
        lo, hi = panel.viewRange()[1]
        assert lo <= min(a) <= max(a) <= hi
        if panel is not p.raw:
            assert hi < max(b)
        np.testing.assert_allclose(panel.viewRange()[0], [-2.4, 1682.4], atol=1)
    QTest.keyClick(view, Qt.Key.Key_Right, ctrl)
    assert model.selection.window_id == "B"
    assert model.selection.roi_id == "R3"
    np.testing.assert_allclose(view.time_axis.viewRange()[0], [1857.6, 3542.4])
    model.select(recording_id="controls")
    assert not view.view_menu.follow.isChecked()
    model.select(recording_id="comparison")
    assert view.view_menu.follow.isChecked()
    before = model.selection
    for panel in p.panels:
        panel.setYRange(1e6, 1e6 + 1, padding=0)
    # The full view leaves a 2% margin to see both endpoint markers.
    QTest.keyClick(view, Qt.Key.Key_0, ctrl)
    assert not view.view_menu.follow.isChecked()
    assert model.selection == before
    np.testing.assert_allclose(view.time_axis.viewRange()[0], [-72, 3672])
    for panel, curve in zip(
        p.panels, (p.raw_line, p.corrected_line, p.input_line), strict=True
    ):
        y = curve.getData()[1]
        lo, hi = panel.viewRange()[1]
        assert lo <= np.nanmin(y) <= np.nanmax(y) <= hi
    model.select(window_id="A")
    np.testing.assert_allclose(view.time_axis.viewRange()[0], [-72, 3672])
    view.view_menu.follow.trigger()
    with pytest.raises(KeyError):
        model.select(window_id="full")
    assert model.selection.window_id == "A"
    assert {k.observation.window_id for k in model.wanted()} == {"A", "B"}
    view.view_menu.fit.trigger()
    assert not view.view_menu.follow.isChecked()
    np.testing.assert_allclose(view.time_axis.viewRange()[0], [-72, 3672])


def test_fit_active_resets_both_locked_overlay_scales(child_view: "Inspector") -> None:
    # Each corrected readout has its own amplitude. The first window is weaker.
    view = child_view
    overlay = view.overlay
    assert overlay is not None
    view.overlay_button.click()
    view.view_menu.options["lock"].setChecked(True)
    for box in overlay.corrected.views:
        box.setYRange(1e6, 1e6 + 1, padding=0)
    view.view_menu.follow.trigger()
    for box, curve in zip(
        overlay.corrected.views, overlay.corrected.curves, strict=True
    ):
        x, y = curve.getData()
        a = y[(x >= 60) & (x <= 1620)]
        lo, hi = box.viewRange()[1]
        assert lo == pytest.approx(-hi)
        assert hi >= max(abs(a))
        assert hi < np.nanmax(abs(y))


@pytest.mark.parametrize("overlay", [False, True])
def test_fit_all_includes_pending_windows(tmp_path: Path, *, overlay: bool) -> None:
    # Hold the stronger B until after an explicit fit of A. The lock should
    # resume when the ROI changes, even if more measurements are pending.
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6.QtWidgets import QApplication

    from oscarkit.desktop import Inspector

    QApplication.instance() or QApplication([])
    project = create_trace_project(tmp_path / "traces")
    view = Inspector(Mock(spec=ComputeService))
    try:
        assert view.open_project(project.path)
        model = view.model
        assert model is not None
        model.select(roi_id="R3")
        assert view.overlay is not None
        if overlay:
            view.overlay_button.click()
            view.view_menu.options["lock"].setChecked(True)
            axis = view.overlay.corrected.views[0]
        else:
            view.view_menu.options["fit_y"].setChecked(False)
            axis = view.plots["ratio"].corrected
        first = model.request("A", "R3", "ratio")
        second = model.request("B", "R3", "ratio")
        assert first is not None
        assert second is not None
        assert model.accept(first.key, first.measure())
        view.view_menu.fit.trigger()
        later = second.measure()
        assert later.result is not None
        high = max(later.result.baseline.corrected)
        assert axis.viewRange()[1][1] < high
        assert model.accept(second.key, later)
        assert axis.viewRange()[1][1] >= high
        fitted = axis.viewRange()[1]
        model.select(roi_id="R4")
        if overlay:
            assert all(not len(m.points()) for m in view.overlay.corrected.markers)
        other = model.request("A", "R4", "ratio")
        assert other is not None
        assert model.accept(other.key, other.measure())
        np.testing.assert_allclose(axis.viewRange()[1], fitted)
    finally:
        view.close()
