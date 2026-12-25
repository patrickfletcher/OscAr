"""Exercise saved results through real tab, table and background job signals."""

from __future__ import annotations

import os
from collections.abc import Callable, Iterator
from dataclasses import replace
from pathlib import Path
from threading import Event, get_ident
from time import monotonic
from typing import TYPE_CHECKING

import numpy as np
import pytest
from tests.desktop.traces import (
    create_feature_project,
    create_roi_workbook,
    create_segment_project,
)

from oscarkit import Draft, Project, Recording
from oscarkit.desktop.feature_pairs import Axes, Group
from oscarkit.desktop.feature_sets import Feature
from oscarkit.desktop.results_model import (
    ResultRow,
    Scope,
    observations,
)
from oscarkit.settings import AgreementSettings, DetectorInputSettings, ReadoutSettings

if TYPE_CHECKING:
    from oscarkit.desktop import Inspector


@pytest.fixture
def viewer(monkeypatch: pytest.MonkeyPatch) -> Iterator[Inspector]:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.model import SynchronousCompute

    app = W.QApplication.instance() or W.QApplication([])
    monkeypatch.setattr(
        W.QMessageBox, "question", lambda *_: W.QMessageBox.StandardButton.Discard
    )
    view = Inspector(SynchronousCompute())
    view.resize(960, 620)
    view.show()
    try:
        yield view
    finally:
        view.close()
        app.processEvents()


def wait_until(done: Callable[[], bool]) -> None:
    from PySide6.QtCore import QEventLoop, QTimer

    start = monotonic()
    while not done() and monotonic() - start < 15:
        loop = QEventLoop()
        QTimer.singleShot(20, loop.quit)
        loop.exec()
    assert done()


def test_assign_subregions_checks_all_recordings_in_one_edit(
    viewer: Inspector, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # A has two small ROIs inside R1 and no shape for R8. In B both
    # identical larger boxes cover the small circle completely.
    from PySide6 import QtWidgets as W
    from tests.workbooks import write_book

    from oscarkit import read_workbook

    a, b = tmp_path / "A.xlsx", tmp_path / "B.xls"
    create_roi_workbook(a)
    rows: list[list[object]] = [
        ["Region 1: [Location: (0, 0), Size: (100, 100)]"],
        ["Region 2: [Location: (0, 0), Size: (100, 100)]"],
        ["Region 3: [Location: (40, 40), Size: (20, 20)]"],
        ["Time (s)", "R1 R1", "R2 R1", "R3 R1"],
        [0, 1, 2, 3],
        [1, 3, 2, 1],
        [2, 1, 2, 3],
    ]
    write_book(b, {"Signals": rows})
    draft = Draft.start(
        read_workbook(a, recording_id="A").recording,
        additional_recordings=(read_workbook(b, recording_id="B").recording,),
    )
    path = Project.create(tmp_path / "saved", draft).path
    assert viewer.open_project(path)
    model = viewer.model
    assert model is not None
    model.select(roi_id="R5")
    cancel = True

    def check(dialog: W.QDialog) -> int:
        assert dialog.windowTitle() == "Assign subregions"
        missing = dialog.findChild(W.QPlainTextEdit)
        assert missing is not None
        assert "A · R8" in missing.toPlainText()
        choices = {b.accessibleName(): b for b in dialog.findChildren(W.QComboBox)}
        for key in ("R4", "R5"):
            assert choices[f"Parent of {key} in A"].currentData() == "R1"
        ambiguous = choices["Parent of R3 in B"]
        assert ambiguous.currentData() is None
        assert "Pending" in ambiguous.currentText()
        # R6 and R7 are small and outside the larger boxes. Their size
        # calls for review even though there is no candidate by overlap.
        for key in ("R6", "R7"):
            isolated = choices[f"Parent of {key} in A"]
            assert isolated.currentText() == "Pending · no features"
            assert isolated.currentData() is None
            assert "manual" in isolated.itemText(isolated.findData("R3"))
        if cancel:
            return int(W.QDialog.DialogCode.Rejected)
        ambiguous.setCurrentIndex(ambiguous.findData("R2"))
        choices["Parent of R4 in A"].setCurrentIndex(0)
        manual = choices["Parent of R7 in A"]
        manual.setCurrentIndex(manual.findData("R3"))
        return int(W.QDialog.DialogCode.Accepted)

    monkeypatch.setattr(W.QDialog, "exec", check)
    viewer.explorer.assign_button.click()
    assert not model.draft.dirty
    cancel = False
    viewer.subregions_action.trigger()
    assert "2 ROIs still pending" in viewer.statusBar().currentMessage()
    assert model.parent_id == "R1"
    assert model.draft.current.rois[3].parent_id is None
    assert set(model.draft.current.pending_roi_parents) == {"R4", "R6"}
    assert model.draft.select_recording("B").current.rois[2].parent_id == "R2"
    model.undo()
    assert not model.draft.dirty
    model.redo()
    model.save()
    reopened = Project.open(path).draft
    assert reopened.current.rois[4].parent_id == "R1"
    assert reopened.current.rois[6].parent_id == "R3"
    assert reopened.select_recording("B").current.rois[2].parent_id == "R2"


def test_review_roi_parents_and_reopen_the_two_levels(
    viewer: Inspector, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # The workbook puts R4's box inside R1, but supplies no family links.
    from PySide6 import QtWidgets as W

    path = tmp_path / "families.xlsx"
    create_roi_workbook(path)
    view = viewer
    assert view.open_path(path)
    model = view.model
    assert model is not None
    model.select(roi_id="R4")
    original = model.roi
    assert original.parent_id is None
    assert "Review ROI parent" in view.explorer.parent_button.text()
    assert not model.available_readouts()
    with pytest.raises(ValueError, match="Review the ROI parent"):
        model.export_request()
    assert view.plot_style.selected_roi not in view.plot_style.readouts
    target: str | None = "R1"

    def choose(dialog: W.QDialog) -> int:
        choices = dialog.findChild(W.QComboBox)
        assert choices is not None
        assert choices.currentData() == model.parent_id
        assert choices.findData("R4") == -1
        assert "enclosing box" in choices.itemText(choices.findData("R1"))
        choices.setCurrentIndex(choices.findData(target) if target else 0)
        return int(W.QDialog.DialogCode.Accepted)

    monkeypatch.setattr(W.QDialog, "exec", choose)
    view.explorer.parent_button.click()
    assert model.roi == replace(original, parent_id="R1")
    assert model.available_readouts()
    items = view.explorer.roi_items
    assert items["R4"].parent() is items["R1"]
    target = "R2"
    view.parent_action.trigger()
    assert model.parent_id == "R2"
    target = None
    view.parent_action.trigger()
    assert model.roi == original
    model.undo()
    model.undo()
    assert model.parent_id == "R1"
    model.save(tmp_path / "reviewed")
    assert view.open_project(tmp_path / "reviewed")
    assert view.model is not None
    view.model.select(roi_id="R4")
    assert view.model.parent_id == "R1"
    # The 170 by 145 px box makes R5, R6 and R7 at most a quarter of
    # its area. R8 lacks a box, so the geometry cannot flag it.
    view.tabs.setCurrentWidget(view.results.features_page)
    assert view.results.roi_warning.isVisible()
    assert view.results.review_target.isVisible()
    assert view.results.review_target.count() == 3
    assert "families" in view.results.review_target.currentText()
    assert not view.parent_action.isEnabled()
    wait_until(lambda: not view.results.worker.busy)
    table = view.results.features.model
    assert {r.key.roi_id for r in table.rows} == {"R1", "R2", "R3", "R8"}
    view.results.level.setCurrentIndex(1)
    wait_until(lambda: not view.results.worker.busy)
    assert [(r.key.roi_id, r.parent) for r in table.rows] == [("R4", "R1")]
    assert view.results.roi_warning.isVisible()
    view.results.review_target.setCurrentIndex(2)
    view.results.review_roi.click()
    assert view.model.selection.roi_id == "R7"


def test_review_an_isolated_roi_from_saved_results(
    viewer: Inspector, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from PySide6 import QtWidgets as W

    from oscarkit import read_workbook
    from oscarkit.desktop.subregions import suggestions

    # Only B has an unlinked small ROI. R6 lies outside each larger box.
    path = tmp_path / "positions.xlsx"
    create_roi_workbook(path)
    rec = read_workbook(path, recording_id="A").recording
    draft = Draft.start(rec, additional_recordings=(replace(rec, recording_id="B"),))
    links = {"R4": "R1", "R5": "R1", "R7": "R3"}
    draft = draft.set_roi_parents({"A": {**links, "R6": "R2"}, "B": links})
    saved = Project.create(tmp_path / "parents", draft)
    assert viewer.open_project(saved.path)
    model = viewer.model
    assert model is not None
    model.select(recording_id="A")
    results = viewer.results
    viewer.tabs.setCurrentWidget(viewer.cohort)
    assert "Pending parent review" in viewer.cohort.note.text()
    top_level = viewer.cohort.recordings.item(1, 4)
    assert top_level is not None
    assert "R6" in top_level.toolTip()
    for page in (results.features_page, results.diagnostics_page):
        viewer.tabs.setCurrentWidget(page)
        wait_until(lambda: not results.worker.busy)
        assert results.review_roi.isVisible()
        assert results.review_target.isHidden()
        assert "R6 in B" in results.roi_warning.text()
    results.review_roi.click()
    assert viewer.tabs.currentIndex() == 0
    assert (model.selection.recording_id, model.selection.roi_id) == ("B", "R6")
    assert "check parent" in viewer.explorer.roi_items["R6"].text(0)
    assert "px²" in viewer.explorer.parent_button.toolTip()
    assert saved.path.name in model.export_request().label

    def exclude(dialog: W.QDialog) -> int:
        choices = dialog.findChild(W.QComboBox)
        assert choices is not None
        assert choices.currentText() == "Pending · no features"
        choices.setCurrentText("Exclude ROI · ambiguous parent")
        return int(W.QDialog.DialogCode.Accepted)

    monkeypatch.setattr(W.QDialog, "exec", exclude)
    viewer.explorer.parent_button.click()
    assert not model.roi.include
    assert model.roi.reason == "Ambiguous ROI parent."
    assert not model.draft.current.pending_roi_parents
    assert not any(r.child == "R6" for r in suggestions(model.draft)[0])
    model.undo()
    assert "R6" in model.draft.current.pending_roi_parents
    model.redo()
    model.save()
    viewer.tabs.setCurrentWidget(results.features_page)
    wait_until(lambda: not results.worker.busy)
    assert results.roi_warning.isHidden()
    assert results.review_roi.isHidden()
    state = Project.open(saved.path).draft.select_recording("B").current
    assert not state.pending_roi_parents
    assert not next(r for r in state.rois if r.roi_id == "R6").include


def test_feature_change_keeps_the_observation_and_recounts(
    viewer: Inspector, tmp_path: Path
) -> None:
    project = create_feature_project(tmp_path / "features")
    assert viewer.open_project(project.path)
    browser = viewer.results
    counts, features = browser.diagnostics, browser.features
    viewer.tabs.setCurrentWidget(browser.diagnostics_page)
    choice = browser.feature
    choice.setCurrentIndex(choice.findData("spread_p95_p5"))
    wait_until(lambda: not browser.worker.busy)
    assert "spread_p95_p5" in choice.toolTip()
    assert "Minimum" not in browser.message.text()
    assert not viewer.explorer.isVisible()
    assert not counts.qualified.isVisible()
    # W1/R2 is the one A window where fractional change divided by zero.
    assert counts.table.columnCount() == 7
    assert [c.value for c in counts.groups[0].counts] == [8, 0, 0, 1, 7, 4]
    counts.table.cellClicked.emit(0, 4)
    assert viewer.tabs.currentWidget() is browser.features_page
    model = features.model
    assert model.rowCount() == 1
    displayed = [
        i for i in range(4, model.columnCount()) if not features.table.isColumnHidden(i)
    ]
    assert tuple(model.headers[i] for i in displayed) == (
        "Raw mean (counts)",
        "Spread (1)",
        "Peak interval (s)",
        "Plateau interval (s)",
    )
    assert [model.index(0, j).data() for j in displayed] == ["0", "—", "—", "—"]
    assert "240 observed" in features.detail.toPlainText()
    assert "0 of 0 usable samples" in features.detail.toPlainText()
    assert "divisor is zero" in features.detail.toPlainText()
    key = model.rows[0].key
    features.show_trace.click()
    assert viewer.explorer.isVisible()
    assert viewer.result is not None
    assert viewer.result.observation.key == key
    assert "Raw mean (counts) · 0" in viewer.summary.toolTip()
    plots = viewer.plots["intensity"]
    # The raw trace includes the zero window. The corrected curve starts in B.
    assert plots.raw_line.getData()[0][0] == 0
    assert plots.corrected_line.getData()[0][0] == 240
    viewer.tabs.setCurrentWidget(browser.features_page)
    assert model.rowCount() == 1
    choice.setCurrentIndex(choice.findData("raw_mean"))
    assert not browser.worker.busy
    assert counts.groups[0].counts[4].value == 8
    # Inspect the raw value without silently changing the spread count.
    assert model.rowCount() == 1
    assert "Spread · A · Unavailable" in features.caption.text()
    features.all_rows.click()
    assert model.rowCount() == 12
    assert not features.all_rows.isEnabled()
    selected = features.table.currentIndex().row()
    assert model.rows[selected].key == key
    assert "Raw mean · Available" in features.detail.toPlainText()
    assert "divisor is zero" in features.detail.toPlainText()

    # The brief pulse has a zero spread, a positive range and one cycle.
    index = next(
        i
        for i, r in enumerate(model.rows)
        if (r.key.window_id, r.key.roi_id) == ("W2", "R4")
    )
    features.table.selectRow(index)
    choice.setCurrentIndex(choice.findData("spread_p95_p5"))
    assert model.index(index, model.column(Feature.SPREAD)).data() == "0"
    assert "Spread · Available" in features.detail.toPlainText()
    assert "Signal range (1) · 1.34454" in features.detail.toPlainText()
    choice.setCurrentIndex(choice.findData("peak_crossing_to_crossing_mean_s"))
    assert "need two adjacent cycles" in features.detail.toPlainText()
    viewer.tabs.setCurrentWidget(browser.diagnostics_page)
    assert counts.qualified.isVisible()
    assert counts.table.columnCount() == 8
    assert "Minimum" in browser.message.text()
    viewer.tabs.setCurrentWidget(viewer.cohort)
    assert viewer.explorer.isVisible()
    viewer.panel_action.trigger()
    viewer.tabs.setCurrentWidget(browser.features_page)
    features.show_trace.click()
    assert not viewer.explorer.isVisible()


def test_count_to_trace_and_back(viewer: Inspector, tmp_path: Path) -> None:
    from PySide6 import QtWidgets as W
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest

    project = create_segment_project(tmp_path / "segments")
    project.save(project.draft.exclude("W2", "R1", "Moved"))
    assert viewer.open_project(project.path)
    model = viewer.model
    assert model is not None
    browser = viewer.results
    diagnostics, features = browser.diagnostics, browser.features
    assert not browser.worker.busy
    assert not diagnostics.rows
    viewer.time_axis.setXRange(800, 900, padding=0)
    viewer.tabs.setCurrentWidget(browser.diagnostics_page)
    browser.feature.setCurrentIndex(1)
    wait_until(lambda: not browser.worker.busy)
    W.QApplication.processEvents()
    assert viewer.width() == 960
    assert viewer.tabs.currentWidget() is browser.diagnostics_page
    assert not viewer.inclusion_menu.isEnabled()
    assert "plateau_crossing_to_crossing_mean_s" in browser.feature.toolTip()
    assert diagnostics.both.isEnabled()
    assert not diagnostics.qualified.isEnabled()
    # Select the one available plateau mean in Rest, below the minimum.
    table = diagnostics.table
    cell = table.item(0, 5)
    assert cell is not None
    assert cell.text() == "1"
    QTest.mouseClick(
        table.viewport(),
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier,
        table.visualItemRect(cell).center(),
    )
    assert viewer.tabs.currentWidget() is browser.features_page
    assert features.model.rowCount() == 1
    assert (
        features.model.index(0, features.model.column(Feature.PLATEAU_INTERVAL)).data()
        == "120 *"
    )
    assert "Intervals · 1" in features.detail.toPlainText()
    assert "Below minimum" in features.detail.toPlainText()
    assert "546 s observed" in features.detail.toPlainText()
    assert "Reference spectrum" in features.detail.toPlainText()
    QTest.mouseClick(
        features.table.viewport(),
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.ControlModifier,
        features.table.visualRect(features.model.index(0, 0)).center(),
    )
    assert [r.row() for r in features.table.selectionModel().selectedRows()] == [0]
    features.show_trace.click()
    assert model.traces_visible
    assert viewer.width() == 960
    assert (model.selection.window_id, model.selection.roi_id) == ("W1", "R2")
    left, right = viewer.time_axis.viewRange()[0]
    assert left <= 60 < 660 <= right
    viewer.tabs.setCurrentWidget(browser.features_page)
    assert "Rest" in features.caption.text()
    assert features.table.currentIndex().row() == 0
    assert features.model.rowCount() == 1
    features.all_rows.click()
    assert features.model.rowCount() == 4
    features.table.selectRow(2)
    assert "Excluded · ROI in this window · Moved" in features.detail.toPlainText()
    viewer.tabs.setCurrentWidget(browser.diagnostics_page)
    diagnostics.both.click()
    assert [r.key.window_id for r in features.model.rows] == ["W1", "W2"]
    features.table.selectRow(1)
    features.show_trace.click()
    assert model.selection.window_id == "W2"
    viewer.tabs.setCurrentWidget(browser.features_page)
    assert features.table.currentIndex().row() == 1
    assert not model.draft.dirty

    # Only R2 contributes to both conditions. The other readout starts
    # with all four rows, but should still point to R2 in Wash.
    features.views.setCurrentIndex(1)
    prior = features.current()
    assert prior is not None
    # Return before the other readout's queued result can arrive. Even
    # this brief switch leaves the old count behind.
    browser.readout.setCurrentIndex(browser.readout.findData("intensity"))
    browser.readout.setCurrentIndex(browser.readout.findData("ratio"))
    assert features.model.rowCount() == 4
    assert features.current() == prior
    browser.counts.click()
    diagnostics.both.click()
    assert features.model.rowCount() == 2
    browser.readout.setCurrentIndex(browser.readout.findData("intensity"))
    wait_until(lambda: not browser.worker.busy)
    assert features.model.rowCount() == 4
    assert not features.all_rows.isEnabled()
    assert features.plot.currentIndex() == features.grid.index(1, 1)
    selected = features.current()
    assert selected is not None
    assert selected.key == replace(prior.key, readout="intensity")


def test_table_keys_leave_the_hidden_explorer_in_place(
    viewer: Inspector, manufactured_project: Project
) -> None:
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest

    assert viewer.open_project(manufactured_project.path)
    assert viewer.model is not None
    # The first recording has a second ROI and window. Neither should
    # be selected by a shortcut sent to a results table.
    initial = viewer.model.selection
    browser = viewer.results
    viewer.tabs.setCurrentWidget(browser.features_page)
    wait_until(lambda: not browser.worker.busy)
    ctrl = Qt.KeyboardModifier.ControlModifier
    QTest.keyClick(browser.features.table, Qt.Key.Key_Down, ctrl)
    viewer.tabs.setCurrentWidget(browser.diagnostics_page)
    QTest.keyClick(browser.diagnostics.table, Qt.Key.Key_Right, ctrl)
    viewer.tabs.setCurrentIndex(0)
    assert viewer.model.selection == initial


def test_settings_open_on_the_readout_being_inspected(
    viewer: Inspector, manufactured_project: Project
) -> None:
    # Ratio is first in the project. Both results tabs share the intensity
    # selection, but an explicit baseline shortcut names its own readout.
    assert viewer.open_project(manufactured_project.path)
    browser = viewer.results
    viewer.tabs.setCurrentWidget(browser.features_page)
    browser.readout.setCurrentIndex(browser.readout.findData("intensity"))
    wait_until(lambda: not browser.worker.busy)

    def check_page(name: str) -> None:
        dialog = viewer.settings_dialog
        assert dialog is not None
        try:
            assert dialog.tabs.tabText(dialog.tabs.currentIndex()) == name
        finally:
            dialog.reject()

    viewer.project_settings.click()
    check_page("intensity")
    viewer.tabs.setCurrentWidget(browser.diagnostics_page)
    viewer.settings_action.trigger()
    check_page("intensity")
    viewer.settings_menu.edit_baseline.emit("ratio")
    check_page("ratio")
    assert browser.readout.currentData() == "intensity"


def test_both_conditions_can_use_different_repeats_and_rois(
    viewer: Inspector, tmp_path: Path
) -> None:
    project = create_feature_project(tmp_path / "practice")
    assert viewer.open_project(project.path)
    browser = viewer.results
    viewer.tabs.setCurrentWidget(browser.features_page)
    wait_until(lambda: not browser.worker.busy)
    features = browser.features
    features.views.setCurrentIndex(1)

    # R1 has an interval at W1 and W2. R2 has one at W2 and W3.
    # Both qualify for A and B, but neither contributes at both switches.
    browser.counts.click()
    # R3 and R4 each contribute twice to A. Keep IDs separate from rows.
    table = browser.diagnostics.table
    table.cellClicked.emit(0, table.columnCount() - 1)
    assert "A · Distinct IDs · 4 ROIs · 6 rows" in features.caption.text()
    browser.counts.click()
    browser.diagnostics.both.click()
    matched = {("W1", "R1"), ("W2", "R1"), ("W2", "R2"), ("W3", "R2")}

    def keys() -> set[tuple[str, str]]:
        return {(r.key.window_id, r.key.roi_id) for r in features.model.rows}

    assert keys() == matched
    assert "Available in both · any repeat · 2 ROIs · 4 rows" in features.caption.text()
    assert features.grid.index(0, 2).data() == "Outside count"
    assert features.grid.index(1, 0).data() == "Outside count"

    # All four ROIs share a donor. R3 and R4 supply only A intervals.
    viewer.tabs.setCurrentWidget(viewer.cohort)
    field = viewer.cohort.unit_field
    field.setCurrentIndex(field.findData("donor"))
    viewer.tabs.setCurrentWidget(browser.diagnostics_page)
    table.cellClicked.emit(0, table.columnCount() - 1)
    assert "A · Distinct IDs · 1 donor ID · 6 rows" in features.caption.text()
    browser.counts.click()
    browser.diagnostics.both.click()
    assert keys() == matched | {("W1", "R3"), ("W3", "R3"), ("W1", "R4"), ("W3", "R4")}
    assert (
        "Available in both · any repeat · 1 donor ID · 8 rows"
        in features.caption.text()
    )
    features.all_rows.click()
    assert features.model.rowCount() == 12
    assert "Available in both" not in features.caption.text()


def test_sort_plot_and_inspect_the_same_observation(
    viewer: Inspector, tmp_path: Path
) -> None:
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtTest import QTest

    project = create_feature_project(tmp_path / "switches")
    assert viewer.open_project(project.path)
    browser = viewer.results
    viewer.tabs.setCurrentWidget(browser.features_page)
    wait_until(lambda: not browser.worker.busy)
    f = browser.features
    header = f.table.horizontalHeader()
    level = f.model.column(Feature.RAW_MEAN)
    # R3 in B is excluded. The zero divisor removes corrected values,
    # the flat trace has power but no peak, and the pulse has one cycle.
    assert f.model.counts == {
        Feature.RAW_MEAN: 11,
        Feature.RAW_MEDIAN: 11,
        Feature.SPREAD: 10,
        Feature.RANGE: 10,
        Feature.PEAK_INTERVAL: 8,
        Feature.PLATEAU_INTERVAL: 8,
        Feature.AMPLITUDE: 9,
        Feature.TROUGH: 9,
        Feature.OCCUPANCY: 9,
        Feature.FRACTION: 9,
        Feature.POWER: 10,
        Feature.PERIOD: 9,
        Feature.REFERENCE_PEAK: 8,
        Feature.REFERENCE_PLATEAU: 8,
    }
    # The zero mean and the interrupted window are the two extremes.
    # Sorting must put the excluded observation last in either direction.
    for direction, first in (
        (Qt.SortOrder.AscendingOrder, "0"),
        (Qt.SortOrder.DescendingOrder, f"{(120 * 3 + 119 * 10) / 239:.6g}"),
    ):
        x = header.sectionViewportPosition(level) + header.sectionSize(level) // 2
        QTest.mouseClick(
            header.viewport(),
            Qt.MouseButton.LeftButton,
            Qt.KeyboardModifier.NoModifier,
            QPoint(x, header.height() // 4),
        )
        assert f.sort.sortColumn() == level
        assert f.sort.sortOrder() == direction
        assert f.sort.index(0, level).data() == first
        assert f.sort.index(11, level).data() == "Excluded"
    f.choices[Feature.PLATEAU_INTERVAL].trigger()
    assert f.table.isColumnHidden(f.model.column(Feature.PLATEAU_INTERVAL))
    f.views.setCurrentIndex(1)
    grid = f.grid
    assert (grid.rowCount(), grid.columnCount()) == (4, 3)
    # First ROI slows from a 10 s to a 20 s sine. The return to A is flat.
    assert [grid.height_fraction(0, j) for j in range(2)] == pytest.approx([0, 1])
    assert grid.height_fraction(0, 2) is None
    # A repeated A surrounds an exclusion, so the endpoints stay separate.
    assert [grid.index(2, j).data() for j in range(3)] == ["20", "Excluded", "20"]
    assert grid.height_fraction(2, 1) is None
    QTest.mouseClick(
        f.plot.viewport(),
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier,
        f.plot.visualRect(grid.index(3, 1)).center(),
    )
    assert "need two adjacent cycles" in f.detail.toPlainText()
    f.show_trace.click()
    assert viewer.result is not None
    key = viewer.result.observation.key
    assert (key.window_id, key.roi_id) == ("W2", "R4")
    viewer.tabs.setCurrentWidget(browser.features_page)
    assert f.plot.currentIndex() == grid.index(3, 1)
    f.views.setCurrentIndex(0)
    assert f.sort.sortColumn() == level
    assert f.current() == f.model.rows[7]
    # The availability line opens the whole spread denominator.
    spread = f.model.column(Feature.SPREAD)
    x = header.sectionViewportPosition(spread) + header.sectionSize(spread) // 2
    QTest.mouseClick(
        header.viewport(),
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier,
        QPoint(x, 3 * header.height() // 4),
    )
    assert viewer.tabs.currentWidget() is browser.diagnostics_page
    assert browser.feature.currentData() == "spread_p95_p5"
    assert f.sort.sortColumn() == level
    browser.diagnostics.table.cellClicked.emit(0, 5)
    assert f.model.rowCount() == 7
    assert f.model.planned == 12
    f.views.setCurrentIndex(1)
    # The A count omits all B windows. Plotting must keep that slot empty.
    assert grid.columnCount() == 3
    assert grid.index(0, 1).data() == "Outside count"
    assert grid.height_fraction(0, 1) is None
    assert grid.height_fraction(0, 2) == 0
    f.all_rows.click()
    assert grid.height_fraction(0, 1) is not None
    assert not browser.worker.busy


def test_bundles_and_condition_points_keep_the_observation(
    viewer: Inspector, tmp_path: Path
) -> None:
    from PySide6 import QtWidgets as W
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest

    assert viewer.open_project(create_feature_project(tmp_path / "bundles").path)
    browser = viewer.results
    f = browser.features
    viewer.tabs.setCurrentWidget(browser.features_page)
    wait_until(lambda: not browser.worker.busy)
    original = f.model.rows
    # The two bounding minima make the B pulse largest in amplitude despite
    # its zero spread. No other pulse in this window can supply an interval.
    pulse = original[7]
    assert (pulse.key.window_id, pulse.key.roi_id) == ("W2", "R4")
    f.bundle.setCurrentText("Level and variation")
    assert {k for k, a in f.choices.items() if a.isChecked()} == {
        Feature.RAW_MEAN,
        Feature.RAW_MEDIAN,
        Feature.SPREAD,
        Feature.RANGE,
        Feature.AMPLITUDE,
    }
    amplitude = f.model.column(Feature.AMPLITUDE)
    f.table.sortByColumn(amplitude, Qt.SortOrder.DescendingOrder)
    f.table.setCurrentIndex(f.sort.index(0, amplitude))
    assert f.current() is pulse
    f.views.setCurrentIndex(2)
    W.QApplication.processEvents()
    plot = f.conditions
    first = plot.table.item(0, 0)
    assert first is not None
    assert "6/8 available" in first.text()
    assert "ROIs · 4" in first.text()
    a, b = plot.strips
    # Both A visits stay separate. Equal amplitudes in B share an x
    # coordinate, but the two observations remain selectable.
    assert len(a.points) == 6
    left, middle, right = b.points
    assert left[0].x() == pytest.approx(middle[0].x())
    assert left[0].y() != middle[0].y()
    assert right[0].x() > middle[0].x()
    assert right[1] is pulse
    for point, row in b.points:
        QTest.mouseClick(
            b,
            Qt.MouseButton.LeftButton,
            Qt.KeyboardModifier.NoModifier,
            point.toPoint(),
        )
        assert f.current() is row
    browser.feature.setCurrentIndex(
        browser.feature.findData(Feature.PEAK_INTERVAL.column)
    )
    assert f.current() is pulse
    assert "need two adjacent cycles" in f.detail.toPlainText()
    second = plot.table.item(1, 0)
    assert second is not None
    assert "2/4 available" in second.text()
    buttons = plot.table.cellWidget(1, 2).findChildren(W.QPushButton)
    assert [button.text() for button in buttons] == ["Unavailable · 1", "Excluded · 1"]
    # The excluded ROI has no coordinate. Select it explicitly and return
    # to the missing interval through the other menu.
    buttons[1].menu().actions()[0].trigger()
    assert f.current() is original[6]
    assert "Movement" in f.detail.toPlainText()
    buttons[0].menu().actions()[0].trigger()
    f.show_trace.click()
    assert viewer.result
    assert viewer.result.observation.key == pulse.key
    viewer.tabs.setCurrentWidget(browser.features_page)
    f.views.setCurrentIndex(0)
    assert f.current() is pulse
    assert f.bundle.currentIndex() == -1  # Inspect added a custom column.
    f.bundle.setCurrentText("Spectrum and timing")
    assert f.sort.sortColumn() == -1
    assert f.current() is pulse
    assert "Near edge" in f.detail.toPlainText()
    assert "H1" in f.model.index(0, f.model.column(Feature.REFERENCE_PEAK)).data()
    assert "Edge" in f.model.index(7, f.model.column(Feature.PERIOD)).data()
    assert browser.diagnostics.table.columnCount() == 7
    # A bundle change within a count keeps exactly the source rows.
    browser.counts.click()
    browser.diagnostics.table.cellClicked.emit(0, 5)
    selected = f.model.rows
    f.bundle.setCurrentText("Cycles and plateaus")
    assert f.model.rows is selected
    assert len(selected) == 6
    assert "Spectral period" in f.caption.text()
    assert "Occupancy bounds" in f.detail.toPlainText()
    f.choices[Feature.FRACTION].trigger()
    assert f.bundle.currentIndex() == -1
    f.views.setCurrentIndex(2)
    assert plot.rows is selected
    f.all_rows.click()
    assert plot.rows is original
    assert viewer.width() == 960
    assert not browser.worker.busy
    assert viewer.model
    assert not viewer.model.draft.dirty


def test_relationship_keeps_coincident_and_one_sided_observations(
    viewer: Inspector, tmp_path: Path
) -> None:
    from PySide6 import QtWidgets as W
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest

    assert viewer.open_project(create_feature_project(tmp_path / "pairs").path)
    browser = viewer.results
    f = browser.features
    viewer.tabs.setCurrentWidget(viewer.cohort)
    field = viewer.cohort.unit_field
    field.setCurrentIndex(field.findData("donor"))
    viewer.tabs.setCurrentWidget(browser.features_page)
    wait_until(lambda: not browser.worker.busy)
    rows = f.model.rows
    zero, pulse = rows[1], rows[7]
    f.table.sortByColumn(f.model.column(Feature.RAW_MEAN), Qt.SortOrder.DescendingOrder)
    f.views.setCurrentIndex(3)
    pair = f.relationship
    plot = pair.plot
    W.QApplication.processEvents()
    assert pair.axes == Axes(Feature.PERIOD, Feature.REFERENCE_PEAK)
    assert pair.controls.isVisible()
    assert not browser.feature.isVisible()
    # The two A visits and B share one donor. A single pulse in W2/R4
    # has a spectral peak and no adjacent crossings.
    assert "8/12" in pair.summary.text()
    assert "donor IDs with both · 1" in pair.summary.text()
    assert len(plot.points) == 9
    assert plot.groups[Group.X_ONLY] == (pulse,)
    assert plot.x_limits == plot.y_limits
    assert plot.x_limits
    assert plot.x_limits[0] == 0

    def choose(index: int) -> None:
        W.QApplication.processEvents()
        popup = W.QApplication.activePopupWidget()
        assert isinstance(popup, W.QMenu)
        action = popup.actions()[index]
        popup.close()
        action.trigger()

    # Two identical B sine waves share a position with A observations.
    pos = next(pos for pos, row in plot.points if row is rows[5])
    hits = plot._hits(pos)
    assert rows[4] in hits
    assert rows[5] in hits
    QTest.mouseClick(plot, Qt.MouseButton.LeftButton, pos=pos.toPoint())
    choose(hits.index(rows[5]))
    assert f.current() is rows[5]
    pair.buttons[Group.EXCLUDED].click()
    choose(0)
    assert f.current() is rows[6]
    assert "Movement" in f.detail.toPlainText()
    pair.x_axis.setCurrentIndex(pair.x_axis.findData(Feature.AMPLITUDE.column))
    pair.y_axis.setCurrentIndex(pair.y_axis.findData(Feature.PEAK_INTERVAL.column))
    W.QApplication.processEvents()
    # The single pulse has the greatest amplitude. It belongs below the
    # plot at the far right. Swapping axes puts it at the top of Y only.
    pos = next(pos for pos, row in plot.points if row is pulse)
    assert all(
        pos.x() > p.x() and pos.y() > p.y() for p, r in plot.points if r is not pulse
    )
    QTest.mouseClick(plot, Qt.MouseButton.LeftButton, pos=pos.toPoint())
    assert f.current() is pulse
    assert "need two adjacent cycles" in f.detail.toPlainText()
    assert "1.34454" in f.detail.toPlainText()
    pair.x_axis.setCurrentIndex(pair.y_axis.currentIndex())
    W.QApplication.processEvents()
    assert pair.axes == Axes(Feature.PEAK_INTERVAL, Feature.AMPLITUDE)
    assert plot.groups[Group.Y_ONLY] == (pulse,)
    pos = next(pos for pos, row in plot.points if row is pulse)
    assert all(
        pos.x() > p.x() and pos.y() < p.y() for p, r in plot.points if r is not pulse
    )
    f.show_trace.click()
    assert viewer.result
    assert viewer.result.observation.key == pulse.key
    viewer.tabs.setCurrentWidget(browser.features_page)
    assert f.current() is pulse
    assert f.bundle.currentText() == "Overview"
    # B has one missing crossing interval. Replot that row without losing
    # the count or the full amplitude scale, then restore the original rows.
    limits = plot.y_limits
    next(
        b for b in pair.controls.findChildren(W.QPushButton) if b.text() == "X counts"
    ).click()
    assert viewer.tabs.currentWidget() is browser.diagnostics_page
    assert browser.feature.isVisible()
    assert not pair.controls.isVisible()
    browser.diagnostics.table.cellClicked.emit(1, 4)
    assert pair.rows == (pulse,)
    assert plot.y_limits == limits
    assert not plot.both
    assert "Peak interval · B · Unavailable" in f.caption.text()
    f.all_rows.click()
    assert pair.rows is rows
    pair.picker.activated.emit(1)
    assert f.current() is zero
    assert "Y · Peak amplitude · Unavailable" in f.detail.toPlainText()
    # Opening counts explicitly focuses Y, adding it to Values. The
    # axes and observation survive the switch through Diagnostics.
    next(
        b for b in pair.controls.findChildren(W.QPushButton) if b.text() == "Y counts"
    ).click()
    assert browser.feature.currentData() == Feature.AMPLITUDE.column
    viewer.tabs.setCurrentWidget(browser.features_page)
    assert pair.axes == Axes(Feature.PEAK_INTERVAL, Feature.AMPLITUDE)
    f.views.setCurrentIndex(0)
    assert f.choices[Feature.AMPLITUDE].isChecked()
    assert f.bundle.currentIndex() == -1
    assert f.current() is zero
    assert "X ·" not in f.detail.toPlainText()
    assert viewer.width() == 960
    assert viewer.model
    assert not viewer.model.draft.dirty


def test_spectral_labels_distinguish_match_no_match_and_no_test(
    viewer: Inspector, tmp_path: Path
) -> None:
    # The spectrum guide's example has a 16 s pattern with a stronger
    # 8 s component. Filtering the detectors between these frequencies
    # leaves the spectral period at 8 s and the crossing interval near 16 s.
    from oscarkit.desktop.feature_table import value_text

    t = np.arange(256) * 0.5
    y = 2 * np.sin(2 * np.pi * t / 16) + 3 * np.cos(2 * np.pi * t / 8)
    recording = Recording.from_arrays(
        t,
        {"ratio": {"R1": y}},
        recording_id="double",
        units={"ratio": "ratio"},
        sampling_interval_s=0.5,
    )
    browser = viewer.results
    f = browser.features

    def read(name: str, signal: Recording, settings: ReadoutSettings) -> ResultRow:
        project = Project.create(tmp_path / name, Draft.start(signal, settings))
        assert viewer.open_project(project.path)
        viewer.tabs.setCurrentWidget(browser.features_page)
        wait_until(lambda: not browser.worker.busy)
        f.bundle.setCurrentText("Spectrum and timing")
        row = f.current()
        assert row
        return row

    settings = ReadoutSettings(
        detector_input=DetectorInputSettings(lowpass_cutoff_hz=0.08)
    )
    matched = read("both", recording, settings)
    assert matched.value(Feature.PERIOD) == 8
    assert matched.value(Feature.POWER) == pytest.approx((2**2 + 3**2) / 2)
    assert f.model.headers[f.model.column(Feature.POWER)] == "Total power (ratio²)"
    assert "Fixed cutoff" in f.detail.toPlainText()
    assert "127.5 s native span" in f.detail.toPlainText()
    f.views.setCurrentIndex(3)
    pair = f.relationship
    assert pair.plot.groups[Group.HIGHER] == (matched,)
    assert "H2" in f.detail.toPlainText()
    pair.y_axis.setCurrentIndex(pair.y_axis.findData(Feature.PEAK_INTERVAL.column))
    assert pair.plot.groups[Group.BOTH] == (matched,)
    assert not pair.buttons[Group.HIGHER].isVisible()
    assert "pool segments" in pair.note.text()
    assert "Reference segment only · Peak · H2" in f.detail.toPlainText()
    assert "H2" not in pair.picker.currentText()
    pair.x_axis.setCurrentIndex(pair.x_axis.findData(Feature.REFERENCE_PLATEAU.column))
    assert "H2" not in pair.picker.currentText()
    pair.x_axis.setCurrentIndex(pair.x_axis.findData(Feature.PLATEAU_INTERVAL.column))
    assert "Plateau interval · Complete cycles" in f.detail.toPlainText()
    assert "Peak interval · Complete cycles" in f.detail.toPlainText()
    unmatched = read(
        "one", recording, replace(settings, agreement=AgreementSettings(harmonics=(1,)))
    )
    for interval in (Feature.REFERENCE_PEAK, Feature.REFERENCE_PLATEAU):
        assert value_text(matched, interval).endswith("H2")
        assert value_text(unmatched, interval).endswith("No match")
        assert matched.value(interval) == unmatched.value(interval)
    f.views.setCurrentIndex(3)
    assert pair.axes == Axes()
    assert pair.plot.groups[Group.UNMATCHED] == (unmatched,)
    assert pair.plot.both == (unmatched,)
    guided = read(
        "guided",
        recording,
        ReadoutSettings(detector_input=DetectorInputSettings(spectrum_guided=True)),
    )
    f.views.setCurrentIndex(3)
    assert pair.plot.both == (guided,)
    assert "shares evidence" in pair.note.text()

    # Nine points give 2 s crossing intervals and no spectrum to guide a filter.
    short = Recording.from_arrays(
        list(range(9)), {"ratio": {"R1": [2, 3] * 4 + [2]}}, recording_id="short"
    )
    row = read(
        "short",
        short,
        ReadoutSettings(detector_input=DetectorInputSettings(spectrum_guided=True)),
    )
    assert value_text(row, Feature.REFERENCE_PEAK) == "2"
    assert "No smoothing applied" in f.detail.toPlainText()
    f.views.setCurrentIndex(3)
    assert pair.plot.groups[Group.Y_ONLY] == (row,)
    assert "shares evidence" not in pair.note.text()


def test_preview_undo_save_and_reopen(viewer: Inspector, tmp_path: Path) -> None:
    project = create_segment_project(tmp_path / "segments")
    assert viewer.open_project(project.path)
    browser = viewer.results
    viewer.tabs.setCurrentWidget(browser.features_page)
    wait_until(lambda: not browser.worker.busy)
    model = viewer.model
    assert model is not None
    settings = model.draft.settings_file
    previous = browser.message.text()
    model.preview_settings(
        replace(settings, support=replace(settings.support, minimum_intervals=4))
    )
    assert not browser.features.isVisible()
    assert "preview" in browser.message.text()
    model.preview_settings(None)
    assert browser.features.isVisible()
    assert browser.message.text() == previous
    # Edit the last observation. Only its location should survive a save.
    features = browser.features
    features.table.selectRow(3)
    prior = features.current()
    assert prior is not None
    assert not prior.scopes
    assert (prior.key.window_id, prior.key.roi_id) == ("W2", "R2")
    model.apply(lambda d: d.exclude("W2", "R2", "Focus"))
    assert not browser.features.isVisible()
    assert "Unsaved" in browser.message.text()
    model.undo()
    assert browser.features.isVisible()
    assert features.current() == prior
    model.redo()
    model.save()
    wait_until(lambda: not browser.worker.busy)
    assert browser.message.text() != previous
    selected = features.current()
    assert selected is not None
    assert selected.key == prior.key
    assert selected.scopes == (("window_roi", "Focus"),)
    assert "Excluded" in features.detail.toPlainText()
    assert viewer.open_project(project.path)
    assert not browser.features.model.rows
    assert not browser.diagnostics.rows
    assert not browser.worker.busy
    viewer.tabs.setCurrentWidget(browser.features_page)
    wait_until(lambda: not browser.worker.busy)
    assert features.current() == features.model.rows[0]


def test_switch_scope_during_measurement(
    viewer: Inspector, manufactured_project: Project, monkeypatch: pytest.MonkeyPatch
) -> None:
    started, release = Event(), Event()
    calls: list[Scope] = []
    main = get_ident()

    def delayed(draft: Draft, scope: Scope) -> Iterator[ResultRow]:
        assert get_ident() != main
        calls.append(scope)
        if len(calls) == 1:
            started.set()
            assert release.wait(10)
            raise RuntimeError("First request finished late")
        yield from observations(draft, scope)

    monkeypatch.setattr("oscarkit.desktop.results_jobs.observations", delayed)
    assert viewer.open_project(manufactured_project.path)
    browser = viewer.results
    viewer.tabs.setCurrentWidget(viewer.cohort)
    field = viewer.cohort.unit_field
    field.setCurrentIndex(field.findData("animal"))
    viewer.tabs.setCurrentWidget(browser.diagnostics_page)
    try:
        wait_until(started.is_set)
        browser.readout.setCurrentIndex(1)
        browser.level.setCurrentIndex(1)
        assert not browser.diagnostics.isVisible()
        viewer.tabs.setCurrentWidget(browser.features_page)
    finally:
        release.set()
    wait_until(lambda: not browser.worker.busy)
    assert len(calls) == 2
    assert browser.features.isVisible()
    assert browser.features.model.field == "animal"
    rows = browser.features.model.rows
    assert len(rows) == 6
    assert {r.key.readout for r in rows} == {"intensity"}
    assert all(r.parent for r in rows)
    browser.feature.setCurrentIndex(1)
    viewer.tabs.setCurrentWidget(browser.diagnostics_page)
    assert browser.diagnostics.rows is rows
    assert not browser.worker.busy
    assert len(calls) == 2
    viewer.tabs.setCurrentWidget(browser.features_page)
    browser.features.table.selectRow(5)
    browser.features.show_trace.click()
    assert viewer.model is not None
    selection = viewer.model.selection
    assert (selection.recording_id, selection.window_id, selection.roi_id) == (
        "east",
        "w2",
        "R5",
    )
