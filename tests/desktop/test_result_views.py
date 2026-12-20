"""Exercise saved results through real tab, table and background job signals."""

from __future__ import annotations

import os
from collections.abc import Callable, Iterator
from dataclasses import replace
from pathlib import Path
from threading import Event, get_ident
from time import monotonic
from typing import TYPE_CHECKING

import pytest
from tests.desktop.traces import create_segment_project

from oscarkit import Draft, Project
from oscarkit.desktop.results_model import ResultRow, Scope, observations

if TYPE_CHECKING:
    from oscarkit.desktop import Inspector


@pytest.fixture
def viewer(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Iterator[Inspector]:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W
    from PySide6.QtCore import QSettings

    from oscarkit.desktop import Inspector, display
    from oscarkit.desktop.model import SynchronousCompute

    app = W.QApplication.instance() or W.QApplication([])
    monkeypatch.setattr(
        display,
        "_store",
        lambda: QSettings(str(tmp_path / "local.ini"), QSettings.Format.IniFormat),
    )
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
    browser.detector.setCurrentIndex(1)
    wait_until(lambda: not browser.worker.busy)
    W.QApplication.processEvents()
    assert viewer.width() == 960
    assert viewer.tabs.currentWidget() is browser.diagnostics_page
    assert not viewer.inclusion_menu.isEnabled()
    assert "plateau_crossing_to_crossing_mean_s" in browser.detector.toolTip()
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
    assert features.model.index(0, 4).data() == "120"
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
    model.apply(lambda d: d.exclude("W1", "R1", "Focus"))
    assert not browser.features.isVisible()
    assert "Unsaved" in browser.message.text()
    model.undo()
    assert browser.features.isVisible()
    prior = browser.features.model.rows[0]
    assert not prior.scopes
    model.redo()
    model.save()
    wait_until(lambda: not browser.worker.busy)
    assert browser.message.text() != previous
    assert browser.features.model.rows[0].scopes == (("window_roi", "Focus"),)
    assert viewer.open_project(project.path)
    assert not browser.features.model.rows
    assert not browser.diagnostics.rows
    assert not browser.worker.busy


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
    browser.detector.setCurrentIndex(1)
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
