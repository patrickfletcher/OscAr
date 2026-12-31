"""Exercise the inspector's mapping dialogs and saved curation controls."""

import os
from dataclasses import replace
from pathlib import Path
from typing import TYPE_CHECKING
from zipfile import ZipFile

import numpy as np
import pytest
from tests.desktop.traces import create_marked_workbook

from oscarkit import Project, create_example, load_settings
from oscarkit.io import ColumnMapping, load_column_mapping

if TYPE_CHECKING:
    from PySide6.QtWidgets import QDialog


def test_inspector_asks_for_an_undeclared_sampling_interval(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Steps of 2 s and 4 s have no most common step, so the file needs one.
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.model import SynchronousCompute

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    W.QApplication.instance() or W.QApplication([])
    path = tmp_path / "irregular.csv"
    path.write_text("time,ratio\n10,3\n12,4\n16,8\n", encoding="utf8")
    mapping = ColumnMapping(
        header=True, time_column="time", time_unit="s", channels={"ratio": {"R1": 2}}
    )
    from oscarkit.desktop.sources import SamplingIntervalDialog

    def answer(dialog: SamplingIntervalDialog) -> int:
        assert not dialog.estimated.isEnabled()
        assert dialog.manual.isChecked()
        dialog.seconds.setText("2.500000123")
        dialog.accept()
        return dialog.result()

    monkeypatch.setattr(SamplingIntervalDialog, "exec", answer)
    view = Inspector(SynchronousCompute())
    try:
        assert view.open_path(path, mapping)
        assert view.recording is not None
        assert view.recording.timebase.declared_interval_s == 2.500000123
        assert "2.500000123 s" in view.interval_button.text()
    finally:
        view.close()


def test_open_dialogs_keep_headerless_first_sample_and_resolve_time_only_rows(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    import openpyxl  # type: ignore[import-untyped]
    from PySide6 import QtWidgets as W
    from PySide6.QtCore import QTimer

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.model import SynchronousCompute

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    app = W.QApplication.instance() or W.QApplication([])
    folder = create_example(tmp_path / "example")
    view = Inspector(SynchronousCompute())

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

    def retry_columns() -> None:
        dialog = W.QApplication.activeModalWidget()
        assert isinstance(dialog, W.QDialog)
        labels = " ".join(label.text() for label in dialog.findChildren(W.QLabel))
        retried.append(
            (
                "My recording .xlsx" in labels and "Sheet" in labels,
                "No table matched" in labels,
            )
        )
        # Correct the header choice without re-entering the time unit.
        dialog.findChildren(W.QCheckBox)[0].setChecked(True)
        dialog.accept()

    retried: list[tuple[bool, bool]] = []

    try:
        QTimer.singleShot(0, accept_roles)
        assert view.open_path(folder / "recording.xlsx")
        labeled = view.recording
        assert labeled is not None
        assert [m.time_s for m in labeled.marks] == [195.0]
        book = openpyxl.Workbook()
        book.active.append([0.25, 4])
        book.active.append([0.5, 6])
        book.save(folder / "unnamed.xlsx")
        book.close()
        QTimer.singleShot(0, map_columns)
        assert view.open_path(folder / "unnamed.xlsx")
        headerless = view.result
        assert headerless is not None
        assert headerless.observation.time_s.tolist() == [15.0, 30.0]
        assert headerless.observation.values.tolist() == [4, 6]
        # Choose a different file from the File menu. The first attempt
        # omits the header, which is text rather than a sample time.
        path = folder / "My recording .xlsx"
        book = openpyxl.Workbook()
        book.active.append(["Clock", "Value"])
        book.active.append([1, 7])
        book.active.append([2, 9])
        book.save(path)
        book.close()
        monkeypatch.setattr(
            W.QFileDialog, "getOpenFileName", lambda *_: (str(path), "")
        )
        # Qt 6.8 ties the Python menu wrapper to its action's lifetime.
        file_action = view.menuBar().actions()[0]
        file_menu = file_action.menu()
        assert isinstance(file_menu, W.QMenu)
        assert view.open_action in file_menu.actions()

        def first_attempt() -> None:
            map_columns()
            QTimer.singleShot(0, retry_columns)

        QTimer.singleShot(0, first_attempt)
        view.open_action.trigger()
        assert retried == [(True, True)]
        assert view.result is not None
        assert view.result.observation.time_s.tolist() == [60, 120]
        assert view.result.observation.values.tolist() == [7, 9]
        # The stem ends in a space. Only the project folder ID loses it.
        assert view.draft is not None
        saved = Project.create(tmp_path / "copy", view.draft)
        reopened = Project.open(saved.path).draft.recording
        assert reopened.recording_id == "My recording"
        assert reopened.source.filename == path.name
        # A truncated workbook must leave the previous result in place.
        warnings: list[str] = []
        monkeypatch.setattr(
            W.QMessageBox,
            "warning",
            lambda _parent, _title, message: warnings.append(message),
        )
        broken = folder / "broken.xlsx"
        broken.write_bytes(b"PK")
        assert not view.open_path(broken)
        assert "broken.xlsx" in warnings[0]
        with ZipFile(broken, "w") as archive:
            archive.writestr("[Content_Types].xml", b"<Types>")
        assert not view.open_path(broken)
        assert "broken.xlsx" in warnings[1]
        assert view.result.observation.values.tolist() == [7, 9]
        app.processEvents()
    finally:
        view.close()


def test_marked_workbook_moves_a_shared_edge_in_one_edit(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # The worksheet has a mark at 90 s beside a real sample, a missing
    # sample at 150 s and a mark between two sample times at 213 s.
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.model import SynchronousCompute

    W.QApplication.instance() or W.QApplication([])
    path = tmp_path / "rows .xlsx"
    create_marked_workbook(path)
    view = Inspector(SynchronousCompute())

    def assign(dialog: W.QDialog) -> int:
        table = dialog.findChild(W.QTableWidget)
        assert table is not None
        for i, row in enumerate(("17", "28", "39")):
            item = table.item(i, 0)
            assert item is not None
            assert item.text() == row
        default = next(
            b
            for b in dialog.findChildren(W.QComboBox)
            if b.accessibleName() == "Default for listed rows"
        )
        first, missed = table.cellWidget(0, 3), table.cellWidget(1, 3)
        assert isinstance(first, W.QComboBox)
        assert isinstance(missed, W.QComboBox)
        missed.setCurrentText("Sample")
        default.setCurrentText("Sample")
        assert first.currentText() == "Default (Sample)"
        default.setCurrentText("Protocol mark")
        assert first.currentText() == "Default (Protocol mark)"
        assert missed.currentText() == "Sample"
        return int(W.QDialog.DialogCode.Accepted)

    try:
        monkeypatch.setattr(W.QDialog, "exec", assign)
        assert view.open_path(path)
        assert view.model is not None
        assert [(w.start_s, w.end_s) for w in view.model.draft.windows] == [
            (0, 84),
            (90, 213),
            (213, 360),
        ]
        assert not view.model.draft.dirty
        assert not view.add_window_button.isEnabled()
        view.model.select(window_id="W2")
        # W2 ends at the off-sample mark. Taking the first sample from
        # W3 must leave the very next sample (222 s) to W3.
        view._preview_bounds(90, 216)
        assert view.model.window.end_s == 213
        assert view.model.measurement("W3", "R1", "ratio") is None
        assert "W2, W3" in view.summary.text()
        guides = view.plots["ratio"].guides
        assert guides.regions[2][0].getRegion() == (222, 360)
        view._preview_bounds(90, 210)
        assert guides.regions[2][0].getRegion() == (213, 360)
        assert view.model.measurement("W3", "R1", "ratio") is not None
        view._preview_bounds(90, 216)
        view._finish_drag()
        assert view.model.window.end_s == 216
        assert view.model.draft.windows[2].start_s == 222
        assert view.model.window.allow_mark_crossing
        assert not view.add_window_button.isEnabled()
        view.undo_action.trigger()
        assert not view.model.draft.dirty
        assert view.model.window.end_s == 213
        assert view.model.draft.windows[2].start_s == 213
        view.redo_action.trigger()
        view.model.select(window_id="W3")
        assert view.model.window.start_s == 222
        assert view.result is not None
        assert view.result.observation.time_s[0] == 222
        # Moving the other edge left uses W2's actual predecessor sample.
        view._step_bound(0, -1)
        assert view.model.window.start_s == 216
        assert view.model.draft.windows[1].end_s == 210
        view.model.undo()
        view.bounds.entered.emit(90, 360)
        assert "Keep at least one sample in W2" in view.bound_error.text()
        assert view.model.window.start_s == 222
        view.model.select(window_id="W2")
        folder = tmp_path / "project"
        view.model.save(folder)
        saved = Project.open(folder).draft
        rec = saved.recording
        assert rec.source.selection.row_roles == ((28, "sample"),)
        assert [(m.source_row, m.time_s) for m in rec.marks] == [(17, 90), (39, 213)]
        assert rec.timebase.time_s.tolist() == list(range(0, 361, 6))
        assert rec.source.sample_rows[15] == 18
        assert np.isnan(rec.channel_values("ratio", "R1")[25])
        window = saved.windows[1]
        assert saved.windows[2].start_s == 222
        assert window.allow_mark_crossing
        assert window.notes == ""
        obs = saved.observation(window.window_id, "R1", "ratio")
        assert obs.time_s.tolist() == list(range(90, 217, 6))
    finally:
        while (
            view.model is not None
            and view.model.draft.dirty
            and view.model.draft.can_undo
        ):
            view.model.undo()
        view.close()


def _toggle(dialog: "QDialog", why: str) -> int:
    from PySide6 import QtWidgets as W

    include = dialog.findChild(W.QCheckBox)
    reason = dialog.findChild(W.QLineEdit)
    assert include is not None
    assert reason is not None
    include.toggle()
    if not include.isChecked():
        reason.setText(why)
    dialog.accept()
    return dialog.result()


def test_save_close_reopen_and_reimport_through_inspector(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    import openpyxl
    from PySide6 import QtWidgets as W
    from PySide6.QtCore import QTimer

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.model import SynchronousCompute

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    app = W.QApplication.instance() or W.QApplication([])
    folder = create_example(tmp_path / "example")
    source = folder / "recording.xlsx"
    project_path = tmp_path / "practice"
    view = Inspector(SynchronousCompute())

    def check_excluded() -> None:
        assert view.result is None
        assert "Movement." in view.summary.text()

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

    def exclude() -> None:
        _toggle(dialog(), "Movement.")

    def accept_reimport_rows() -> None:
        QTimer.singleShot(0, lambda: dialog().accept())
        dialog().accept()

    reopened = Inspector(SynchronousCompute())
    try:
        assert view.open_path(
            source,
            load_column_mapping(folder / "mapping.toml"),
            load_settings(folder / "settings.toml"),
        )
        view.show()
        app.processEvents()
        # The workbook uses minutes. Choose seconds for these source bounds.
        for action in view.view_menu._units.actions():
            if action.data() == "s":
                action.trigger()
        assert view.explorer.windows.count() == 2
        view.explorer.windows.setCurrentRow(1)
        second = view.result
        assert second is not None
        view.explorer.windows.setCurrentRow(0)
        for field, value in zip(view.bounds.fields, ("30", "165"), strict=True):
            field.setText(value)
            field.editingFinished.emit()
        first = view.result
        assert first is not None
        assert first.observation.sample_offset == 1
        assert first.observation.time_s.tolist() == list(range(30, 166, 15))
        assert any(e.sample == 4 and e.time_s == 75 for e in first.peak.events)

        view.explorer.rois.setCurrentItem(view.explorer.roi_items["R2"])
        QTimer.singleShot(0, exclude)
        view.inclusion_menu.choices["window_roi"].trigger()
        check_excluded()
        item = view.explorer.roi_items["R2"]
        assert "excluded in W1" in item.text(0)
        assert "Movement." in item.toolTip(0)
        view.explorer.windows.setCurrentRow(1)
        assert "excluded" not in item.text(0)
        assert "Movement." not in item.toolTip(0)
        view.explorer.windows.setCurrentRow(0)
        check_excluded()
        view.undo_action.trigger()
        assert "excluded" not in item.text(0)
        assert view.result is not None
        assert view.result.peak.status == "below_minimum_range"
        view.redo_action.trigger()
        check_excluded()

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
        from tests.desktop.saving import confirm_save

        confirm_save()
        view.save_action.trigger()
        assert project_path.is_dir()
        view.time_axis.setXRange(20, 180, padding=0)
        assert view.close()
        monkeypatch.setattr(
            W.QFileDialog, "getExistingDirectory", lambda *_: str(project_path)
        )
        reopened.choose_project()
        assert reopened.explorer.rois.currentItem() is reopened.explorer.roi_items["R2"]
        assert reopened.explorer.windows.currentItem().text().startswith("W1")
        np.testing.assert_allclose(reopened.time_axis.viewRange()[0], (20, 180))
        assert "Movement." in reopened.summary.text()
        reopened.explorer.rois.setCurrentItem(reopened.explorer.roi_items["R1"])
        assert reopened.result == first
        reopened.explorer.windows.setCurrentRow(1)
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
        reopened.explorer.rois.setCurrentItem(reopened.explorer.roi_items["R2"])
        reopened.explorer.windows.setCurrentRow(0)
        assert "Movement." in reopened.summary.text()
        confirm_save()
        reopened.save_action.trigger()
        saved = Project.open(project_path).draft
        assert saved.recording.columns[0].roi_id == "R2"
        assert saved.exclusion_reason("W1", "R2") == "Movement."
        assert errors == []
    finally:
        monkeypatch.setattr(
            W.QMessageBox, "question", lambda *_: W.QMessageBox.StandardButton.Discard
        )
        view.close()
        reopened.close()


def test_restore_saved_exclusions_one_scope_at_a_time(
    manufactured_project: Project, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    # Movement affects R2 in w2. A later window exclusion must leave that
    # decision intact, even when both decisions are restored from disk.
    import csv

    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W

    from oscarkit import WindowRoi
    from oscarkit.desktop import Inspector
    from oscarkit.desktop.model import SynchronousCompute

    W.QApplication.instance() or W.QApplication([])
    view = Inspector(SynchronousCompute())
    answers = iter(["Moved.", "Bad solution.", "", ""])
    monkeypatch.setattr(
        W.QDialog, "exec", lambda dialog: _toggle(dialog, next(answers))
    )
    choose = view.inclusion_menu.choices
    monkeypatch.setattr(
        W.QMessageBox, "question", lambda *_: W.QMessageBox.StandardButton.Discard
    )
    try:
        assert view.open_project(manufactured_project.path)
        model = view.model
        assert model is not None
        model.select(recording_id="north", window_id="w2", roi_id="R2")
        local = WindowRoi("w2", "R2", include=True, notes="Check motion.")
        model.apply(lambda d: d.set_window_roi(local))
        choose["window_roi"].trigger()
        assert "Excluded" in choose["window_roi"].text()
        assert model.draft.exclusion_reason("w2", "R2") == "Moved."
        assert model.draft.exclusion_reason("w1", "R2") is None
        assert model.draft.exclusion_reason("w2", "R1") is None
        choose["window"].trigger()
        assert "Excluded" in choose["window"].text()
        assert model.draft.exclusion_reason("w2", "R1") == "Bad solution."
        model.save()

        assert view.open_project(manufactured_project.path)
        model = view.model
        assert model is not None
        assert not model.draft.can_undo
        model.select(recording_id="north", window_id="w2", roi_id="R2")
        assert "Excluded" in choose["window"].text()
        choose["window"].trigger()
        assert "Included" in choose["window"].text()
        assert "Excluded" in choose["window_roi"].text()
        assert "Moved." in view.summary.text()
        assert "Bad solution." not in view.summary.text()
        model.save()
        with (model.export(tmp_path / "results") / "features.csv").open(
            encoding="utf8"
        ) as stream:
            excluded = [
                (r["window_id"], r["roi_id"], r["readout_key"], r["exclusion_reason"])
                for r in csv.DictReader(stream)
                if r["recording_id"] == "north" and r["status"] == "excluded"
            ]
        assert sorted(excluded) == [
            ("w2", "R2", key, "Moved.") for key in ("intensity", "ratio")
        ]
        choose["window_roi"].trigger()
        assert "Included" in choose["window_roi"].text()
        assert view.result is not None
        model.save()
        saved = Project.open(manufactured_project.path).draft.select_recording("north")
        assert saved.current.window_rois == (local,)
        assert saved.exclusion_reason("w2", "R2") is None
    finally:
        view.close()


def test_condition_suggestions_and_trim_preserve_excluded_window(
    manufactured_project: Project, monkeypatch: pytest.MonkeyPatch
) -> None:
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.model import SynchronousCompute

    app = W.QApplication.instance() or W.QApplication([])
    assert isinstance(app, W.QApplication)
    view = Inspector(SynchronousCompute())
    monkeypatch.setattr(
        W.QMessageBox, "question", lambda *_: W.QMessageBox.StandardButton.Discard
    )
    try:
        assert view.open_project(manufactured_project.path)
        model = view.model
        assert model is not None
        model.select(recording_id="west", window_id="w1")
        view.show()
        app.processEvents()
        original = model.window
        assert not original.include
        view.condition_action.trigger()
        QTest.keyClicks(view.condition, "a")
        popup = app.activePopupWidget()
        assert isinstance(popup, W.QListView)
        QTest.keyClick(popup, Qt.Key.Key_Down)
        QTest.keyClick(popup, Qt.Key.Key_Escape)
        assert view.condition.text() == "a"
        assert model.window == original
        # Tab into the next control keeps the prefix even with a highlighted
        # row. A subsequent edit must not discard it or change the target.
        view.condition.setFocus()
        view.condition.selectAll()
        QTest.keyClicks(view.condition, "a")
        QTest.keyClick(popup, Qt.Key.Key_Down)
        QTest.keyClick(popup, Qt.Key.Key_Tab)
        assert model.window == replace(original, condition="a")
        view.undo_action.trigger()
        assert model.window == original
        view.condition_action.trigger()
        QTest.keyClicks(view.condition, "a")
        QTest.keyClick(popup, Qt.Key.Key_Down)
        QTest.keyClick(popup, Qt.Key.Key_Return)
        assert model.window == replace(original, condition="A")
        # Both exposures now have condition A. w1 stays excluded, w2 included.
        view.tabs.setCurrentIndex(1)
        sequence = view.cohort.recordings.item(3, 1)
        assert sequence is not None
        assert sequence.text() == "A (excluded) → A"
        assert model.windows == ("w1", "w2")
        view.tabs.setCurrentIndex(0)
        view.undo_action.trigger()
        assert view.condition.text() == original.condition
        view.redo_action.trigger()
        model.step_bound(0, 1)
        model.save()
        actual = Project.open(manufactured_project.path).draft.select_recording("west")
        assert actual.windows[0] == replace(
            original, start_s=original.start_s + 15, condition="A"
        )
    finally:
        view.close()


def test_add_unused_samples_and_exclude_window(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Two ROIs and two readouts give four rows per window. A window
    # exclusion leaves the first four results available and blanks the rest.
    import csv

    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W

    from oscarkit import Draft, Recording
    from oscarkit.desktop import Inspector
    from oscarkit.desktop.model import SynchronousCompute

    W.QApplication.instance() or W.QApplication([])
    series = {"R1": [0, 1, 0, 1, 0, 1], "R2": [1, 0, 1, 0, 1, 0]}
    recording = Recording.from_arrays(
        [0, 1, 2, 3, 4, 5], {"a": series, "b": series}, recording_id="clock"
    )
    view = Inspector(SynchronousCompute())

    def decide(dialog: W.QDialog) -> int:
        if dialog.windowTitle() == "Add window":
            edits = {f.accessibleName(): f for f in dialog.findChildren(W.QLineEdit)}
            edits["Condition"].setText("Rest")
            return int(W.QDialog.DialogCode.Accepted)
        return _toggle(dialog, "Movement.")

    try:
        view._open(Draft.start(recording), None)
        model = view.model
        assert model is not None
        assert not view.add_window_button.isEnabled()
        assert model.window.window_id == "W1"
        assert (model.window.start_s, model.window.end_s) == (0, 5)
        model.trim(0, 2)
        assert view.add_window_button.isEnabled()
        monkeypatch.setattr(W.QDialog, "exec", decide)
        view.add_window_button.click()
        assert model.window.window_id == "W2"
        assert (model.window.start_s, model.window.end_s) == (3, 5)
        assert not view.add_window_button.isEnabled()
        assert view.condition.text() == "Rest"
        assert model.window.condition == "Rest"
        view.inclusion_menu.choices["window"].trigger()
        assert "Movement." in view.summary.text()
        model.undo()
        assert model.window.include
        model.undo()
        assert model.selection.window_id == "W1"
        model.redo()
        model.redo()
        model.select(window_id="W2")
        model.save(tmp_path / "project")
        out = model.export(tmp_path / "exports")
        with (out / "features.csv").open(encoding="utf-8-sig") as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == 8
        assert [r["peak_n_cycles"] == "" for r in rows] == [False] * 4 + [True] * 4
        assert all(
            r["window_id"] == "W2" and r["condition"] == "Rest" for r in rows[4:]
        )
        view.inclusion_menu.choices["window"].trigger()
        assert model.window.include
        assert not model.window.reason
        model.undo()
        assert not model.draft.windows[1].include
        assert not model.draft.dirty
    finally:
        monkeypatch.setattr(
            W.QMessageBox, "question", lambda *_: W.QMessageBox.StandardButton.Discard
        )
        view.close()
