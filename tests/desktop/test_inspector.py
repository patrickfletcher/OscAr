"""Exercise the inspector's mapping dialogs and saved curation controls."""

import os
from dataclasses import replace
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pytest
from tests.desktop.traces import create_marked_workbook

from oscarkit import Project, create_example, load_settings
from oscarkit.io import ColumnMapping, load_column_mapping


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
    asked: list[object] = []

    def answer(*args: object) -> tuple[float, bool]:
        asked.append(args)
        return 2.5, True

    monkeypatch.setattr(W.QInputDialog, "getDouble", answer)
    view = Inspector(SynchronousCompute())
    try:
        assert view.open_path(path, mapping)
        assert view.recording is not None
        assert view.recording.timebase.sampling_interval_s == 2.5
        assert len(asked) == 1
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


def test_marked_workbook_keeps_row_choices_and_boundary_note(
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

    def cross(dialog: W.QDialog) -> int:
        buttons = dialog.findChild(W.QDialogButtonBox)
        assert buttons is not None
        ok = buttons.button(W.QDialogButtonBox.StandardButton.Ok)
        allow = dialog.findChild(W.QCheckBox)
        assert allow is not None
        _, start, end, note = dialog.findChildren(W.QLineEdit)
        start.setText("90")
        end.setText("213")
        assert ok.isEnabled()  # Neither endpoint counts as a crossing.
        end.setText("216")
        assert not ok.isEnabled()
        assert any("213 s" in label.text() for label in dialog.findChildren(W.QLabel))
        allow.setChecked(True)
        note.setText("  ")
        assert not ok.isEnabled()
        note.setText("The mark records an observation.")
        assert ok.isEnabled()
        allow.setChecked(False)
        assert not ok.isEnabled()
        allow.setChecked(True)
        return int(W.QDialog.DialogCode.Accepted)

    try:
        monkeypatch.setattr(W.QDialog, "exec", assign)
        assert view.open_path(path)
        assert view.model is not None
        assert not view.model.draft.windows
        assert not view.model.draft.dirty
        monkeypatch.setattr(W.QDialog, "exec", cross)
        view.add_window_button.click()
        folder = tmp_path / "project"
        view.model.save(folder)
        saved = Project.open(folder).draft
        rec = saved.recording
        assert rec.source.selection.row_roles == ((28, "sample"),)
        assert [(m.source_row, m.time_s) for m in rec.marks] == [(17, 90), (39, 213)]
        assert rec.timebase.time_s.tolist() == list(range(0, 361, 6))
        assert rec.source.sample_rows[15] == 18
        assert np.isnan(rec.channel_values("ratio", "R1")[25])
        (window,) = saved.windows
        assert window.allow_mark_crossing
        assert window.notes == "The mark records an observation."
        obs = saved.observation(window.window_id, "R1", "ratio")
        assert obs.time_s.tolist() == list(range(90, 217, 6))
    finally:
        if view.model is not None and view.model.draft.dirty:
            view.model.undo()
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

    def enter_bounds(name: str, start: str, end: str, note: str = "") -> None:
        active = dialog()
        fields = active.findChildren(W.QLineEdit)
        for field, value in zip(fields, (name, start, end, note), strict=True):
            field.setText(value)
        active.accept()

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
        QTimer.singleShot(0, lambda: enter_bounds("First", "15", "180"))
        view.add_window_button.click()
        QTimer.singleShot(0, lambda: enter_bounds("Second", "195", "555"))
        view.add_window_button.click()
        second = view.result
        assert second is not None
        view.explorer.windows.setCurrentRow(1)
        QTimer.singleShot(0, lambda: enter_bounds("First", "30", "165", "Trim edges."))
        view.edit_window_button.click()
        first = view.result
        assert first is not None
        assert first.observation.sample_offset == 1
        assert first.observation.time_s.tolist() == list(range(30, 166, 15))
        assert any(e.sample == 4 and e.time_s == 75 for e in first.peak.events)

        view.explorer.rois.setCurrentItem(view.explorer.roi_items["R2"])
        monkeypatch.setattr(
            W.QInputDialog, "getText", lambda *_, **__: ("Movement.", True)
        )
        view.exclude_button.click()
        check_excluded()
        item = view.explorer.roi_items["R2"]
        assert "excluded in First" in item.text(0)
        assert "Movement." in item.toolTip(0)
        view.explorer.windows.setCurrentRow(2)
        assert "excluded" not in item.text(0)
        assert "Movement." not in item.toolTip(0)
        view.explorer.windows.setCurrentRow(1)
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
        view.save_action.trigger()
        assert project_path.is_dir()
        view.time_axis.setXRange(20, 180, padding=0)
        assert view.close()
        monkeypatch.setattr(
            W.QFileDialog, "getExistingDirectory", lambda *_: str(project_path)
        )
        reopened.choose_project()
        assert reopened.explorer.rois.currentItem() is reopened.explorer.roi_items["R2"]
        assert reopened.explorer.windows.currentItem().text().startswith("First")
        np.testing.assert_allclose(reopened.time_axis.viewRange()[0], (20, 180))
        assert "Movement." in reopened.summary.text()
        reopened.explorer.rois.setCurrentItem(reopened.explorer.roi_items["R1"])
        assert reopened.result == first
        reopened.explorer.windows.setCurrentRow(2)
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
        reopened.explorer.windows.setCurrentRow(1)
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


def test_edit_bounds_preserves_window_condition_and_exclusion(
    manufactured_project: Project, monkeypatch: pytest.MonkeyPatch
) -> None:
    pytest.importorskip("PySide6")
    from PySide6 import QtWidgets as W

    from oscarkit.desktop.dialogs import edit_window

    app = W.QApplication.instance() or W.QApplication([])
    parent = W.QWidget()
    draft = manufactured_project.draft.select_recording("west")
    original = draft.windows[0]

    def trim(dialog: W.QDialog) -> int:
        dialog.findChildren(W.QLineEdit)[1].setText(str(original.start_s + 15))
        return int(W.QDialog.DialogCode.Accepted)

    monkeypatch.setattr(W.QDialog, "exec", trim)
    edited = edit_window(parent, draft, original)
    assert edited is not None
    manufactured_project.save(edited[0])
    actual = (
        Project.open(manufactured_project.path)
        .draft.select_recording("west")
        .windows[0]
    )
    assert actual == replace(original, start_s=original.start_s + 15)
    assert not actual.include
    parent.close()
    app.processEvents()
