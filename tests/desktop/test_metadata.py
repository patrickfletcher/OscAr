"""Use the actual editors, save review and immutable draft on manufactured rows."""

import os

import pytest

from oscarkit import Project


def test_enter_metadata_and_reuse_terms(
    manufactured_project: Project, monkeypatch: pytest.MonkeyPatch
) -> None:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest
    from tests.desktop.saving import confirm_save

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.metadata import MetadataDialog
    from oscarkit.desktop.model import SynchronousCompute

    app = W.QApplication.instance() or W.QApplication([])
    assert isinstance(app, W.QApplication)
    choices = W.QMessageBox.StandardButton
    replies = iter([choices.No, choices.Yes])
    monkeypatch.setattr(
        W.QMessageBox, "question", lambda *_: next(replies, choices.Discard)
    )
    view = Inspector(SynchronousCompute())
    view.show()
    key = Qt.Key

    def edit(dialog: MetadataDialog) -> int:
        def press(k: Qt.Key) -> None:
            # Offscreen Qt can have no active window after a popup closes.
            target = app.activePopupWidget() or dialog.focusWidget()
            assert target is not None
            QTest.keyClick(target, k)
            app.processEvents()

        dialog.show()
        app.processEvents()
        table = dialog.table
        # North, south, east and west have IDs A, B, B and C. Move west
        # to B and add two repeated text values, using different row order.
        assert table.currentRow() == 2
        protocol = table.item(3, 0)
        assert protocol is not None
        assert protocol.text() == "B (excluded) → A"
        assert not protocol.flags() & Qt.ItemFlag.ItemIsEditable
        table.setCurrentCell(3, 0)
        assert not dialog.remove.isEnabled()
        table.setCurrentCell(3, 1)
        QTest.keyClicks(table, "b")
        popup = app.activePopupWidget()
        assert isinstance(popup, W.QListView)
        assert popup.model().rowCount() == 1
        press(key.Key_Down)
        press(key.Key_Return)
        press(key.Key_Tab)
        dialog.name.setFocus()
        QTest.keyClicks(dialog.name, "group")
        QTest.keyClick(dialog.name, key.Key_Return)
        assert dialog.isVisible()
        assert table.currentColumn() == 4
        table.setCurrentCell(2, 4)
        table.editItem(table.currentItem())
        active = dialog.focusWidget()
        assert isinstance(active, W.QLineEdit)
        QTest.keyClicks(active, "001")
        press(key.Key_Tab)
        assert (table.currentRow(), table.currentColumn()) == (3, 1)
        press(key.Key_Backtab)
        assert (table.currentRow(), table.currentColumn()) == (2, 4)
        table.setCurrentCell(0, 4)
        QTest.keyClicks(table, "0")
        press(key.Key_Down)
        press(key.Key_Escape)
        press(key.Key_Tab)
        table.setCurrentCell(1, 4)
        QTest.keyClicks(table, "0")
        press(key.Key_Down)
        press(key.Key_Down)
        press(key.Key_Return)
        press(key.Key_Tab)
        table.setCurrentCell(3, 2)
        dialog.remove.click()
        assert not table.isColumnHidden(2)
        dialog.remove.click()
        assert table.isColumnHidden(2)
        dialog.apply.click()
        return dialog.result()

    try:
        assert view.open_project(manufactured_project.path)
        model = view.model
        assert model is not None
        model.select(recording_id="east", window_id="w2", roi_id="R3")
        selection = model.selection
        view.tabs.setCurrentIndex(1)
        cohort = view.cohort
        cohort.unit_field.setCurrentText("animal")
        # Hiding an input or count affects only this view. Keep culture_day
        # hidden when date disappears and the positions of both columns change.
        for action in cohort.columns.actions():
            if action.text() in {"Marks", "culture_day"}:
                action.trigger()
        assert cohort.recordings.isColumnHidden(3)
        assert cohort.recordings.isColumnHidden(8)
        assert not model.draft.dirty
        monkeypatch.setattr(MetadataDialog, "exec", edit)
        cohort.edit_metadata.click()
        assert model.selection == selection
        assert model.wanted() == ()
        after = model.draft
        assert after.metadata_fields == ("animal", "culture_day", "group")
        assert [dict(e.metadata).get("group") for e in after.recordings] == [
            "0",
            "001",
            "001",
            None,
        ]
        assert dict(after.recordings[3].metadata)["animal"] == "B"
        assert "2 known units" in cohort.units.text()
        assert cohort.recordings.isColumnHidden(7)
        assert not cohort.recordings.isColumnHidden(8)
        view.undo_action.trigger()
        assert not model.draft.dirty
        assert "3 known units" in cohort.units.text()
        view.redo_action.trigger()
        confirm_save()
        assert view.save_project()
        assert view.open_project(manufactured_project.path)
        assert model is not view.model
        assert view.draft is not None
        assert view.draft.recordings == after.recordings
        view.tabs.setCurrentIndex(1)
        assert not cohort.recordings.isColumnHidden(7)
        assert cohort.unit_field.currentData() is None
    finally:
        view.close()


def test_choice_after_cell_loses_focus(manufactured_project: Project) -> None:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W

    from oscarkit.desktop.metadata import MetadataDialog, TermEdit

    W.QApplication.instance() or W.QApplication([])
    parent = W.QWidget()
    dialog = MetadataDialog(parent, manufactured_project.draft)
    table = dialog.table
    table.setCurrentCell(3, 1)
    cell = table.currentItem()
    assert cell is not None
    table.editItem(cell)
    editor = table.indexWidget(table.currentIndex())
    assert isinstance(editor, TermEdit)
    editor.setText("b")
    # Closing the popup can move focus before Qt delivers the chosen value.
    table.setCurrentCell(0, 1)
    assert cell.text() == "b"
    editor.suggestions.activated.emit("B")
    assert cell.text() == "B"
    assert table.currentIndex().data() == "A"
    dialog.reject()
    assert dialog.changed is None


def test_first_and_last_field_and_cancel(
    manufactured_project: Project, monkeypatch: pytest.MonkeyPatch
) -> None:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W

    from oscarkit.desktop.metadata import MetadataDialog

    W.QApplication.instance() or W.QApplication([])
    draft = manufactured_project.draft
    draft = draft.edit_metadata(remove_fields=draft.metadata_fields)
    parent = W.QWidget()
    dialog = MetadataDialog(parent, draft)
    dialog.show()
    assert dialog.empty.isVisible()
    assert dialog.table.isVisible()
    assert not dialog.remove.isEnabled()
    dialog.name.setText("unit")
    dialog.add.click()
    assert dialog.table.isVisible()
    assert dialog.table.columnCount() == 2
    monkeypatch.setattr(
        W.QMessageBox, "question", lambda *_: W.QMessageBox.StandardButton.Yes
    )
    dialog.remove.click()
    assert dialog.empty.isVisible()
    dialog.name.setText("group")
    dialog.add.click()
    dialog.reject()
    assert dialog.changed is None
    assert not draft.metadata_fields
