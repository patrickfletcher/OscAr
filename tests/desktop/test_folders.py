"""Exercise confirmed workbook pairs and the difference between a box and a polygon."""

import os
from pathlib import Path

import pytest
from tests.workbooks import write_book, write_roi_pair

from oscarkit.desktop.model import SynchronousCompute


def test_open_folders_and_pick_a_concave_outline(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Folder A has duplicate copies of one region file. In B, the researcher
    # must choose between two different files or keep workbook estimates.
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest

    from oscarkit.desktop import Inspector

    app = W.QApplication.instance() or W.QApplication([])
    root = tmp_path / "inputs"
    first, a = write_roi_pair(root / "A")
    second, b = write_roi_pair(root / "B", reverse=True)
    # Trace the diamond twice in the same direction. Its interior must
    # still select R2 even though an odd-even fill would erase it.
    ring = "184 14 224 59 184 104 144 59"
    a.write_text(
        a.read_text().replace(f"6 4 {ring}", f"6 8 {ring} {ring}"), encoding="ascii"
    )
    a.with_name("last.rgn").write_bytes(a.read_bytes())
    bad = b.with_name("other.RGN")
    bad.write_text(b.read_text().replace("224 59", "223 59"), encoding="ascii")
    view = Inspector(SynchronousCompute())
    monkeypatch.setattr(W.QFileDialog, "getExistingDirectory", lambda *_: str(root))
    warnings: list[str] = []
    monkeypatch.setattr(
        W.QMessageBox, "warning", lambda _, title, text: warnings.append(text)
    )
    monkeypatch.setattr(
        W.QMessageBox, "question", lambda *_: W.QMessageBox.StandardButton.Discard
    )
    choice = "cancel"

    def decide(dialog: W.QDialog) -> int:
        assert dialog.windowTitle() == "Open recording folders"
        table = dialog.findChild(W.QTableWidget)
        assert table is not None
        assert table.rowCount() == 2
        if choice == "cancel":
            return int(W.QDialog.DialogCode.Rejected)
        options = table.cellWidget(0, 2)
        assert isinstance(options, W.QComboBox)
        assert options.count() == 2  # One distinct RGN, or workbook only
        other = table.cellWidget(1, 2)
        assert isinstance(other, W.QComboBox)
        assert other.currentData() is None
        assert other.count() == 4  # Placeholder, two RGN files, workbook only
        other.setCurrentText(choice)
        return int(W.QDialog.DialogCode.Accepted)

    execute = W.QDialog.exec
    monkeypatch.setattr(W.QDialog, "exec", decide)
    try:
        view.show()
        assert view.open_path(first)
        previous = view.model
        view.folders_action.trigger()
        assert view.model is previous
        choice = bad.name
        view.folders_action.trigger()
        assert view.model is previous
        assert "R2" in warnings.pop()
        choice = "Workbook only"
        view.folders_action.trigger()
        app.processEvents()
        model = view.model
        assert model is not None
        assert model is not previous
        assert [d.recording.recording_id for d in model.draft.recordings] == ["A", "B"]
        assert not model.draft.can_undo
        assert not model.draft.dirty
        panel = view.explorer.roi_map
        panel.grab()
        assert "Recorded" in panel.toolTip()
        QTest.mouseClick(
            panel,
            Qt.MouseButton.LeftButton,
            pos=panel._paths["R2"].boundingRect().center().toPoint(),
        )
        assert model.selection.roi_id == "R2"
        panel.grab()
        rect = panel._paths["R1"].boundingRect()
        # The middle of R1 falls in the cutout, even though its fitted ellipse
        # includes that point. A click in the vertical leg must select R1.
        QTest.mouseClick(panel, Qt.MouseButton.LeftButton, pos=rect.center().toPoint())
        assert model.selection.roi_id == "R2"
        leg = rect.center()
        leg.setX(rect.left() + rect.width() * 0.15)
        QTest.mouseClick(panel, Qt.MouseButton.LeftButton, pos=leg.toPoint())
        assert model.selection.roi_id == "R1"
        view.remove_outlines_action.trigger()
        panel.grab()
        assert panel._paths["R1"].contains(rect.center())
        view.undo_action.trigger()
        assert not model.draft.dirty

        model.select(recording_id="B")
        assert model.draft.recording.roi_outlines is None
        assert not view.remove_outlines_action.isEnabled()
        monkeypatch.setattr(W.QFileDialog, "getOpenFileName", lambda *_: (str(b), ""))
        view.outlines_action.trigger()
        assert view.remove_outlines_action.isEnabled()
        assert view.draft is not None
        assert view.draft.dirty
        saved = tmp_path / "saved"
        monkeypatch.setattr(
            W.QFileDialog, "getSaveFileName", lambda *_: (str(saved), "")
        )
        from tests.desktop.saving import confirm_save

        monkeypatch.setattr(W.QDialog, "exec", execute)
        confirm_save()
        assert view.save_project()
        for path in (first, second, a, b, bad, a.with_name("last.rgn")):
            path.unlink()
        assert view.open_project(saved)
        assert view.draft is not None
        assert all(entry.recording.roi_outlines for entry in view.draft.recordings)
        assert not warnings
    finally:
        view.close()


def test_folder_import_reports_clock_resets_and_catches_broken_excel(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W

    from oscarkit.desktop import Inspector

    app = W.QApplication.instance() or W.QApplication([])
    root = tmp_path / "inputs"
    book, _ = write_roi_pair(root / "A")
    second = root / "B" / "Sheet1.xls"
    second.parent.mkdir()
    view = Inspector(SynchronousCompute())
    monkeypatch.setattr(W.QFileDialog, "getExistingDirectory", lambda *_: str(root))
    warnings: list[str] = []
    summaries: list[str] = []
    monkeypatch.setattr(
        W.QMessageBox, "warning", lambda _, title, text: warnings.append(text)
    )
    accept = False

    def decide(dialog: W.QDialog) -> int:
        if dialog.windowTitle() == "Check workbook import":
            details = dialog.findChild(W.QPlainTextEdit)
            assert details is not None
            summaries.append(details.toPlainText())
            if not accept:
                return int(W.QDialog.DialogCode.Rejected)
        return int(W.QDialog.DialogCode.Accepted)

    monkeypatch.setattr(W.QDialog, "exec", decide)
    try:
        assert view.open_path(book)
        previous = view.model
        # Six rows including the header. Time restarts at source row 4.
        rows: list[list[object]] = [
            ["Time (s)", "R1 R1"],
            [0, 9],
            [1, 9],
            [0, 2],
            [1, 3],
            [2, 4],
        ]
        write_book(second, {"Signals": rows})
        data = second.read_bytes()
        # A signature alone and a complete header with a missing sector
        # table fail in two different parts of the binary decoder.
        for size in (8, 512):
            second.write_bytes(data[:size])
            view.folders_action.trigger()
            assert view.model is previous
            assert "B / Sheet1.xls" in warnings.pop()
        second.write_bytes(data)
        view.folders_action.trigger()
        assert view.model is previous
        summary = summaries.pop()
        assert "B / Sheet1.xls" in summary
        assert "A /" not in summary
        assert "row 4" in summary
        assert "Earlier rows" in summary
        accept = True
        view.folders_action.trigger()
        app.processEvents()
        assert view.draft is not None
        assert view.draft.recordings[1].recording.source.reset_row == 4
        assert not warnings
    finally:
        view.close()
