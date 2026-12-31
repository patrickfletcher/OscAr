"""Exercise confirmed workbook pairs and the difference between a box and a polygon."""

import os
from pathlib import Path

import pytest
from tests.workbooks import write_book, write_roi_pair

from oscarkit import Draft, Project, read_workbook
from oscarkit.desktop.model import SynchronousCompute


def test_select_workbooks_and_measure_only_the_two_chosen_channels(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Both workbooks have the same two channels in different positions.
    # Only the first has a third. The ROI geometry comes from the header.
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W
    from PySide6.QtCore import Qt
    from tests.desktop.saving import confirm_save

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.save import SaveDialog

    app = W.QApplication.instance() or W.QApplication([])
    first = tmp_path / "A.xls"
    for path, headings, values in (
        (first, ["R1 W1 Avg", "R1 W2 Avg", "R1 R1"], [3, 4, 5]),
        (tmp_path / "B.xlsx", ["R1 R1", "R1 W2 Avg"], [7, 8]),
    ):
        rows: list[list[object]] = [
            ["Region 1: [Location: (10, 10), Size: (100, 100)]"],
            ["Time (s)", *headings],
        ]
        for t in range(31):
            rows.append([t, *values])
        write_book(path, {"Signals": rows})
    (tmp_path / "~$A.xls").touch()
    (tmp_path / "skip.xls").touch()
    write_roi_pair(tmp_path / "nested")
    view = Inspector(SynchronousCompute())
    warnings: list[str] = []
    monkeypatch.setattr(W.QFileDialog, "getExistingDirectory", lambda *_: str(tmp_path))
    monkeypatch.setattr(
        W.QMessageBox, "warning", lambda _, title, text: warnings.append(text)
    )
    cancel = False
    single = True
    execute = W.QDialog.exec
    monkeypatch.setattr(
        W.QFileDialog, "getSaveFileName", lambda *_: (str(tmp_path / "saved"), "")
    )

    def decide(dialog: W.QDialog) -> int:
        if isinstance(dialog, SaveDialog):
            assert dialog.windowTitle() == "Create project"
            dialog.change.click()
            confirm_save()
            return execute(dialog)
        table = dialog.findChild(W.QTableWidget)
        assert table is not None
        if dialog.windowTitle() == "New project from Excel workbooks":
            assert [
                table.model().index(i, 1).data() for i in range(table.rowCount())
            ] == ["A", "B", "skip"]
            skip = table.item(2, 0)
            assert skip is not None
            skip.setCheckState(Qt.CheckState.Unchecked)
        else:
            assert dialog.windowTitle() == "Choose readouts"
            first_item = table.item(0, 0)
            assert first_item is not None
            assert first_item.text() == "W1 Avg"
            if single:
                first_item.setCheckState(Qt.CheckState.Unchecked)
            else:
                assert first_item.flags() == Qt.ItemFlag.NoItemFlags
                # The ratio is last in A, first in B. Choose it for the left
                # axis and move across the unavailable row in both directions.
                moves = {b.text(): b for b in dialog.findChildren(W.QPushButton)}
                table.setCurrentCell(2, 0)
                moves["Move up"].click()
                moves["Move up"].click()
                assert not moves["Move up"].isEnabled()
                moves["Move down"].click()
                assert table.item(0, 0) is first_item
                assert first_item.flags() == Qt.ItemFlag.NoItemFlags
                assert table.currentRow() == 1
            if cancel:
                return int(W.QDialog.DialogCode.Rejected)
        return int(W.QDialog.DialogCode.Accepted)

    monkeypatch.setattr(W.QDialog, "exec", decide)
    try:
        assert view.open_path(first)
        assert tuple(view.plots) == ("W2 Avg", "R1")
        previous = view.model
        single, cancel = False, True
        view.folder_action.trigger()
        assert view.model is previous
        cancel = False
        view.folder_action.trigger()
        app.processEvents()
        assert not warnings
        model = view.model
        assert model is not None
        assert model is not previous
        assert view.overlay is not None
        assert tuple(view.plots) == ("R1", "W2 Avg")
        assert view.save_button.text() == "Saved"
        assert view.tabs.isTabVisible(2)
        assert view.tabs.isTabVisible(3)
        assert len(view.explorer.roi_map.boxes) == 1
        assert view.explorer.recordings.item(0).text() == "1. A.xls"
        assert [r.recording.recording_id for r in model.draft.recordings] == ["A", "B"]
        assert model.project is not None
        assert model.project.path == tmp_path / "saved"
        saved = Project.open(tmp_path / "saved").draft
        assert [s.key for s in saved.readouts] == ["R1", "W2 Avg"]
        assert view.open_project(tmp_path / "saved")
        assert tuple(view.plots) == ("R1", "W2 Avg")
        assert saved.recording.channel_values("W1 Avg", "R1")[0] == 3
        assert len(list(saved.planned())) == 4
        assert (
            saved.select_recording("B").observation("W1", "R1", "W2 Avg").values[0] == 8
        )
    finally:
        view.close()


def test_one_row_review_across_files_keeps_exceptions_local(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # The same source row is a protocol mark in A, a missed sample in C.
    # B needs no decision and must stay between them after the second pass.
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W

    from oscarkit.desktop.folders import open_folders

    W.QApplication.instance() or W.QApplication([])
    for name in ("A.xls", "B.xlsx", "C.xlsx"):
        rows: list[list[object]] = [
            ["Time (s)", "Ratio"],
            [0, 1],
            [1, 2],
            [2, 3 if name == "B.xlsx" else None],
            [3, 4],
            [4, 5],
            [5, 6],
        ]
        write_book(tmp_path / name, {"Sheet": rows})
    dialogs = []
    change_source = False

    def choose(dialog: W.QDialog) -> int:
        dialogs.append(dialog.windowTitle())
        if dialog.windowTitle() == "Resolve source rows":
            table = dialog.findChild(W.QTableWidget)
            assert table is not None
            assert table.rowCount() == 2
            assert table.model().index(0, 0).data().endswith("A.xls")
            assert table.model().index(1, 0).data().endswith("C.xlsx")
            choice = table.cellWidget(1, 4)
            assert isinstance(choice, W.QComboBox)
            choice.setCurrentText("Sample")
            if change_source:
                # A value has replaced the blank. Applying the earlier
                # annotation choice could now discard a real sample.
                write_book(
                    tmp_path / "A.xls",
                    {
                        "Sheet": [
                            ["Time (s)", "Ratio"],
                            [0, 1],
                            [1, 2],
                            [2, 3],
                            [3, 4],
                        ]
                    },
                )
        return int(W.QDialog.DialogCode.Accepted)

    monkeypatch.setattr(W.QDialog, "exec", choose)
    draft = open_folders(W.QWidget(), tmp_path, acquisition=False)
    assert draft is not None
    assert dialogs.count("Resolve source rows") == 1
    a, b, c = [e.recording for e in draft.recordings]
    assert (a.recording_id, b.recording_id, c.recording_id) == ("A", "B", "C")
    assert a.marks[0].source_row == 4
    assert a.source.selection.row_roles == ()
    assert 4 in c.source.sample_rows
    assert c.source.selection.row_roles == ((4, "sample"),)
    assert not c.marks
    change_source = True
    with pytest.raises(ValueError, match="workbook changed"):
        open_folders(W.QWidget(), tmp_path, acquisition=False)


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
    from tests.desktop.saving import confirm_save

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.save import SaveDialog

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
        if isinstance(dialog, SaveDialog):
            confirm_save()
            return execute(dialog)
        assert dialog.windowTitle() == "New project from acquisition folders"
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
        assert view.explorer.recordings.item(0).text() == f"A · {first.name}"
        assert view.explorer.recordings.item(1).text() == f"B · {second.name}"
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
        saved = tmp_path / "inputs-project"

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
    from tests.desktop.saving import confirm_save

    from oscarkit.desktop.save import SaveDialog

    execute = W.QDialog.exec
    accept = False

    def decide(dialog: W.QDialog) -> int:
        if isinstance(dialog, SaveDialog):
            assert any(
                "Earlier rows" in label.text()
                for label in dialog.findChildren(W.QLabel)
            )
            dialog.report.click()
            if not accept:
                return int(W.QDialog.DialogCode.Rejected)
            confirm_save()
            return execute(dialog)
        if dialog.windowTitle() == "Import report":
            details = dialog.findChild(W.QPlainTextEdit)
            assert details is not None
            lookup = dialog.findChild(W.QComboBox)
            assert lookup is not None
            lookup.setCurrentText("B")
            summaries.append(details.toPlainText())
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
        assert not (tmp_path / "inputs-project").exists()
        summary = summaries.pop()
        assert "B  ·  Sheet1.xls" in summary
        assert "Sampling interval · 1.0 s (estimated)" in summary
        assert "A  ·" not in summary
        assert "row 4" in summary
        assert "Earlier rows" in summary
        accept = True
        view.folders_action.trigger()
        app.processEvents()
        assert view.draft is not None
        assert view.draft.recordings[1].recording.source.reset_row == 4
        second.unlink()
        assert view.open_project(tmp_path / "inputs-project")
        view.report_action.trigger()
        assert summaries == [summary, summary]
        assert not warnings
    finally:
        view.close()


def test_add_recording_from_a_single_file(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Two separate acquisitions have matching channels. Adding the second
    # reveals the project tabs before the first save. Undo returns to one file.
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W
    from tests.desktop.saving import confirm_save

    from oscarkit.desktop import Inspector

    app = W.QApplication.instance() or W.QApplication([])
    first, _ = write_roi_pair(tmp_path / "first")
    second, _ = write_roi_pair(tmp_path / "second", reverse=True)
    destination = tmp_path / "project"
    monkeypatch.setattr(W.QFileDialog, "getOpenFileName", lambda *_: (str(second), ""))
    monkeypatch.setattr(
        W.QFileDialog, "getSaveFileName", lambda *_: (str(destination), "")
    )
    monkeypatch.setattr(W.QInputDialog, "getText", lambda *a, **kw: ("Later", True))
    monkeypatch.setattr(
        W.QMessageBox, "question", lambda *_: W.QMessageBox.StandardButton.Discard
    )
    view = Inspector(SynchronousCompute())
    try:
        assert view.open_path(first)
        view.show()
        view.resize(1140, 730)
        app.processEvents()
        assert view.add_recording_action.isEnabled()
        assert not view.tabs.tabBar().isVisible()
        assert not view.project_settings.isVisible()
        assert view.settings_action in view.view_bar.actions()
        view.add_recording_action.trigger()
        app.processEvents()
        assert view.project is None
        assert view.project_settings.isVisible()
        assert view.tabs.tabBar().isVisible()
        assert view.settings_action not in view.view_bar.actions()
        view.tabs.setCurrentIndex(1)
        assert view.cohort.recordings.rowCount() == 2
        view.project_settings.click()
        assert view.settings_dialog is not None
        assert not view.project_settings.isEnabled()
        view.settings_dialog.reject()
        assert view.project_settings.isEnabled()
        assert view.tabs.currentIndex() == 1
        view.undo_action.trigger()
        assert view.tabs.currentIndex() == 0
        assert view.settings_action in view.view_bar.actions()
        assert not view.project_settings.isVisible()
        view.redo_action.trigger()
        assert view.project_settings.isVisible()
        confirm_save()
        assert view.save_project()
        reopened = Project.open(destination).draft
        assert [r.recording.recording_id for r in reopened.recordings] == [
            first.stem,
            "Later",
        ]
    finally:
        view.close()


def test_add_recording_to_a_saved_project(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, manufactured_project: Project
) -> None:
    # The same file name in two folders needs distinct recording IDs. Only
    # the second workbook reverses the two signals. Neither contains a mark.
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W
    from tests.desktop.saving import confirm_save

    from oscarkit.desktop import Inspector

    W.QApplication.instance() or W.QApplication([])
    first, _ = write_roi_pair(tmp_path / "first")
    second, _ = write_roi_pair(tmp_path / "second", reverse=True)
    draft = Draft.start(
        read_workbook(first, recording_id=first.stem).recording,
        metadata_fields=("donor",),
    )
    project = Project.create(tmp_path / "acquisitions", draft)
    view = Inspector(SynchronousCompute())
    warnings: list[str] = []
    monkeypatch.setattr(W.QFileDialog, "getOpenFileName", lambda *_: (str(second), ""))
    monkeypatch.setattr(
        W.QMessageBox, "warning", lambda *args: warnings.append(args[-1])
    )
    monkeypatch.setattr(
        W.QMessageBox, "question", lambda *_: W.QMessageBox.StandardButton.Discard
    )
    names = iter(
        [("", False), (draft.recording.recording_id.upper(), True), ("Later", True)]
    )
    monkeypatch.setattr(W.QInputDialog, "getText", lambda *args, **kwargs: next(names))
    try:
        assert not view.add_recording_action.isEnabled()
        assert view.open_project(manufactured_project.path)
        view.add_recording_action.trigger()
        assert "intensity" in warnings.pop()
        assert view.draft is not None
        assert not view.draft.dirty

        assert view.open_project(project.path)
        model = view.model
        assert model is not None
        model.apply(lambda d: d.set_recording(include=True, metadata={"donor": "001"}))
        view.tabs.setCurrentIndex(1)
        before = model.draft
        view.add_recording_action.trigger()
        assert model.draft is before
        view.add_recording_action.trigger()
        assert not warnings
        assert view.tabs.currentIndex() == 1
        assert model.selection.recording_id == "Later"
        assert view.cohort.recordings.currentRow() == 1
        assert model.draft.current.metadata == ()
        assert len(model.draft.windows) == 1
        assert model.draft.settings_file == draft.settings_file
        view.undo_action.trigger()
        assert model.draft.recordings == before.recordings
        assert view.cohort.recordings.rowCount() == 1
        view.redo_action.trigger()
        view.tabs.setCurrentIndex(0)
        model.select(recording_id="Later", roi_id="R2")
        view.time_axis.setXRange(30, 50, padding=0)
        view.undo_action.trigger()
        # Adding afresh with a freed ID must start from its own first ROI and clock.
        monkeypatch.setattr(W.QInputDialog, "getText", lambda *a, **kw: ("Later", True))
        view.add_recording_action.trigger()
        assert model.selection.roi_id == "R1"
        assert view.time_axis.viewRange()[0][1] >= 120
        confirm_save()
        assert view.save_project()
        reopened = Project.open(project.path).draft
        assert reopened.recordings[0].metadata == (("donor", "001"),)
        assert reopened.recordings[1].recording.recording_id == "Later"
        (raw,) = (project.path / "raw" / "Later").glob("*/Sheet1.xlsx")
        assert raw.read_bytes() == second.read_bytes()
    finally:
        view.close()


def test_add_respects_saved_channel_mapping(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Opposite source and project channel order makes an identity map wrong
    # even though both sets of keys match.
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W

    from oscarkit.desktop import folders
    from oscarkit.io import LayoutOptions

    W.QApplication.instance() or W.QApplication([])
    parent = W.QWidget()
    path = tmp_path / "new.xlsx"
    write_book(
        path, {"Data": [["Time (s)", "R1 R1", "R1 R2"], [0, 4, 504], [1, 7, 507]]}
    )
    mapping = LayoutOptions(channel_keys={"R1": "R2", "R2": "R1"})
    first = read_workbook(path, mapping, recording_id="first").recording
    draft = Draft.start(first)
    reports: list[str] = []

    def check(_parent: W.QWidget, warnings: list[str]) -> bool:
        reports.extend(warnings)
        return True

    monkeypatch.setattr(folders, "_accept_issues", check)
    monkeypatch.setattr(W.QInputDialog, "getText", lambda *a, **kw: ("new", True))
    result = folders.add_recording(parent, draft, path)
    assert result is not None
    assert result.recording.channel_values("R2", "R1").tolist() == [4, 7]
    assert any("identical file" in line for line in reports)
    assert any("R1 → R2" in line for line in reports)
    second = read_workbook(path, recording_id="second").recording
    conflict = draft.add_recording(second)
    monkeypatch.setattr(W.QInputDialog, "getItem", lambda *a: ("", False))
    assert folders.add_recording(parent, conflict, path) is None
