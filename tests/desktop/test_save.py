"""The Save review has one immutable target and survives cancellation or error."""

import os
import threading
from pathlib import Path

import pytest

from oscarkit import Draft, Project
from oscarkit.desktop.model import SynchronousCompute


def test_review_cancel_failure_retry_and_close(
    manufactured_project: Project, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W
    from PySide6.QtCore import QTimer
    from tests.desktop.saving import confirm_save

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.save import SaveDialog

    W.QApplication.instance() or W.QApplication([])
    view = Inspector(SynchronousCompute())
    view.show()
    warnings: list[str] = []
    monkeypatch.setattr(
        W.QMessageBox, "warning", lambda *args: warnings.append(args[-1])
    )
    monkeypatch.setattr(
        W.QMessageBox, "question", lambda *_: W.QMessageBox.StandardButton.Discard
    )
    try:
        assert view.open_project(manufactured_project.path)
        assert not view.save_button.isEnabled()
        assert view.save_button.text() == "Saved"
        model = view.model
        assert model is not None
        model.select(recording_id="east", window_id="w2", roi_id="R3")
        model.apply(lambda d: d.exclude("w2", "R3", "Movement"))
        model.select(recording_id="north")
        model.apply(lambda d: d.set_recording(include=True, notes="Check"))
        pending = model.draft
        assert view.save_button.text() == "Save changes"
        assert view.save_button.isEnabled()
        rows: list[tuple[str, ...]] = []

        def cancel() -> None:
            dialog = W.QApplication.activeModalWidget()
            assert isinstance(dialog, SaveDialog)
            table = dialog.table
            for i in range(table.rowCount()):
                values = []
                for j in range(5):
                    item = table.item(i, j)
                    assert item is not None
                    values.append(item.text())
                rows.append(tuple(values))
            dialog.reject()

        QTimer.singleShot(0, cancel)
        assert not view.save_project()
        assert ("north", "Recording", "Notes", "", "Check") in rows
        assert ("east", "ROI R3 in window w2", "Reason", "", "Movement") in rows
        assert model.draft is pending
        assert Project.open(manufactured_project.path).draft.current.notes == ""

        # Keep the worker waiting until the GUI has processed a timer event.
        started, release = threading.Event(), threading.Event()
        calls: list[tuple[threading.Thread, Draft]] = []

        def fail(_project: Project, draft: Draft) -> Draft:
            calls.append((threading.current_thread(), draft))
            started.set()
            if not release.wait(5):
                raise RuntimeError("The main loop stalled.")
            raise OSError("Cannot write")

        def during_save() -> None:
            if not started.is_set():
                QTimer.singleShot(2, during_save)
                return
            dialog = W.QApplication.activeModalWidget()
            assert isinstance(dialog, SaveDialog)
            assert not dialog.buttons.isEnabled()
            assert not view.close()
            dialog.reject()
            assert dialog.isVisible()
            release.set()

        with monkeypatch.context() as patch:
            patch.setattr(Project, "save", fail)
            confirm_save()
            QTimer.singleShot(5, during_save)
            assert not view.save_project()
        assert calls[0][0] != threading.current_thread()
        assert calls[0][1] is pending
        assert warnings.pop() == "Cannot write"
        assert model.draft is pending
        assert view.save_action.isEnabled()
        view.tabs.setCurrentWidget(view.cohort)
        assert view.save_button.isVisible()
        confirm_save()
        view.save_button.click()
        assert view.save_button.text() == "Saved"
        assert not view.save_button.isEnabled()
        view.tabs.setCurrentIndex(0)
        assert not model.draft.pending_changes()
        reopened = Project.open(manufactured_project.path)
        assert reopened.draft.current.notes == "Check"
        assert (
            reopened.draft.select_recording("east").exclusion_reason("w2", "R3")
            == "Movement"
        )
        model.undo()
        assert model.draft.dirty
        # An external edit must survive an attempted save. Keep the draft
        # and allow a copy to a fresh path instead.
        source = reopened.path / "recordings.csv"
        source.write_bytes(b"external change")
        confirm_save()
        assert not view.save_project()
        assert "recordings.csv" in warnings.pop()
        assert source.read_bytes() == b"external change"
        dest = tmp_path / "copy"
        monkeypatch.setattr(
            W.QFileDialog, "getSaveFileName", lambda *_: (str(dest), "")
        )
        confirm_save()
        assert view.save_project(save_as=True)
        assert Project.open(dest).draft.current.notes == ""
        assert not warnings
    finally:
        view.close()
