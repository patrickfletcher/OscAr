"""A narrower decision survives a broader exclusion and its later removal."""

import os

import pytest

from oscarkit import Project, WindowRoi
from oscarkit.desktop.model import SynchronousCompute


def test_notes_and_exclusions_in_four_scopes(
    manufactured_project: Project, monkeypatch: pytest.MonkeyPatch
) -> None:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W

    from oscarkit.desktop import Inspector

    app = W.QApplication.instance() or W.QApplication([])
    view = Inspector(SynchronousCompute())
    monkeypatch.setattr(
        W.QMessageBox, "question", lambda *_: W.QMessageBox.StandardButton.Discard
    )
    edits = iter(
        [
            (True, "", "Discard", False),
            (True, "", "", True),
            (True, "", "Watch in repeat", True),
            (False, "Moved", "Watch in repeat", True),
            (False, "Flare", "Check exposure", True),
            (False, "Shifted", "Left edge", True),
            (False, "Clock", "Check all", True),
            (True, "", "Check all", True),
            (True, "", "Left edge", True),
        ]
    )

    def fill(dialog: W.QDialog) -> int:
        keep, why, note, accept = next(edits)
        check = dialog.findChild(W.QCheckBox)
        reason = dialog.findChild(W.QLineEdit)
        notes = dialog.findChild(W.QPlainTextEdit)
        buttons = dialog.findChild(W.QDialogButtonBox)
        assert check is not None
        assert reason is not None
        assert notes is not None
        assert buttons is not None
        ok = buttons.button(W.QDialogButtonBox.StandardButton.Ok)
        if keep and not check.isChecked():
            assert notes.toPlainText() == note
        check.setChecked(keep)
        if not keep:
            reason.setText(" ")
            assert not ok.isEnabled()
            reason.setText(why)
        notes.setPlainText(note)
        assert ok.isEnabled()
        return int(
            W.QDialog.DialogCode.Accepted if accept else W.QDialog.DialogCode.Rejected
        )

    monkeypatch.setattr(W.QDialog, "exec", fill)
    try:
        east = manufactured_project.draft.select_recording("east")
        manufactured_project.save(
            east.set_window_roi(WindowRoi("w2", "R3", "Keep", include=True))
        )
        assert view.open_project(manufactured_project.path)
        model = view.model
        assert model is not None
        model.select(recording_id="east", window_id="w2", roi_id="R3")
        choose = view.inclusion_menu.choices
        choose["window_roi"].trigger()
        assert not model.draft.dirty
        choose["window_roi"].trigger()
        assert not model.draft.can_undo
        choose["window_roi"].trigger()
        assert model.window_roi.include
        assert model.window_roi.reason == "Keep"
        assert "Watch in repeat" in view.explorer.roi_items["R3"].toolTip(0)
        for scope in ("window_roi", "window", "roi", "recording"):
            choose[scope].trigger()
        assert "Excluded" in choose["window"].text()
        assert view.inclusion_button.menu() is view.inclusion_menu
        assert "Recording · Clock" in view.summary.text()
        assert "Check all" in view.explorer.recordings.currentItem().toolTip()
        view.undo_action.trigger()
        assert model.draft.current.include
        assert not model.roi.include
        view.redo_action.trigger()
        assert view.draft is not None
        assert not view.draft.current.include
        model.save()
        assert view.open_project(manufactured_project.path)
        restored = view.model
        assert restored is not None
        restored.select(recording_id="east", window_id="w2", roi_id="R3")
        assert restored.window.notes == "Check exposure"
        assert restored.window_roi.notes == "Watch in repeat"
        assert (
            restored.draft.exclusion_reason("w2", "R3")
            == "Clock; Flare; Shifted; Moved"
        )
        choose["recording"].trigger()
        # Neither the parent nor the sibling inherits the child's exclusion.
        for readout in ("ratio", "intensity"):
            for roi in ("R1", "R4"):
                assert restored.draft.measure("w1", roi, readout).result is not None
            assert restored.draft.measure("w1", "R3", readout).result is None
            assert restored.draft.measure("w2", "R4", readout).result is None
        choose["roi"].trigger()
        assert restored.draft.exclusion_reason("w1", "R3") is None
        assert restored.draft.exclusion_reason("w2", "R3") == "Flare; Moved"
        assert restored.roi.notes == "Left edge"
        restored.select(recording_id="north")
        app.processEvents()
        assert restored.draft.exclusion_reason("w2", "R3") is None
        assert restored.draft.current.notes == ""
    finally:
        view.close()
