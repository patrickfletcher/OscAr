"""Background exports retain their original recording or saved revision."""

import os
import threading
from pathlib import Path

import pytest
from tests.desktop.exporting import finish_export

from oscarkit import Draft, Project
from oscarkit.desktop.model import SynchronousCompute


def test_export_uses_saved_revision_during_navigation(
    tmp_path: Path, manufactured_project: Project, monkeypatch: pytest.MonkeyPatch
) -> None:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W

    from oscarkit.desktop import Inspector

    app = W.QApplication.instance() or W.QApplication([])
    view = Inspector(SynchronousCompute())
    started = threading.Event()
    release = threading.Event()
    failures = []
    calls = []
    destination = tmp_path / "background"
    direct = manufactured_project.export(tmp_path / "direct")
    export = Project.export

    def controlled(
        project: Project, folder: Path, *, draft: Draft, include_workbook: bool
    ) -> Path:
        calls.append(threading.get_ident())
        started.set()
        assert release.wait(10)
        if len(calls) > 1:
            raise OSError("No space left")
        return export(project, folder, draft=draft, include_workbook=include_workbook)

    monkeypatch.setattr(Project, "export", controlled)
    monkeypatch.setattr(
        W.QFileDialog, "getExistingDirectory", lambda *_: str(destination)
    )
    monkeypatch.setattr(
        W.QMessageBox, "warning", lambda _, title, msg: failures.append((title, msg))
    )
    monkeypatch.setattr(
        W.QMessageBox, "question", lambda *_: W.QMessageBox.StandardButton.Discard
    )
    try:
        assert view.open_project(manufactured_project.path)
        model = view.model
        assert model is not None
        revision = model.draft.base_revision
        assert revision
        view.show()
        view.export_action.trigger()
        assert started.wait(5)
        assert revision[:10] in view.export_progress.text()
        assert not view.export_action.isEnabled()
        assert not view.close()
        assert not view.save_project()
        selection = model.selection
        other = next(
            d.recording.recording_id
            for d in model.draft.recordings
            if d.recording.recording_id != selection.recording_id
        )
        model.select(recording_id=other)
        model.apply(lambda d: d.set_recording(include=True, notes="New note"))
        app.processEvents()
        assert model.selection.recording_id == other
        assert not view.save_action.isEnabled()
        assert bool(view.exporter.busy)
        release.set()
        finish_export(view)
        assert not failures
        assert not view.exporter.busy
        assert view.save_action.isEnabled()
        assert calls[0] != threading.get_ident()
        (saved,) = destination.iterdir()
        assert str(saved) in view.statusBar().currentMessage()
        assert str(saved) in view.statusBar().toolTip()

        def files(folder: Path) -> dict[Path, bytes]:
            return {
                p.relative_to(folder): p.read_bytes()
                for p in folder.rglob("*")
                if p.is_file()
            }

        # Same CSV tables, manifest and project copy as the direct export,
        # even though the open draft now contains a new note.
        assert files(saved) == files(direct)
        model.undo()
        assert view.export_action.isEnabled()
        view.export_action.trigger()
        finish_export(view)
        assert not view.exporter.busy
        assert view.export_action.isEnabled()
        assert "No space left" in failures[0][1]
        assert revision[:10] in failures[0][1]
        assert list(destination.iterdir()) == [saved]
    finally:
        release.set()
        view.close()
        app.processEvents()
