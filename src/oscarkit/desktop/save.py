"""Review one immutable snapshot and publish it off the GUI thread."""

from pathlib import Path
from typing import override

from PySide6 import QtWidgets as W
from PySide6.QtCore import Qt, QThread, Slot
from PySide6.QtGui import QAction

from oscarkit import Draft, PendingChange, Project


class SaveButton(W.QPushButton):
    """Keep the state of the whole draft visible on every tab."""

    def __init__(self, action: QAction) -> None:
        super().__init__()
        self.setToolTip("Review changes and save the project")
        # A mouse click must let Save validate pending text before focus changes.
        self.setFocusPolicy(Qt.FocusPolicy.TabFocus)
        self.clicked.connect(action.trigger)
        action.enabledChanged.connect(self.setEnabled)

    def display(self, draft: Draft | None, *, pending: bool, preview: bool) -> None:
        """Distinguish a new import, applied changes and a clean saved project."""
        self.setVisible(draft is not None)
        if draft is None:
            return
        changed = pending or draft.dirty
        if changed:
            label = "Save changes"
        elif preview:
            label = "Settings preview"
        else:
            label = "Saved" if draft.base_revision else "Save project…"
        if self.text() != label:
            self.setText(label)
            self.setStyleSheet(
                "QPushButton:enabled { background-color: palette(highlight); "
                "color: palette(highlighted-text); font-weight: bold; "
                "border: 1px solid palette(highlight); border-radius: 3px; "
                "padding: 3px 9px; }"
                if changed
                else ""
            )


class _Write(QThread):
    """Keep disk verification and the complete transaction on a worker."""

    def __init__(self, draft: Draft, path: Path, project: Project | None) -> None:
        super().__init__()
        self.draft = draft
        self.path = path
        self.project = project
        self.error: Exception | None = None

    @override
    def run(self) -> None:
        try:
            if self.project is None:
                self.project = Project.create(self.path, self.draft)
            else:
                self.project.save(self.draft)
        except Exception as exc:
            self.error = exc


class SaveDialog(W.QDialog):
    """Protect the reviewed draft while allowing the main event loop to run."""

    def __init__(
        self, parent: W.QWidget, draft: Draft, path: Path, project: Project | None
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle("Save project")
        self.worker = _Write(draft, path, project)
        self.worker.finished.connect(self._finished, Qt.ConnectionType.QueuedConnection)
        self.writing = False
        layout = W.QVBoxLayout(self)
        self.destination = W.QLabel()
        self.destination.setTextFormat(Qt.TextFormat.PlainText)
        self.destination.setWordWrap(True)
        self.destination.setText(str(path))
        layout.addWidget(self.destination)
        changes = draft.pending_changes()
        rows = []
        if project is None:
            for entry in draft.recordings:
                rec = entry.recording
                names = ", ".join(rec.raw_filenames) or "Normalized samples only"
                rows.append(
                    PendingChange(rec.recording_id, "Recording", "Inputs", "", names)
                )
        rows.extend(changes)
        label = "New project" if project is None else "Project"
        self.message = W.QLabel(
            f"{label}   ·   Recordings {len(draft.recordings)}"
            f"   ·   Changed fields {len(changes)}"
        )
        layout.addWidget(self.message)
        self.table = W.QTableWidget(len(rows), 5)
        table = self.table
        table.setHorizontalHeaderLabels(
            ["Recording", "Scope", "Field", "Before", "After"]
        )
        table.verticalHeader().hide()
        table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        table.setSelectionBehavior(W.QAbstractItemView.SelectionBehavior.SelectRows)
        table.setAlternatingRowColors(True)
        table.horizontalHeader().setSectionResizeMode(W.QHeaderView.ResizeMode.Stretch)
        for i, row in enumerate(rows):
            for j, value in enumerate(
                (row.recording_id or "All", row.scope, row.field, row.before, row.after)
            ):
                item = W.QTableWidgetItem(value)
                item.setToolTip(value)
                table.setItem(i, j, item)
        layout.addWidget(table)
        if project is None and any(e.recording.raw_filenames for e in draft.recordings):
            message = (
                "The new project keeps read-only copies of the listed input files."
            )
            if draft.base_revision is not None:
                message += " Earlier versions stay in the original project."
            hint = W.QLabel(message)
            hint.setWordWrap(True)
            layout.addWidget(hint)
        self.progress = W.QProgressBar()
        self.progress.setRange(0, 0)
        self.progress.hide()
        layout.addWidget(self.progress)
        buttons = W.QDialogButtonBox.StandardButton
        self.buttons = W.QDialogButtonBox(buttons.Save | buttons.Cancel)
        self.buttons.accepted.connect(self._start)
        self.buttons.rejected.connect(self.reject)
        layout.addWidget(self.buttons)
        self.resize(860, min(550, 205 + 32 * len(rows)))
        layout.activate()
        table.resizeRowsToContents()

    @Slot()
    def _start(self) -> None:
        self.writing = True
        self.buttons.setEnabled(False)
        self.message.setText("Checking files and saving the project…")
        self.progress.show()
        self.worker.start()

    @override
    def reject(self) -> None:
        # A running transaction cannot be canceled halfway through a save.
        if not self.writing:
            super().reject()

    @Slot()
    def _finished(self) -> None:
        self.worker.wait()
        self.writing = False
        self.accept()

    def save(self) -> Project | None:
        """Return the saved project, or leave the caller's draft intact."""
        try:
            if self.exec() != W.QDialog.DialogCode.Accepted:
                return None
            if self.worker.error is not None:
                raise self.worker.error
            return self.worker.project
        finally:
            self.deleteLater()
