"""Edit one inclusion decision and its note for the current selection."""

from dataclasses import replace
from typing import Protocol

from PySide6 import QtWidgets as W
from PySide6.QtCore import Qt, Signal

from oscarkit import Draft

from .dialogs import dialog_buttons
from .model import InspectorModel

SCOPES = {
    "recording": "Recording",
    "window": "Window",
    "roi": "ROI throughout recording",
    "window_roi": "ROI in this window",
}


def exclusion_text(scopes: tuple[tuple[str, str], ...]) -> str:
    """Name each excluded scope with the reason the researcher entered."""
    return "Excluded · " + "; ".join(
        f"{SCOPES[scope]} · {reason}" for scope, reason in scopes
    )


class InclusionMenu(W.QMenu):
    """Show each decision independently, including those hidden by another exclusion."""

    requested = Signal(str)

    def __init__(self, parent: W.QWidget) -> None:
        super().__init__("Inclusion and notes", parent)
        self.choices = {key: self.addAction(label) for key, label in SCOPES.items()}
        for key, action in self.choices.items():
            action.setData(key)
            action.triggered.connect(
                lambda checked=False, scope=key: self.requested.emit(scope)
            )
        self.addSeparator()
        self.samples = self.addAction("Sample exclusions…")

    def display(self, model: InspectorModel) -> None:
        """Show the decisions for the currently selected recording, window and ROI."""
        for key, row in _decisions(model).items():
            state = "Included" if row.include else "Excluded"
            note = " · Note" if row.notes else ""
            self.choices[key].setText(f"{SCOPES[key]} · {state}{note}…")


class _Decision(Protocol):
    @property
    def include(self) -> bool: ...
    @property
    def reason(self) -> str: ...
    @property
    def notes(self) -> str: ...


def _decisions(model: InspectorModel) -> dict[str, _Decision]:
    return {
        "recording": model.draft.current,
        "window": model.window,
        "roi": model.roi,
        "window_roi": model.window_roi,
    }


def edit_inclusion(
    parent: W.QWidget, model: InspectorModel, scope: str
) -> Draft | None:
    """Keep the target fixed while the researcher edits its reason and notes."""
    draft, s = model.draft, model.selection
    row = _decisions(model)[scope]
    target = {
        "recording": "All windows and ROIs",
        "window": f"Window {s.window_id} · all ROIs",
        "roi": f"ROI {s.roi_id} · all windows",
        "window_roi": f"ROI {s.roi_id} · window {s.window_id} only",
    }[scope]
    dialog = W.QDialog(parent)
    dialog.setWindowTitle(SCOPES[scope])
    form = W.QFormLayout(dialog)
    context = W.QLabel()
    context.setTextFormat(Qt.TextFormat.PlainText)
    context.setWordWrap(True)
    context.setMinimumWidth(380)
    context.setText(f"Recording {s.recording_id}\n{target} · all readouts")
    form.addRow(context)
    include = W.QCheckBox("Include in measurements")
    include.setChecked(row.include)
    form.addRow(include)
    reason = W.QLineEdit(row.reason)
    form.addRow("Exclusion reason", reason)
    notes = W.QPlainTextEdit(row.notes)
    original_text = notes.toPlainText()
    notes.setTabChangesFocus(True)
    notes.setMaximumHeight(92)
    form.addRow("Notes", notes)
    other = [
        SCOPES[name]
        for name, _ in draft.current.exclusion_scopes(model.window, s.roi_id)
        if scope != name
    ]
    if other:
        hint = W.QLabel()
        hint.setWordWrap(True)
        hint.setText("Still excluded by " + ", ".join(other) + ".")
        form.addRow(hint)
    buttons = dialog_buttons(dialog)
    form.addRow(buttons)

    def update() -> None:
        reason.setEnabled(not include.isChecked())
        reason.setPlaceholderText("" if include.isChecked() else "Required")
        buttons.button(W.QDialogButtonBox.StandardButton.Ok).setEnabled(
            include.isChecked() or bool(reason.text().strip())
        )

    include.toggled.connect(update)
    reason.textChanged.connect(update)
    update()
    try:
        while dialog.exec() == W.QDialog.DialogCode.Accepted:
            keep = include.isChecked()
            # Included rows can already have a reason. A note edit leaves it
            # alone. Clear an exclusion reason only when restoring this scope.
            why = reason.text()
            if keep:
                why = row.reason if row.include else ""
            elif why != row.reason:
                why = why.strip()
            text = notes.toPlainText()
            if text == original_text:
                text = row.notes
            if (keep, why, text) == (row.include, row.reason, row.notes):
                return None
            try:
                if scope == "recording":
                    return draft.set_recording(include=keep, reason=why, notes=text)
                if scope == "window":
                    return draft.set_window(
                        replace(model.window, include=keep, reason=why, notes=text)
                    )
                if scope == "roi":
                    return draft.set_roi(
                        replace(model.roi, include=keep, reason=why, notes=text)
                    )
                return draft.set_window_roi(
                    replace(model.window_roi, include=keep, reason=why, notes=text)
                )
            except ValueError as exc:
                W.QMessageBox.information(dialog, dialog.windowTitle(), str(exc))
        return None
    finally:
        dialog.deleteLater()
