"""Dialogs that collect an edit before passing it to the session API."""

from __future__ import annotations

from dataclasses import replace

from PySide6 import QtWidgets as W
from PySide6.QtGui import QAction

from oscarkit.model import Recording, Window
from oscarkit.session import Draft

from .preferences import TIME_UNITS


def dialog_buttons(dialog: W.QDialog) -> W.QDialogButtonBox:
    """Return the standard accept and cancel controls for an editing dialog."""
    buttons = W.QDialogButtonBox(
        W.QDialogButtonBox.StandardButton.Ok | W.QDialogButtonBox.StandardButton.Cancel
    )
    buttons.accepted.connect(dialog.accept)
    buttons.rejected.connect(dialog.reject)
    return buttons


def edit_window(
    parent: W.QWidget, draft: Draft, window: Window | None, unit: str = "s"
) -> tuple[Draft, str] | None:
    """Collect named bounds in source seconds and apply the validated edit."""
    dialog = W.QDialog(parent)
    dialog.setWindowTitle("Add window" if window is None else "Edit bounds")
    form = W.QFormLayout(dialog)
    times = draft.recording.timebase.time_s
    names = {w.window_id for w in draft.windows}
    n = 1
    while f"Window {n}" in names:
        n += 1
    name = W.QLineEdit(f"Window {n}" if window is None else window.window_id)
    name.setReadOnly(window is not None)
    factor = TIME_UNITS[unit]
    original_start = float(times[0]) if window is None else window.start_s
    original_end = float(times[-1]) if window is None else window.end_s
    start = W.QLineEdit(str(original_start / factor))
    end = W.QLineEdit(str(original_end / factor))

    def seconds(field: W.QLineEdit, value: float) -> float:
        # A note-only edit must keep the exact inclusive bound.
        typed = float(field.text())
        return value if typed == value / factor else typed * factor

    note = W.QLineEdit("" if window is None else window.notes)
    allow_crossing = W.QCheckBox("Allow crossing a protocol mark")
    allow_crossing.setChecked(window is not None and window.allow_mark_crossing)
    form.addRow("Window name", name)
    form.addRow(f"Start ({unit})", start)
    form.addRow(f"End ({unit})", end)
    form.addRow("Boundary note", note)
    form.addRow(allow_crossing)
    form.addRow(dialog_buttons(dialog))
    while dialog.exec() == W.QDialog.DialogCode.Accepted:
        try:
            window_id = name.text().strip()
            if window is None and window_id in names:
                raise ValueError("Give the new window a distinct name.")
            try:
                start_s, end_s = (
                    seconds(start, original_start),
                    seconds(end, original_end),
                )
            except ValueError as exc:
                raise ValueError(f"Enter the start and end in {unit}.") from exc
            original = window or Window(
                window_id=window_id, start_s=start_s, end_s=end_s
            )
            edited = draft.set_window(
                replace(
                    original,
                    start_s=start_s,
                    end_s=end_s,
                    notes=note.text().strip(),
                    allow_mark_crossing=allow_crossing.isChecked(),
                )
            )
        except ValueError as exc:
            W.QMessageBox.information(dialog, "Window bounds", str(exc))
        else:
            return edited, window_id
    return None


def reconcile_source(
    parent: W.QWidget, draft: Draft, recording: Recording
) -> Draft | None:
    """Show source changes and collect explicit matches before staging a re-import."""
    plan = draft.preview_reimport(recording)
    dialog = W.QDialog(parent)
    dialog.setWindowTitle("Re-import source")
    form = W.QFormLayout(dialog)
    form.addRow(W.QLabel(f"Replace the source with {recording.source.filename}?"))
    if plan.added:
        form.addRow(W.QLabel("New ROI labels: " + ", ".join(plan.added)))
    if plan.missing:
        form.addRow(W.QLabel("Missing ROI labels: " + ", ".join(plan.missing)))
    if plan.ambiguous:
        form.addRow(W.QLabel("ROI matches to confirm: " + ", ".join(plan.ambiguous)))
    choices = {}
    targets = sorted({column.roi_id for column in recording.columns})
    excluded = {e.roi_id for e in draft.exclusions}
    for roi in sorted(set(plan.missing) | set(plan.ambiguous)):
        choice = W.QComboBox()
        choice.addItem("Choose a match")
        for target in targets:
            choice.addItem(target, target)
        if roi not in excluded:
            choice.addItem("Accept removal")
        choices[roi] = choice
        form.addRow(f"Match {roi} to", choice)
    if plan.row_roles_need_confirmation:
        roles = dict(recording.source.selection.row_roles)
        summary = ", ".join(f"{row} ({role})" for row, role in roles.items())
        form.addRow(W.QLabel("Accept the row overrides for this file: " + summary))
    form.addRow(dialog_buttons(dialog))
    while dialog.exec() == W.QDialog.DialogCode.Accepted:
        try:
            if any(choice.currentIndex() == 0 for choice in choices.values()):
                raise ValueError("Choose how to match each listed ROI.")
            return draft.reimport_recording(
                recording,
                roi_mapping={
                    roi: choice.currentData() for roi, choice in choices.items()
                },
                confirm_row_roles=plan.row_roles_need_confirmation,
            )
        except ValueError as exc:
            W.QMessageBox.information(dialog, "Source reconciliation", str(exc))
    return None


class EventPointsDialog(W.QDialog):
    """Share the live display choices with the View menu."""

    def __init__(self, actions: dict[str, QAction], parent: W.QWidget) -> None:
        super().__init__(parent)
        self.setWindowTitle("Event points")
        layout = W.QVBoxLayout(self)
        label = W.QLabel(
            "Choose points for the selected ROI across windows. "
            "Hover over a point to see its measurements."
        )
        label.setWordWrap(True)
        layout.addWidget(label)
        self.checkboxes: dict[str, W.QCheckBox] = {}
        for title, keys in (
            ("Detectors", ("events", "peak", "plateau")),
            ("Points", ("maximum", "minimum", "up", "down", "censored")),
            ("Trace", ("detector",)),
        ):
            group = W.QGroupBox(title)
            inner = W.QVBoxLayout(group)
            for key in keys:
                action = actions[key]
                box = W.QCheckBox(action.text())
                box.setChecked(action.isChecked())
                box.toggled.connect(action.setChecked)
                action.toggled.connect(box.setChecked)
                self.checkboxes[key] = box
                inner.addWidget(box)
            layout.addWidget(group)
        buttons = W.QDialogButtonBox(W.QDialogButtonBox.StandardButton.Close)
        buttons.rejected.connect(self.close)
        layout.addWidget(buttons)
