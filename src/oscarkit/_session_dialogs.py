"""Dialogs that collect an edit before passing it to the session API."""

from __future__ import annotations

from dataclasses import replace

from PySide6 import QtWidgets as W

from oscarkit.model import Recording, Window
from oscarkit.session import Draft


def dialog_buttons(dialog: W.QDialog) -> W.QDialogButtonBox:
    """Return the standard accept and cancel controls for an editing dialog."""
    buttons = W.QDialogButtonBox(
        W.QDialogButtonBox.StandardButton.Ok | W.QDialogButtonBox.StandardButton.Cancel
    )
    buttons.accepted.connect(dialog.accept)
    buttons.rejected.connect(dialog.reject)
    return buttons


def edit_window(
    parent: W.QWidget, draft: Draft, window: Window | None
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
    start = W.QLineEdit(str(float(times[0]) if window is None else window.start_s))
    end = W.QLineEdit(str(float(times[-1]) if window is None else window.end_s))
    note = W.QLineEdit("" if window is None else window.note)
    allow_crossing = W.QCheckBox("Allow crossing a protocol mark")
    allow_crossing.setChecked(window is not None and window.allow_mark_crossing)
    form.addRow("Window name", name)
    form.addRow("Start (s)", start)
    form.addRow("End (s)", end)
    form.addRow("Boundary note", note)
    form.addRow(allow_crossing)
    form.addRow(dialog_buttons(dialog))
    while dialog.exec() == W.QDialog.DialogCode.Accepted:
        try:
            window_id = name.text().strip()
            if window is None and window_id in names:
                raise ValueError("Give the new window a distinct name.")
            try:
                start_s, end_s = float(start.text()), float(end.text())
            except ValueError as exc:
                raise ValueError("Enter the start and end in seconds.") from exc
            original = window or Window(
                window_id=window_id, start_s=start_s, end_s=end_s
            )
            edited = draft.set_window(
                replace(
                    original,
                    start_s=start_s,
                    end_s=end_s,
                    note=note.text().strip(),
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
        form.addRow(W.QLabel("New region labels: " + ", ".join(plan.added)))
    if plan.missing:
        form.addRow(W.QLabel("Missing region labels: " + ", ".join(plan.missing)))
    if plan.ambiguous:
        form.addRow(W.QLabel("Region matches to confirm: " + ", ".join(plan.ambiguous)))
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
                raise ValueError("Choose how to match each listed region.")
            return draft.reimport_recording(
                recording,
                region_mapping={
                    roi: choice.currentData() for roi, choice in choices.items()
                },
                confirm_row_roles=plan.row_roles_need_confirmation,
            )
        except ValueError as exc:
            W.QMessageBox.information(dialog, "Source reconciliation", str(exc))
    return None
