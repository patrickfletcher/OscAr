"""Dialogs that collect an edit before passing it to the session API."""

from __future__ import annotations

from dataclasses import replace

from PySide6 import QtWidgets as W
from PySide6.QtGui import QAction

from oscarkit.model import Recording, Window
from oscarkit.session import Draft

from .preferences import TIME_UNITS, time_text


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
    dialog.setWindowTitle("Add window" if window is None else "Edit window")
    form = W.QFormLayout(dialog)
    names = {w.window_id for w in draft.windows}
    n = 1
    while f"W{n}" in names:
        n += 1
    name = W.QLineEdit(f"W{n}" if window is None else window.window_id)
    name.setReadOnly(window is not None)
    factor = TIME_UNITS[unit]
    if window is None:
        unused = draft.unused_bounds()
        if unused is None:
            return None
        original_start, original_end = unused
    else:
        original_start, original_end = window.start_s, window.end_s
    start = W.QLineEdit(str(original_start / factor))
    end = W.QLineEdit(str(original_end / factor))

    def seconds(field: W.QLineEdit, value: float) -> float:
        # A note-only edit must keep the exact inclusive bound.
        typed = float(field.text())
        return value if typed == value / factor else typed * factor

    note = W.QLineEdit("" if window is None else window.notes)
    allow_crossing = W.QCheckBox("Allow crossing a protocol mark")
    allow_crossing.setChecked(window is not None and window.allow_mark_crossing)
    form.addRow("Window ID", name)
    form.addRow(f"Start ({unit})", start)
    form.addRow(f"End ({unit})", end)
    form.addRow(allow_crossing)
    note_label = W.QLabel("Boundary note")
    required = "Boundary note (required)"
    note_label.setMinimumWidth(note_label.fontMetrics().horizontalAdvance(required))
    note_label.setBuddy(note)
    form.addRow(note_label, note)
    hint = W.QLabel()
    hint.setWordWrap(True)
    hint.setMinimumWidth(330)
    form.addRow(hint)
    condition = W.QLineEdit(window.condition if window else "")
    condition.setAccessibleName("Condition")
    form.addRow("Condition (optional)", condition)
    exclude = W.QCheckBox("Exclude window for all ROIs and readouts")
    exclude.setChecked(window is not None and not window.include)
    form.addRow(exclude)
    reason = W.QLineEdit(window.reason if window else "")
    reason.setAccessibleName("Window exclusion reason")
    form.addRow("Exclusion reason (required)", reason)
    buttons = dialog_buttons(dialog)
    form.addRow(buttons)

    def update_form() -> None:
        # Explain the draft's rule before submission. A mark exactly at
        # either bound is outside the open interval that requires a note.
        try:
            left = seconds(start, original_start)
            right = seconds(end, original_end)
        except ValueError:
            mark = None
        else:
            mark = next(
                (m for m in draft.recording.marks if left < m.time_s < right), None
            )
        note_label.setText(required if mark else "Boundary note")
        allowed = allow_crossing.isChecked()
        ready = allowed and bool(note.text().strip())
        if mark:
            if ready:
                message = "The window includes your note."
            elif allowed:
                message = "Enter a boundary note to explain the crossing."
            else:
                message = "Allow crossing and add a note, or change the bounds."
            hint.setText(f"Protocol mark at {time_text(mark.time_s, unit)}. {message}")
        elif allowed and not ready:
            hint.setText("Enter a boundary note before dragging an edge past a mark.")
        else:
            hint.clear()
        hint.setVisible(bool(hint.text()))
        form.setRowVisible(reason, exclude.isChecked())
        buttons.button(W.QDialogButtonBox.StandardButton.Ok).setEnabled(
            (mark is None or ready)
            and (not exclude.isChecked() or bool(reason.text().strip()))
        )

    for field in (start, end, note, reason):
        field.textChanged.connect(update_form)
    exclude.toggled.connect(update_form)
    allow_crossing.toggled.connect(update_form)
    update_form()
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
                    condition=condition.text().strip(),
                    include=not exclude.isChecked(),
                    reason=(
                        reason.text().strip()
                        if exclude.isChecked()
                        else original.reason
                        if original.include
                        else ""
                    ),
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
    if draft.recording.roi_outlines is not None:
        form.addRow(
            W.QLabel(
                "The attached ROI outlines must match the new workbook.\n"
                "Use File → Remove ROI outlines first if the geometry changed."
            )
        )
    if plan.added:
        form.addRow(W.QLabel("New ROI labels: " + ", ".join(plan.added)))
    if plan.missing:
        form.addRow(W.QLabel("Missing ROI labels: " + ", ".join(plan.missing)))
    if plan.ambiguous:
        form.addRow(W.QLabel("ROI matches to confirm: " + ", ".join(plan.ambiguous)))
    choices = {}
    targets = sorted({column.roi_id for column in recording.columns})
    # Re-import needs a target for local notes as well as exclusions.
    local = {row.roi_id for row in draft.current.window_rois}
    for roi in sorted(set(plan.missing) | set(plan.ambiguous)):
        choice = W.QComboBox()
        choice.addItem("Choose a match")
        for target in targets:
            choice.addItem(target, target)
        if roi not in local:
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
        label = W.QLabel()
        label.setWordWrap(True)
        layout.addWidget(label)

        def describe(visible: bool) -> None:
            label.setText(
                "Choose points for the selected ROI across windows. "
                "Hover over a point to see its measurements."
                if visible
                else "Points are hidden. Turn on Show points to see your choices."
            )

        describe(actions["events"].isChecked())
        actions["events"].toggled.connect(describe)
        self.checkboxes: dict[str, W.QCheckBox] = {}
        for title, keys in (
            ("Detectors", ("peak", "plateau")),
            ("Points", ("maximum", "minimum", "up", "down", "censored")),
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
