"""Dialogs that collect an edit before passing it to the session API."""

from __future__ import annotations

from dataclasses import replace

from PySide6 import QtWidgets as W
from PySide6.QtCore import Qt
from PySide6.QtGui import QAction

from oscarkit import Roi, RoiBounds
from oscarkit.model import Recording, Window
from oscarkit.session import Draft

from .metadata import TermEdit
from .preferences import TIME_UNITS
from .roi_review import encloses, possible_parents
from .window_edit import with_marks


def dialog_buttons(dialog: W.QDialog) -> W.QDialogButtonBox:
    """Return the standard accept and cancel controls for an editing dialog."""
    buttons = W.QDialogButtonBox(
        W.QDialogButtonBox.StandardButton.Ok | W.QDialogButtonBox.StandardButton.Cancel
    )
    buttons.accepted.connect(dialog.accept)
    buttons.rejected.connect(dialog.reject)
    return buttons


def edit_parent(
    parent: W.QWidget, draft: Draft, roi: Roi, boxes: tuple[RoiBounds, ...]
) -> Roi | None:
    """Keep the current decision selected, even when several boxes enclose this ROI."""
    dialog = W.QDialog(parent)
    dialog.setWindowTitle("ROI parent")
    layout = W.QVBoxLayout(dialog)
    bounds = {b.roi_id: b for b in boxes}
    selected = bounds.get(roi.roi_id)
    unresolved = draft.current.pending_roi_parents
    pending = unresolved.get(roi.roi_id)

    def describe(item: Roi) -> str:
        label = item.roi_id
        if item.label and item.label != label:
            label += f" · {item.label}"
        if box := bounds.get(item.roi_id):
            label += f" · {box.width_px} by {box.height_px} px"
            if selected and encloses(box, selected):
                label += " · enclosing box"
        return label

    title = W.QLabel()
    title.setTextFormat(Qt.TextFormat.PlainText)
    title.setText(f"{draft.recording.recording_id} · {describe(roi)} · all windows")
    title.setWordWrap(True)
    layout.addWidget(title)
    help_text = W.QLabel(
        f"{pending}. This ROI stays out of features until you assign a parent. "
        "If you cannot verify the parent, exclude the ROI for all windows."
        if pending
        else "Choose a parent only if this ROI is a subregion. Check the recording "
        "or your notes. An enclosing box alone cannot establish a parent."
    )
    help_text.setWordWrap(True)
    layout.addWidget(help_text)
    choices = W.QComboBox()
    choices.setAccessibleName("Parent ROI")
    choices.addItem("Pending · no features" if pending else "No parent · top level")
    if pending:
        choices.addItem("Exclude ROI · ambiguous parent")
    for other in possible_parents(draft.current.rois, roi.roi_id):
        if other.roi_id not in unresolved:
            choices.addItem(describe(other), other.roi_id)
    if roi.parent_id:
        choices.setCurrentIndex(choices.findData(roi.parent_id))
    layout.addWidget(choices)
    layout.addWidget(dialog_buttons(dialog))
    dialog.resize(420, dialog.sizeHint().height())
    try:
        if not dialog.exec():
            return None
        if pending and choices.currentIndex() == 1:
            return replace(roi, include=False, reason="Ambiguous ROI parent.")
        if choices.currentData() != roi.parent_id:
            return replace(roi, parent_id=choices.currentData())
        return None
    finally:
        dialog.deleteLater()


def add_window(parent: W.QWidget, draft: Draft, unit: str) -> tuple[Draft, str] | None:
    """Offer the first unused stretch without changing an existing window."""
    unused = draft.unused_bounds()
    if unused is None:
        return None
    dialog = W.QDialog(parent)
    dialog.setWindowTitle("Add window")
    form = W.QFormLayout(dialog)
    names = {w.window_id for w in draft.windows}
    n = 1
    while f"W{n}" in names:
        n += 1
    name = W.QLineEdit(f"W{n}")
    condition = TermEdit()
    condition.setAccessibleName("Condition")
    condition.suggest_conditions(draft)
    factor = TIME_UNITS[unit]
    start = W.QLineEdit(str(unused[0] / factor))
    end = W.QLineEdit(str(unused[1] / factor))
    form.addRow("Window ID", name)
    form.addRow("Condition", condition)
    form.addRow(f"Start ({unit})", start)
    form.addRow(f"End ({unit})", end)
    form.addRow(dialog_buttons(dialog))

    def seconds(field: W.QLineEdit, value: float) -> float:
        # Preserve the exact inclusive bound through display unit conversion.
        try:
            typed = float(field.text())
        except ValueError as exc:
            raise ValueError(f"Enter the start and end in {unit}.") from exc
        return value if typed == value / factor else typed * factor

    try:
        while dialog.exec() == W.QDialog.DialogCode.Accepted:
            try:
                window_id = name.text().strip()
                if window_id in names:
                    raise ValueError("Give the new window a distinct name.")
                window = Window(
                    window_id=window_id,
                    start_s=seconds(start, unused[0]),
                    end_s=seconds(end, unused[1]),
                    condition=condition.text().strip(),
                )
                return draft.set_window(with_marks(draft, window)), window_id
            except ValueError as exc:
                W.QMessageBox.information(dialog, "Add window", str(exc))
        return None
    finally:
        dialog.deleteLater()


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
        self.setWindowTitle("Point types")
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
