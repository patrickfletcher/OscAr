"""Review proposed ROI families across the project before applying any link."""

from PySide6 import QtWidgets as W

from oscarkit import Draft

from .subregions import suggestions


def assign_subregions(parent: W.QWidget, draft: Draft) -> dict[str, dict[str, str]]:
    """Select only clear proposals by default and preserve every existing link."""
    rows, warnings = suggestions(draft)
    dialog = W.QDialog(parent)
    dialog.setWindowTitle("Assign subregions")
    layout = W.QVBoxLayout(dialog)
    review = sum(bool(row.review) for row in rows)
    summary = W.QLabel(
        f"{len(rows) - review} suggested   ·   {review} need review   ·   "
        f"{sum(e.include for e in draft.recordings)} recordings checked"
    )
    layout.addWidget(summary)
    hint = W.QLabel(
        "Check each proposal. Ellipses estimate workbook shapes. The percentages "
        "show how much of each ROI overlaps. Pending ROIs stay out of features. "
        "Choose a parent only if you can verify it. Use ROI parent… on Traces "
        "to exclude an ambiguous ROI or correct a link."
        if rows
        else "No likely links found among unassigned ROIs. Check the map and your "
        "acquisition notes. Use ROI parent… on Traces for individual links."
    )
    hint.setWordWrap(True)
    layout.addWidget(hint)
    if warnings:
        layout.addWidget(
            W.QLabel("Missing or unusable shapes · check these ROIs separately")
        )
        details = W.QPlainTextEdit("\n".join(warnings))
        details.setReadOnly(True)
        details.setMaximumHeight(72)
        layout.addWidget(details)
    table = W.QTableWidget(len(rows), 5, dialog)
    table.setHorizontalHeaderLabels(
        ["Recording", "ROI", "Shape", "Check", "Parent · % of child / % of parent"]
    )
    table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
    table.setSelectionBehavior(W.QAbstractItemView.SelectionBehavior.SelectRows)
    table.verticalHeader().hide()
    table.setAlternatingRowColors(True)
    choices: list[W.QComboBox] = []
    for i, row in enumerate(rows):
        for j, text in enumerate(
            (row.recording, row.child, row.geometry, row.review or "Suggested")
        ):
            item = W.QTableWidgetItem(text)
            item.setToolTip(f"{text}\n{row.pending}" if row.pending else text)
            table.setItem(i, j, item)
        choice = W.QComboBox()
        choice.setAccessibleName(f"Parent of {row.child} in {row.recording}")
        choice.addItem("Pending · no features" if row.pending else "Keep top-level")
        choice.setToolTip(
            "\n".join(
                ([row.pending] if row.pending else [])
                + [
                    f"{c.parent} covers {c.coverage:.1%} of {row.child}. "
                    f"{row.child} covers {c.share:.1%} of {c.parent}."
                    for c in row.candidates
                ]
            )
        )
        for candidate in row.candidates:
            choice.addItem(
                f"{candidate.parent}  ·  "
                f"{candidate.coverage:.1%} / {candidate.share:.1%}",
                candidate.parent,
            )
        for key in row.manual:
            choice.addItem(f"{key} · manual", key)
        if not row.review:
            choice.setCurrentIndex(1)
        table.setCellWidget(i, 4, choice)
        choices.append(choice)
    header = table.horizontalHeader()
    header.setSectionResizeMode(0, W.QHeaderView.ResizeMode.Stretch)
    for col in [1, 2, 3]:
        header.setSectionResizeMode(col, W.QHeaderView.ResizeMode.ResizeToContents)
    table.setColumnWidth(4, 285)
    if rows:
        layout.addWidget(table, 1)
    else:
        table.hide()
    buttons = W.QDialogButtonBox(W.QDialogButtonBox.StandardButton.Cancel)
    apply = buttons.addButton("Apply", W.QDialogButtonBox.ButtonRole.AcceptRole)

    def count() -> None:
        n = sum(c.currentIndex() > 0 for c in choices)
        apply.setText(f"Apply {n} link{'s' if n != 1 else ''}")
        apply.setEnabled(n > 0)

    for choice in choices:
        choice.currentIndexChanged.connect(count)
    count()
    buttons.accepted.connect(dialog.accept)
    buttons.rejected.connect(dialog.reject)
    layout.addWidget(buttons)
    dialog.resize(790, min(500, 195 + 31 * len(rows)))
    updates: dict[str, dict[str, str]] = {}
    try:
        if dialog.exec() == W.QDialog.DialogCode.Accepted:
            for row, choice in zip(rows, choices, strict=True):
                if proposal := choice.currentData():
                    updates.setdefault(row.recording, {})[row.child] = proposal
    finally:
        dialog.deleteLater()
    return updates
