"""Review the input decisions retained with each recording."""

from collections import Counter

from PySide6 import QtWidgets as W

from oscarkit import Draft, Recording


def import_summary(draft: Draft) -> str:
    """Lead with consequences that can change which samples are measured."""
    records = [entry.recording for entry in draft.recordings]
    resets = sum(rec.source.reset_row is not None for rec in records)
    counts = Counter(i.kind for rec in records for i in rec.import_issues or ())
    labels = {
        "nonnumeric_signal": "Signal cells stored as missing",
        "unmapped_column": "Columns left out",
        "odd_trailing_step": "Unusual final steps kept",
        "local_roi": "Local ROI names assigned",
    }
    parts = [f"{label} · {counts[key]}" for key, label in labels.items() if counts[key]]
    if resets:
        parts.insert(0, f"Clock resets · {resets}. Earlier rows were left out.")
    rounded = sum(rec.timebase.uses_rounded_interval for rec in records)
    if rounded:
        parts.append(f"Check earlier sampling intervals · {rounded}")
    missing = sum(rec.import_issues is None for rec in records)
    if missing:
        parts.append(f"No issue report · {missing}")
    return "    ".join(parts) or "No import issues reported."


def interval_text(rec: Recording) -> str:
    """Show how the recording got the value used in its measurements."""
    axis = rec.timebase
    origin = "estimated" if axis.declared_interval_s is None else "entered"
    if axis.uses_rounded_interval:
        origin = "earlier rounded estimate · check Edit → Sampling interval…"
    return f"Sampling interval · {axis.sampling_interval_s} s ({origin})"


def _details(rec: Recording) -> str:
    source = rec.source
    selected = source.selection
    lines = [
        f"{rec.recording_id}  ·  {source.filename}",
        interval_text(rec),
        f"Samples · {len(source.sample_rows)}    Protocol marks · {len(rec.marks)}",
    ]
    if source.sheet:
        lines.append(f"Sheet · {source.sheet}")
    if source.reset_row is not None:
        lines.append(
            f"Clock restarts at row {source.reset_row}. Earlier rows were left out."
        )
    names = {"mark": "Protocol mark", "sample": "Sample"}
    for label, role in (
        ("Time only", selected.time_only),
        ("Numeric marker", selected.numeric_marker),
    ):
        if role != "ask":
            lines.append(f"{label} · {names[role]}")
    for row, override in selected.row_roles:
        lines.append(f"Override at row {row} · {names[override]}")
    for mark in rec.marks:
        lines.append(
            f"Protocol mark · row {mark.source_row} · {mark.time_s:g} s  {mark.label}"
        )
    if rec.import_issues is None:
        lines.append("Issue report unavailable for this input.")
    elif not rec.import_issues:
        lines.append("No import issues reported.")
    else:
        for issue in rec.import_issues:
            if issue.kind == "clock_reset":
                continue
            location = f"Row {issue.row}" if issue.row else ""
            if issue.column:
                location += f", column {issue.column}"
            lines.append(f"{location} · {issue.message}")
    return "\n".join(lines)


def show_report(parent: W.QWidget, draft: Draft) -> None:
    """Show a copyable report even after the original files have moved."""
    dialog = W.QDialog(parent)
    dialog.setWindowTitle("Import report")
    layout = W.QVBoxLayout(dialog)
    heading = W.QLabel(import_summary(draft))
    heading.setWordWrap(True)
    layout.addWidget(heading)
    lookup = W.QComboBox()
    lookup.setAccessibleName("Recording")
    lookup.addItem("All recordings")
    lookup.addItems([entry.recording.recording_id for entry in draft.recordings])
    layout.addWidget(lookup)
    details = W.QPlainTextEdit()
    details.setReadOnly(True)

    def display(index: int) -> None:
        selected = draft.recordings if not index else (draft.recordings[index - 1],)
        details.setPlainText(
            "\n\n".join(_details(entry.recording) for entry in selected)
        )

    lookup.currentIndexChanged.connect(display)
    display(0)
    layout.addWidget(details)
    buttons = W.QDialogButtonBox(W.QDialogButtonBox.StandardButton.Close)
    buttons.rejected.connect(dialog.reject)
    layout.addWidget(buttons)
    dialog.resize(660, 420)
    dialog.exec()
    dialog.deleteLater()
