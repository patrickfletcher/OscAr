"""Check incoming recordings before starting or extending a project."""

import hashlib
from collections import Counter
from dataclasses import dataclass, replace
from pathlib import Path

from PySide6 import QtWidgets as W
from PySide6.QtCore import QSignalBlocker, Qt

from oscarkit import Draft, Recording, read_roi_outlines, resolve_roi_bounds
from oscarkit.io import ImportIssue, LayoutOptions, reimport_channel_keys

from .dialogs import dialog_buttons
from .readouts import start_project
from .sources import PendingRows, read_path, recording_id, resolve_rows


@dataclass(frozen=True, slots=True)
class _Choice:
    directory: Path
    include: W.QTableWidgetItem
    workbook: W.QComboBox
    outlines: W.QComboBox


def _files(directory: Path) -> tuple[list[Path], list[Path]]:
    """Ignore image data and collapse only byte-identical region files."""
    workbooks = []
    candidates = []
    for path in sorted(directory.iterdir()):
        suffix = path.suffix.lower()
        if (
            suffix not in {".xls", ".xlsx", ".rgn"}
            or path.name.startswith("~$")
            or not path.is_file()
        ):
            continue
        if suffix == ".rgn":
            candidates.append(path)
        else:
            workbooks.append(path)
    if not workbooks or len(candidates) <= 1:
        return workbooks, candidates
    outlines: dict[bytes, Path] = {}
    for path in candidates:
        with path.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").digest()
        outlines.setdefault(digest, path)
    return workbooks, list(outlines.values())


def _select_workbooks(dialog: W.QDialog, root: Path) -> list[tuple[Path, Path | None]]:
    """Use one file per recording. No sidecar or directory traversal is needed."""
    books = sorted(
        path
        for path in root.iterdir()
        if path.suffix.lower() in {".xls", ".xlsx"}
        and not path.name.startswith("~$")
        and path.is_file()
    )
    if not books:
        raise ValueError(
            "No Excel workbooks in this folder. For one folder per recording, "
            "choose File → New project from acquisition folders…"
        )
    dialog.setWindowTitle("New project from Excel workbooks")
    layout = W.QVBoxLayout(dialog)
    hint = W.QLabel(
        "Each checked workbook becomes a separate recording. "
        "OscarKit reads ROI information from the workbook headings. "
        "Review the import and choose where to save before opening the project."
    )
    hint.setWordWrap(True)
    layout.addWidget(hint)
    table = W.QTableWidget(len(books), 2)
    table.setHorizontalHeaderLabels(["Workbook", "Recording ID"])
    table.horizontalHeader().setSectionResizeMode(W.QHeaderView.ResizeMode.Stretch)
    table.verticalHeader().hide()
    table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
    layout.addWidget(table)
    items = []
    for row, path in enumerate(books):
        item = W.QTableWidgetItem(path.name)
        item.setCheckState(Qt.CheckState.Checked)
        table.setItem(row, 0, item)
        table.setItem(row, 1, W.QTableWidgetItem(recording_id(path)))
        items.append(item)
    controls = W.QHBoxLayout()
    layout.addLayout(controls)
    summary = W.QLabel()
    buttons = dialog_buttons(dialog)

    def update() -> None:
        ids = [
            recording_id(path).casefold()
            for path, item in zip(books, items, strict=True)
            if item.checkState() == Qt.CheckState.Checked
        ]
        unique = len(set(ids)) == len(ids)
        summary.setText(
            f"{len(ids)} of {len(books)} selected"
            if unique
            else "Select only one workbook per recording ID."
        )
        buttons.button(W.QDialogButtonBox.StandardButton.Ok).setEnabled(
            bool(ids) and unique
        )

    def check_all(checked: bool) -> None:
        with QSignalBlocker(table):
            for item in items:
                item.setCheckState(
                    Qt.CheckState.Checked if checked else Qt.CheckState.Unchecked
                )
        update()

    for text, value in (("Select all", True), ("Clear all", False)):
        button = W.QPushButton(text)
        button.clicked.connect(lambda _, v=value: check_all(v))
        controls.addWidget(button)
    controls.addWidget(summary, 1)
    controls.addWidget(buttons)
    table.itemChanged.connect(update)
    update()
    dialog.resize(650, min(530, 156 + 35 * len(books)))
    if dialog.exec() != W.QDialog.DialogCode.Accepted:
        return []
    return [
        (path, None)
        for path, item in zip(books, items, strict=True)
        if item.checkState() == Qt.CheckState.Checked
    ]


def _select_files(dialog: W.QDialog, root: Path) -> list[tuple[Path, Path | None]]:
    dialog.setWindowTitle("New project from acquisition folders")
    layout = W.QVBoxLayout(dialog)
    info = W.QLabel(
        "Check that each workbook and ROI file come from the same acquisition. "
        "Each checked folder becomes one recording. Identical ROI files appear once. "
        "Choose Workbook only to skip an outline file."
    )
    info.setWordWrap(True)
    layout.addWidget(info)
    table = W.QTableWidget(0, 3)
    table.setHorizontalHeaderLabels(["Recording folder", "Workbook", "ROI outlines"])
    table.horizontalHeader().setSectionResizeMode(W.QHeaderView.ResizeMode.Stretch)
    table.verticalHeader().hide()
    table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
    layout.addWidget(table)
    choices = []
    folders = [
        root,
        *sorted(p for p in root.iterdir() if p.is_dir() and not p.is_symlink()),
    ]
    for directory in folders:
        workbooks, regions = _files(directory)
        if not workbooks:
            continue
        row = table.rowCount()
        table.insertRow(row)
        item = W.QTableWidgetItem(directory.name)
        item.setToolTip(str(directory))
        item.setCheckState(Qt.CheckState.Checked)
        table.setItem(row, 0, item)
        book, outlines = W.QComboBox(), W.QComboBox()
        for col, (combo, files, label) in enumerate(
            [(book, workbooks, "Workbook"), (outlines, regions, "ROI outlines")], 1
        ):
            combo.setAccessibleName(f"{directory.name} {label}")
            if len(files) > 1:
                combo.addItem("Choose…")
            for path in files:
                combo.addItem(path.name, path.name)
            table.setCellWidget(row, col, combo)
        outlines.addItem("Workbook only", "")
        choices.append(_Choice(directory, item, book, outlines))
    if not choices:
        raise ValueError(
            "No Excel workbooks found in this folder or its immediate subfolders."
        )
    layout.addWidget(dialog_buttons(dialog))
    dialog.resize(720, min(530, 165 + 35 * len(choices)))
    while dialog.exec() == W.QDialog.DialogCode.Accepted:
        selected = []
        for choice in choices:
            if choice.include.checkState() != Qt.CheckState.Checked:
                continue
            name, region = choice.workbook.currentData(), choice.outlines.currentData()
            if name is None or region is None:
                W.QMessageBox.information(
                    dialog,
                    "Choose files",
                    f"Complete the choices for {choice.directory.name}.",
                )
                break
            selected.append(
                (choice.directory / name, choice.directory / region if region else None)
            )
        else:
            if selected:
                return selected
            W.QMessageBox.information(
                dialog, "Choose files", "Check at least one folder."
            )
    return []


def _issue_summary(issues: tuple[ImportIssue, ...]) -> str:
    """Name each consequence once with its count and first worksheet address."""
    descriptions = {
        "unmapped_column": "Column left out",
        "nonnumeric_signal": "Signal stored as missing",
        "odd_trailing_step": "Unusual time step before the last sample, kept",
    }
    lines = []
    for kind, count in Counter(i.kind for i in issues).items():
        first = next(i for i in issues if i.kind == kind)
        if kind == "clock_reset":
            lines.append(first.message)
            continue
        text = descriptions.get(kind, first.message)
        if count > 1:
            text += f" ({count} occurrences, first shown)"
        if first.row:
            text += f" · row {first.row}"
        if first.column:
            text += f", column {first.column}"
        lines.append(text)
    return "\n".join(lines)


def _accept_issues(parent: W.QWidget, reports: list[str]) -> bool:
    dialog = W.QDialog(parent)
    dialog.setWindowTitle("Check workbook import")
    layout = W.QVBoxLayout(dialog)
    layout.addWidget(W.QLabel("Check the import decisions before continuing."))
    details = W.QPlainTextEdit()
    details.setReadOnly(True)
    details.setPlainText("\n\n".join(reports))
    layout.addWidget(details)
    layout.addWidget(dialog_buttons(dialog))
    dialog.resize(550, 270)
    accepted = dialog.exec() == W.QDialog.DialogCode.Accepted
    dialog.deleteLater()
    return accepted


def open_folders(parent: W.QWidget, root: Path, *, acquisition: bool) -> Draft | None:
    """Both folder layouts share one import, issue review and readout choice."""
    dialog = W.QDialog(parent)
    try:
        selected = (
            _select_files(dialog, root)
            if acquisition
            else _select_workbooks(dialog, root)
        )
    finally:
        dialog.deleteLater()
    if not selected:
        return None
    # Collect ambiguous rows first. Retain completed readings in the original
    # selection order even when only the first workbook needs a second pass.
    pending: dict[Path, PendingRows] = {}
    digests: dict[Path, str] = {}
    readings: dict[Path, Recording] = {}
    progress = W.QProgressDialog(
        "Opening recordings", "Cancel", 0, len(selected), parent
    )
    progress.setWindowModality(Qt.WindowModality.WindowModal)
    progress.setMinimumDuration(500)
    try:
        for i, (book, _) in enumerate(selected):
            location = f"{book.parent.name} / {book.name}"
            progress.setLabelText(f"Reading {location}")
            progress.setValue(i)
            if progress.wasCanceled():
                return None
            # A later pass must never apply confirmed row numbers to an edited
            # workbook. Compare with the bytes the reader ultimately used.
            with book.open("rb") as stream:
                digests[book] = hashlib.file_digest(stream, "sha256").hexdigest()
            imported = read_path(progress, book, None, None, deferred=pending)
            if progress.wasCanceled() or (imported is None and book not in pending):
                return None
            if imported is not None:
                readings[book] = imported.recording
        if pending:
            mappings = resolve_rows(progress, list(pending.values()))
            if mappings is None or progress.wasCanceled():
                return None
            progress.setMaximum(len(selected) + len(pending))
            for i, (book, request) in enumerate(pending.items(), start=len(selected)):
                location = f"{book.parent.name} / {book.name}"
                progress.setLabelText(f"Applying row choices to {location}")
                progress.setValue(i)
                if progress.wasCanceled():
                    return None
                imported = read_path(
                    progress, book, mappings[book], request.sheet, request.interval
                )
                if imported is None or progress.wasCanceled():
                    return None
                if imported.recording.source.sha256 != digests[book]:
                    raise ValueError(
                        "The workbook changed during import. Reopen the folder "
                        "and check its rows again."
                    )
                readings[book] = imported.recording
        recordings = []
        for book, region in selected:
            location = f"{book.parent.name} / {book.name}"
            name = book.parent.name if acquisition else recording_id(book)
            rec = replace(readings[book], recording_id=name)
            if region:
                rec = replace(rec, roi_outlines=read_roi_outlines(region))
                resolve_roi_bounds(rec)
            recordings.append(rec)
    except (ValueError, OSError) as exc:
        raise ValueError(f"{location}\n{exc}") from exc
    finally:
        progress.close()
        progress.deleteLater()
    return start_project(parent, recordings, root.name or "Recordings")


def add_recording(parent: W.QWidget, draft: Draft, path: Path) -> Draft | None:
    """Check the project's channel assignments and confirm a distinct recording ID."""
    aliases: dict[str, str] = {}
    if path.suffix.lower() != ".csv":
        keys: dict[str, set[str]] = {}
        for entry in draft.recordings:
            for source, key in reimport_channel_keys(entry.recording).items():
                keys.setdefault(source, set()).add(key)
        for source, options in sorted(keys.items()):
            if len(options) == 1:
                aliases[source] = next(iter(options))
                continue
            choice, ok = W.QInputDialog.getItem(
                parent,
                "Check channel mapping",
                f"Recordings disagree on {source}. Choose the project channel "
                f"for this heading in {path.name}.",
                sorted(options),
                0,
                False,
            )
            if not ok:
                return None
            aliases[source] = choice
    imported = read_path(parent, path, LayoutOptions(channel_keys=aliases), None)
    if imported is None:
        return None
    rec = imported.recording
    channels = {column.channel for column in rec.columns}
    required = {spec.expr.channel for spec in draft.readouts}
    if missing := required - channels:
        raise ValueError(
            f"{path.name} lacks the required channels {', '.join(sorted(missing))}. "
            f"Found {', '.join(sorted(channels))}. Check the column mapping."
        )
    reports = []
    if imported.issues:
        reports.append(_issue_summary(imported.issues))
    if renamed := [f"{a} → {k}" for a, k in rec.source.selection.aliases if a != k]:
        reports.append("Check the project channel mapping\n" + "\n".join(renamed))
    if extra := channels - required:
        reports.append(
            f"OscarKit stores {', '.join(sorted(extra))} without measuring them."
        )
    for entry in draft.recordings:
        if rec.source.sha256 and rec.source.sha256 == entry.recording.source.sha256:
            reports.append(
                f"{entry.recording.recording_id} uses an identical file. "
                "Continue only for a separate acquisition."
            )
            break
    if reports and not _accept_issues(parent, [path.name, *reports]):
        return None

    existing = {entry.recording.recording_id.casefold() for entry in draft.recordings}
    name = rec.recording_id
    prompt = f"Recording ID for {path.name}"
    while True:
        name, ok = W.QInputDialog.getText(parent, "Add recording", prompt, text=name)
        if not ok:
            return None
        if not name.strip() or name.casefold() in existing:
            prompt = f"Choose a new, unique recording ID for {path.name}"
            continue
        return draft.add_recording(replace(rec, recording_id=name)).select_recording(
            name
        )
