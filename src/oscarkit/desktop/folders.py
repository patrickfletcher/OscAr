"""Check incoming recordings before starting or extending a project."""

import hashlib
from collections import Counter
from dataclasses import dataclass, replace
from pathlib import Path

from PySide6 import QtWidgets as W
from PySide6.QtCore import Qt

from oscarkit import Draft, Recording, read_roi_outlines, resolve_roi_bounds
from oscarkit.io import ImportIssue, LayoutOptions, reimport_channel_keys

from .dialogs import dialog_buttons
from .sources import read_path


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


def _choose(parent: W.QWidget, root: Path) -> list[tuple[Path, Path | None]]:
    dialog = W.QDialog(parent)
    try:
        return _select_files(dialog, root)
    finally:
        dialog.deleteLater()


def _select_files(dialog: W.QDialog, root: Path) -> list[tuple[Path, Path | None]]:
    dialog.setWindowTitle("Open recording folders")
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


def open_folders(parent: W.QWidget, root: Path) -> Draft | None:
    """Read confirmed pairs together. Cancel and errors leave the session intact."""
    selected = _choose(parent, root)
    if not selected:
        return None
    recordings: list[Recording] = []
    reports = []
    progress = W.QProgressDialog(
        "Opening recordings", "Cancel", 0, len(selected), parent
    )
    progress.setWindowModality(Qt.WindowModality.WindowModal)
    progress.setMinimumDuration(500)
    try:
        for i, (book, region) in enumerate(selected):
            name = book.parent.name
            progress.setLabelText(f"Reading {name} / {book.name}")
            progress.setValue(i)
            if progress.wasCanceled():
                return None
            imported = read_path(progress, book, None, None)
            if imported is None or progress.wasCanceled():
                return None
            if imported.issues:
                summary = _issue_summary(imported.issues)
                reports.append(f"{name} / {book.name}\n{summary}")
            rec = replace(imported.recording, recording_id=name)
            if region:
                rec = replace(rec, roi_outlines=read_roi_outlines(region))
                resolve_roi_bounds(rec)
            recordings.append(rec)
    except (ValueError, OSError) as exc:
        raise ValueError(f"{name} / {book.name}\n{exc}") from exc
    finally:
        progress.close()
        progress.deleteLater()
    draft = Draft.start(
        recordings[0],
        project_id=root.name,
        additional_recordings=tuple(recordings[1:]),
    )
    if reports and not _accept_issues(parent, reports):
        return None
    return draft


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
