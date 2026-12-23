"""Collect the mapping, row roles and sampling interval a reader needs."""

import ntpath
import re
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Literal, cast
from zipfile import BadZipFile

from PySide6 import QtWidgets as W
from PySide6.QtCore import Qt

from oscarkit import DataError
from oscarkit.io import (
    AmbiguousRowsError,
    CandidateRow,
    ColumnMapping,
    ImportResult,
    LayoutOptions,
    MappingRequiredError,
    SheetSelectionError,
    read_csv,
    read_workbook,
)

from .dialogs import dialog_buttons

type MappingOptions = ColumnMapping | LayoutOptions


def recording_id(path: Path) -> str:
    """Suggest the same safe recording ID in the file list and the reader."""
    # A valid file like "run .xlsx" can have an invalid directory stem.
    # Only the suggested ID changes. The reader keeps the source name.
    stem = re.sub(r'[<>:"/\\|?*\x00-\x1f]', "_", path.stem).rstrip(" .")
    if not stem:
        return "recording"
    return f"_{stem}" if ntpath.isreserved(stem) else stem


def _column_dialog(
    parent: W.QWidget,
    path: Path,
    sheet: str | None,
    previous: ColumnMapping | None = None,
) -> ColumnMapping | None:
    dialog = W.QDialog(parent)
    dialog.setWindowTitle("Map recording columns")
    form = W.QFormLayout(dialog)
    source = W.QLabel()
    source.setTextFormat(Qt.TextFormat.PlainText)
    filename = f"{path.parent.name} / {path.name}"
    source.setText(f"{filename}  ·  {sheet}" if sheet else filename)
    source.setWordWrap(True)
    form.addRow(source)
    if previous is not None:
        form.addRow(
            W.QLabel(
                "No table matched those columns. Check the header box,\n"
                "the time column and the ratio column numbers."
            )
        )
    has_header = W.QCheckBox("First row contains column labels")
    clock = W.QSpinBox()
    clock.setRange(1, 16384)
    units = W.QComboBox()
    units.addItems(["Choose time unit", "min", "s", "ms"])
    signals = W.QLineEdit("R1=2")
    if previous is not None:
        has_header.setChecked(previous.header)
        units.setCurrentText(previous.time_unit)
        if isinstance(previous.time_column, int):
            clock.setValue(previous.time_column)
        if "ratio" in previous.channels:
            signals.setText(
                ", ".join(
                    f"{roi}={col}" for roi, col in previous.channels["ratio"].items()
                )
            )
    form.addRow(has_header)
    form.addRow("Time column (1-based)", clock)
    form.addRow("Recorded time unit", units)
    form.addRow("Ratio columns (e.g. R1=2, R2=3)", signals)
    buttons = dialog_buttons(dialog)
    form.addRow(buttons)
    while dialog.exec() == W.QDialog.DialogCode.Accepted:
        try:
            unit = units.currentText()
            if unit not in {"min", "s", "ms"}:
                raise ValueError("Select the time unit written or used in this sheet.")
            rois = {}
            for token in signals.text().split(","):
                roi, position = token.split("=")
                roi = roi.strip()
                if not roi or roi in rois:
                    raise ValueError("Give each ROI a distinct label.")
                rois[roi] = int(position)
            if (
                min(rois.values()) < 1
                or clock.value() in rois.values()
                or len(set(rois.values())) != len(rois)
            ):
                raise ValueError("Use distinct one-based columns for time and ratios.")
            return ColumnMapping(
                header=has_header.isChecked(),
                time_column=clock.value(),
                time_unit=cast("Literal['min', 's', 'ms']", unit),
                channels={"ratio": rois},
                units={"ratio": "ratio"},
            )
        except ValueError as exc:
            W.QMessageBox.information(dialog, "Column mapping", str(exc))
    return None


@dataclass(frozen=True, slots=True)
class PendingRows:
    """Resume a workbook with its own sheet, mapping and source row numbers."""

    path: Path
    sheet: str | None
    interval: float | None
    mapping: MappingOptions
    candidates: tuple[CandidateRow, ...]


def resolve_rows(
    parent: W.QWidget, pending: list[PendingRows]
) -> dict[Path, MappingOptions] | None:
    """Choose one default for the listed rows with workbook-specific exceptions."""
    dialog = W.QDialog(parent)
    dialog.setWindowTitle("Resolve source rows")
    layout = W.QVBoxLayout(dialog)
    source = W.QLabel()
    source.setTextFormat(Qt.TextFormat.PlainText)
    source.setWordWrap(True)
    path = pending[0].path
    batch = len(pending) > 1
    source.setText(
        f"{len(pending)} workbooks with uncertain rows"
        if batch
        else f"{path.parent.name} / {path.name}"
    )
    layout.addWidget(source)
    explanation = W.QLabel(
        "Check these rows against your worksheet. A protocol mark adds a "
        "dashed line at that time. A sample keeps the time and any measured "
        "values. Blank signal cells stay missing.\n\n"
        "Choose a default for the listed rows. Change only rows that differ."
    )
    explanation.setWordWrap(True)
    layout.addWidget(explanation)
    roles = ["Protocol mark", "Sample"]
    default = W.QComboBox()
    default.addItems(roles)
    default.setAccessibleName("Default for listed rows")
    form = W.QFormLayout()
    form.addRow("Default for listed rows", default)
    layout.addLayout(form)
    columns = ["Source row", "Source time (s)", "Source cells", "Use row as"]
    if batch:
        columns.insert(0, "Workbook")
    entries = [(book, row) for book in pending for row in book.candidates]
    table = W.QTableWidget(len(entries), len(columns))
    table.setHorizontalHeaderLabels(columns)
    table.verticalHeader().hide()
    table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
    overrides: dict[Path, list[W.QComboBox]] = {book.path: [] for book in pending}
    for i, (book, candidate) in enumerate(entries):
        cells = ", ".join(
            str(v) for v in candidate.cells if v is not None and str(v).strip()
        )
        values = [str(candidate.row), f"{candidate.time_s:g}", cells]
        if batch:
            values.insert(0, f"{book.path.parent.name} / {book.path.name}")
        for col, value in enumerate(values):
            item = W.QTableWidgetItem(value)
            item.setToolTip(value)
            table.setItem(i, col, item)
        choice = W.QComboBox()
        choice.setAccessibleName(f"Use source row {candidate.row} as")
        choice.addItems([f"Default ({roles[0]})", *roles])
        table.setCellWidget(i, len(columns) - 1, choice)
        overrides[book.path].append(choice)

    def show_default(text: str) -> None:
        for choices in overrides.values():
            for combo in choices:
                combo.setItemText(0, f"Default ({text})")

    default.currentTextChanged.connect(show_default)
    table.resizeColumnsToContents()
    # Leave room for the drop-down arrow with the native Windows style.
    last = len(columns) - 1
    table.setColumnWidth(last, table.columnWidth(last) + 24)
    if batch:
        table.setColumnWidth(0, 230)
    table.horizontalHeader().setSectionResizeMode(
        last - 1, W.QHeaderView.ResizeMode.Stretch
    )
    table.resizeRowsToContents()
    layout.addWidget(table)
    layout.addWidget(dialog_buttons(dialog))
    dialog.resize(810 if batch else 650, 470 if batch else 360)
    try:
        if dialog.exec() != W.QDialog.DialogCode.Accepted:
            return None
        return {
            book.path: _choices(book, overrides[book.path], default.currentIndex())
            for book in pending
        }
    finally:
        dialog.deleteLater()


def _choices(
    book: PendingRows, overrides: list[W.QComboBox], default: int
) -> MappingOptions:
    original = book.mapping
    role: Literal["mark", "sample"] = "mark" if default == 0 else "sample"
    rows = dict(original.row_roles)
    for candidate, combo in zip(book.candidates, overrides, strict=True):
        if combo.currentIndex():
            rows[candidate.row] = "mark" if combo.currentIndex() == 1 else "sample"
    patterns = {candidate.pattern for candidate in book.candidates}
    return replace(
        original,
        time_only=role if "time_only" in patterns else original.time_only,
        numeric_marker=role
        if "numeric_marker" in patterns
        else original.numeric_marker,
        row_roles=rows,
    )


def read_path(
    parent: W.QWidget,
    path: Path,
    mapping: MappingOptions | None,
    sheet: str | None,
    interval: float | None = None,
    *,
    deferred: dict[Path, PendingRows] | None = None,
) -> ImportResult | None:
    """Resolve missing import choices and retry with the supplied information."""
    location = f"{path.parent.name} / {path.name}"
    while True:
        try:
            if path.suffix.lower() == ".csv":
                if not isinstance(mapping, ColumnMapping):
                    mapping = _column_dialog(parent, path, None)
                    if mapping is None:
                        return None
                return read_csv(
                    path,
                    mapping,
                    recording_id=recording_id(path),
                    sampling_interval_s=interval,
                )
            return read_workbook(
                path,
                mapping,
                sheet=sheet,
                recording_id=recording_id(path),
                sampling_interval_s=interval,
            )
        except SheetSelectionError as exc:
            sheet, ok = W.QInputDialog.getItem(
                parent, "Choose a sheet", location, list(exc.sheets), 0, False
            )
            if not ok:
                return None
        except MappingRequiredError as exc:
            if sheet is None and len(exc.sheets) > 1:
                sheet, ok = W.QInputDialog.getItem(
                    parent, "Choose a sheet", location, list(exc.sheets), 0, False
                )
                if not ok:
                    return None
            if sheet is None and exc.sheets:
                sheet = exc.sheets[0]
            mapping = _column_dialog(
                parent,
                path,
                sheet,
                mapping if isinstance(mapping, ColumnMapping) else None,
            )
            if mapping is None:
                return None
        except AmbiguousRowsError as exc:
            pending = PendingRows(
                path, sheet, interval, mapping or LayoutOptions(), exc.candidates
            )
            if deferred is not None:
                deferred[path] = pending
                return None
            resolved = resolve_rows(parent, [pending])
            if resolved is None:
                return None
            mapping = resolved[path]
        except DataError as exc:
            if interval is not None:
                W.QMessageBox.warning(
                    parent, "Could not open recording", f"{location}\n{exc}"
                )
                return None
            interval, ok = W.QInputDialog.getDouble(
                parent,
                "Sampling interval",
                f"{location}\n{exc}\n\nSeconds",
                1.0,
                1e-6,
                1e9,
                6,
            )
            if not ok:
                return None
        # An incomplete Excel archive can lack a required entry or contain
        # invalid XML. Both supported XML parsers raise SyntaxError subclasses.
        except (BadZipFile, KeyError, SyntaxError) as exc:
            W.QMessageBox.warning(
                parent,
                "Could not open recording",
                f"{location} could not be read as an Excel workbook. "
                f"Check that it opens in Excel and save a new .xlsx copy.\n\n{exc}",
            )
            return None
        except (ValueError, OSError, ImportError) as exc:
            W.QMessageBox.warning(
                parent, "Could not open recording", f"{location}\n{exc}"
            )
            return None
