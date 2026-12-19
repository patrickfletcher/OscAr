"""Collect the mapping, row roles and sampling interval a reader needs."""

from dataclasses import replace
from pathlib import Path
from typing import Literal, cast

from PySide6 import QtWidgets as W

from oscarkit import DataError
from oscarkit.io import (
    AmbiguousRowsError,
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


def _column_dialog(parent: W.QWidget) -> ColumnMapping | None:
    dialog = W.QDialog(parent)
    dialog.setWindowTitle("Map recording columns")
    form = W.QFormLayout(dialog)
    has_header = W.QCheckBox("First row contains column labels")
    clock = W.QSpinBox()
    clock.setRange(1, 16384)
    units = W.QComboBox()
    units.addItems(["Choose time unit", "min", "s", "ms"])
    signals = W.QLineEdit("R1=2")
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


def _roles_dialog(
    parent: W.QWidget, error: AmbiguousRowsError, original: MappingOptions
) -> MappingOptions | None:
    dialog = W.QDialog(parent)
    dialog.setWindowTitle("Resolve source rows")
    layout = W.QVBoxLayout(dialog)
    layout.addWidget(
        W.QLabel(
            "These rows can be measurements or protocol marks. "
            "Choose the sheet convention and any exceptions."
        )
    )
    default = W.QComboBox()
    default.addItems(["Treat listed rows as marks", "Keep listed rows as samples"])
    layout.addWidget(default)
    table = W.QTableWidget(len(error.candidates), 4)
    table.setHorizontalHeaderLabels(
        ["Source row", "Source time (s)", "Source cells", "Row exception"]
    )
    table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
    overrides = []
    for i, candidate in enumerate(error.candidates):
        cells = ", ".join(
            str(v) for v in candidate.cells if v is not None and str(v).strip()
        )
        for col, value in enumerate(
            (str(candidate.row), f"{candidate.time_s:g}", cells)
        ):
            table.setItem(i, col, W.QTableWidgetItem(value))
        choice = W.QComboBox()
        choice.addItems(["Use sheet convention", "Mark", "Sample"])
        table.setCellWidget(i, 3, choice)
        overrides.append(choice)
    table.resizeColumnsToContents()
    layout.addWidget(table)
    layout.addWidget(dialog_buttons(dialog))
    dialog.resize(650, 360)
    if dialog.exec() != W.QDialog.DialogCode.Accepted:
        return None
    role: Literal["mark", "sample"] = (
        "mark" if default.currentIndex() == 0 else "sample"
    )
    rows = dict(original.row_roles)
    for candidate, combo in zip(error.candidates, overrides, strict=True):
        if combo.currentIndex():
            rows[candidate.row] = "mark" if combo.currentIndex() == 1 else "sample"
    patterns = {candidate.pattern for candidate in error.candidates}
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
) -> ImportResult | None:
    """Resolve missing import choices and retry with the supplied information."""
    while True:
        try:
            if path.suffix.lower() == ".csv":
                if not isinstance(mapping, ColumnMapping):
                    mapping = _column_dialog(parent)
                    if mapping is None:
                        return None
                return read_csv(
                    path,
                    mapping,
                    recording_id=path.stem,
                    sampling_interval_s=interval,
                )
            return read_workbook(
                path,
                mapping,
                sheet=sheet,
                recording_id=path.stem,
                sampling_interval_s=interval,
            )
        except SheetSelectionError as exc:
            sheet, ok = W.QInputDialog.getItem(
                parent, "Choose a sheet", "Sheet", list(exc.sheets), 0, False
            )
            if not ok:
                return None
        except MappingRequiredError as exc:
            if sheet is None and len(exc.sheets) > 1:
                sheet, ok = W.QInputDialog.getItem(
                    parent, "Choose a sheet", "Sheet", list(exc.sheets), 0, False
                )
                if not ok:
                    return None
            mapping = _column_dialog(parent)
            if mapping is None:
                return None
        except AmbiguousRowsError as exc:
            mapping = _roles_dialog(parent, exc, mapping or LayoutOptions())
            if mapping is None:
                return None
        except DataError as exc:
            if interval is not None:
                W.QMessageBox.warning(parent, "Could not open recording", str(exc))
                return None
            interval, ok = W.QInputDialog.getDouble(
                parent, "Sampling interval", f"{exc}\n\nSeconds", 1.0, 1e-6, 1e9, 6
            )
            if not ok:
                return None
        except (ValueError, OSError, ImportError) as exc:
            W.QMessageBox.warning(parent, "Could not open recording", str(exc))
            return None
