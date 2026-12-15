"""Read-only desktop inspection of one recording and its headless peak result."""

from __future__ import annotations

import argparse
import sys
from dataclasses import replace
from pathlib import Path
from typing import Any, Literal, cast

import pyqtgraph as pg  # type: ignore[import-untyped]
from PySide6 import QtWidgets as W
from PySide6.QtCore import Qt

from oscarkit import analyze, build_observation, create_example, export_results
from oscarkit.compute import ObservationResult, PeakEvent
from oscarkit.io import (
    AmbiguousRowsError,
    ColumnMapping,
    MappingRequiredError,
    MetaFluorOptions,
    SheetSelectionError,
    load_column_mapping,
    load_settings,
    read_csv,
    read_workbook,
)
from oscarkit.model import FromChannel, ReadoutSpec, Recording
from oscarkit.settings import AnalysisSettings

type MappingOptions = ColumnMapping | MetaFluorOptions


def _dialog_buttons(dialog: W.QDialog) -> W.QDialogButtonBox:
    buttons = W.QDialogButtonBox(
        W.QDialogButtonBox.StandardButton.Ok | W.QDialogButtonBox.StandardButton.Cancel
    )
    buttons.accepted.connect(dialog.accept)
    buttons.rejected.connect(dialog.reject)
    return buttons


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
    buttons = _dialog_buttons(dialog)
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
                    raise ValueError("Give each remaining region a distinct label.")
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
    layout.addWidget(_dialog_buttons(dialog))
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


class Inspector(W.QMainWindow):
    """Open one source recording and inspect the result returned by analyze."""

    def __init__(self) -> None:
        super().__init__()
        self.setWindowTitle("OscarKit")
        self.resize(960, 590)
        self.recording: Recording | None = None
        self.result: ObservationResult | None = None
        self.settings = AnalysisSettings()
        self.visible_events: tuple[PeakEvent, ...] = ()
        toolbar = self.addToolBar("Recording")
        toolbar.setMovable(False)
        toolbar.addAction("Open recording…", self.choose_recording)
        toolbar.addAction("Open example…", self.open_example)
        self.export_action = toolbar.addAction("Export result…", self.choose_export)
        self.export_action.setEnabled(False)
        central = W.QWidget()
        self.setCentralWidget(central)
        layout = W.QVBoxLayout(central)
        controls = W.QHBoxLayout()
        self.columns = W.QComboBox()
        self.baseline = W.QComboBox()
        self.baseline.addItems(["None", "Subtract constant"])
        self.crossings = W.QCheckBox("Show crossings")
        controls.addWidget(W.QLabel("Region and channel"))
        controls.addWidget(self.columns, 1)
        controls.addWidget(W.QLabel("Baseline"))
        controls.addWidget(self.baseline)
        controls.addWidget(self.crossings)
        layout.addLayout(controls)
        self.plot = pg.PlotWidget(background="w")
        self.plot.setLabel("bottom", "Source time", units="s")
        self.plot.showGrid(x=True, y=True, alpha=0.13)
        self.plot.setMinimumHeight(220)
        layout.addWidget(self.plot, 1)
        self.summary = W.QLabel("Open an Excel recording or the manufactured example.")
        self.summary.setWordWrap(True)
        layout.addWidget(self.summary)
        self.events = W.QComboBox()
        self.events.setAccessibleName("Selected peak event")
        self.detail = W.QLabel()
        selection = W.QHBoxLayout()
        selection.addWidget(W.QLabel("Event"))
        selection.addWidget(self.events)
        selection.addWidget(self.detail, 1)
        layout.addLayout(selection)
        self.markers = pg.ScatterPlotItem()
        self.columns.currentIndexChanged.connect(self.recalculate)
        self.baseline.currentIndexChanged.connect(self.recalculate)
        self.crossings.toggled.connect(self.draw_result)
        self.events.currentIndexChanged.connect(self.show_event)

    def choose_recording(self) -> None:
        """Choose an Excel or CSV recording."""
        path, _ = W.QFileDialog.getOpenFileName(
            self, "Open recording", "", "Recordings (*.xls *.xlsx *.csv)"
        )
        if path:
            self.open_path(Path(path))

    def open_example(self) -> None:
        """Create and open a writable starter in a chosen parent folder."""
        location = W.QFileDialog.getExistingDirectory(self, "Folder for a new example")
        if not location:
            return
        folder = Path(location) / "oscarkit-example"
        n = 1
        while folder.exists():
            n += 1
            folder = Path(location) / f"oscarkit-example-{n}"
        try:
            create_example(folder)
            self.open_path(
                folder / "recording.xlsx",
                load_column_mapping(folder / "mapping.toml"),
                load_settings(folder / "settings.toml"),
            )
        except (ValueError, ImportError, OSError) as exc:
            W.QMessageBox.warning(self, "Could not create the example", str(exc))

    def open_path(
        self,
        path: Path,
        mapping: MappingOptions | None = None,
        settings: AnalysisSettings | None = None,
        sheet: str | None = None,
    ) -> bool:
        """Use the headless reader and offer its unresolved choices in-place."""
        while True:
            try:
                if path.suffix.lower() == ".csv":
                    if not isinstance(mapping, ColumnMapping):
                        mapping = _column_dialog(self)
                        if mapping is None:
                            return False
                    imported = read_csv(path, mapping, recording_id=path.stem)
                else:
                    imported = read_workbook(
                        path, mapping, sheet=sheet, recording_id=path.stem
                    )
                break
            except SheetSelectionError as exc:
                sheet, ok = W.QInputDialog.getItem(
                    self, "Choose a sheet", "Sheet", list(exc.sheets), 0, False
                )
                if not ok:
                    return False
            except MappingRequiredError as exc:
                if sheet is None and len(exc.sheets) > 1:
                    sheet, ok = W.QInputDialog.getItem(
                        self, "Choose a sheet", "Sheet", list(exc.sheets), 0, False
                    )
                    if not ok:
                        return False
                mapping = _column_dialog(self)
                if mapping is None:
                    return False
            except AmbiguousRowsError as exc:
                mapping = _roles_dialog(self, exc, mapping or MetaFluorOptions())
                if mapping is None:
                    return False
            except (ValueError, OSError, ImportError) as exc:
                W.QMessageBox.warning(self, "Could not open recording", str(exc))
                return False
        self.recording = imported.recording
        self.settings = settings or AnalysisSettings()
        self.setWindowTitle(f"{path.name} — OscarKit")
        self.columns.blockSignals(True)
        self.columns.clear()
        for c in self.recording.columns:
            self.columns.addItem(f"{c.roi_id} · {c.channel}")
        self.columns.blockSignals(False)
        self.baseline.blockSignals(True)
        self.baseline.setCurrentIndex(
            int(self.settings.baseline == "constant_subtract")
        )
        self.baseline.blockSignals(False)
        self.recalculate()
        self.statusBar().showMessage(
            f"{path.name}  ·  Source marks: {len(self.recording.marks)}"
            + (
                "  ·  " + ", ".join(sorted({i.kind for i in imported.issues}))
                if imported.issues
                else ""
            )
        )
        return True

    def recalculate(self) -> None:
        """Clear superseded events before measuring a new selection."""
        self.result = None
        self.export_action.setEnabled(False)
        if self.recording is None or self.columns.currentIndex() < 0:
            self.draw_result()
            return
        try:
            rec = self.recording
            column = rec.columns[self.columns.currentIndex()]
            spec = ReadoutSpec(
                key=column.channel,
                label=column.label,
                expr=FromChannel(column.channel),
                unit=column.unit,
            )
            observation = build_observation(rec, None, column.roi_id, spec)
            self.settings = replace(
                self.settings,
                baseline="constant_subtract"
                if self.baseline.currentIndex()
                else "none",
            )
            self.result = analyze(observation, self.settings)
        except (ValueError, ArithmeticError) as exc:
            self.draw_result()
            self.summary.setText(f"Measurement unavailable · {exc}")
            return
        self.export_action.setEnabled(True)
        self.draw_result()

    def draw_result(self) -> None:
        """Plot only the current measurement's native coordinates."""
        self.plot.clear()
        self.markers = pg.ScatterPlotItem()
        self.plot.addItem(self.markers)
        self.markers.sigClicked.connect(self._select_marker)
        self.selected_marker = pg.ScatterPlotItem(
            size=17, pen=pg.mkPen("#202528", width=2), brush=None
        )
        self.plot.addItem(self.selected_marker)
        self.events.clear()
        self.detail.clear()
        self.visible_events = ()
        if self.recording is None or self.columns.currentIndex() < 0:
            return
        result, rec = self.result, self.recording
        column = rec.columns[self.columns.currentIndex()]
        times = rec.timebase.time_s
        values = column.values if result is None else result.detector_values
        scale = " - baseline" if result and result.baseline_level is not None else ""
        self.plot.setLabel("left", f"{column.channel}{scale} ({column.unit})")
        self.plot.plot(
            times,
            values,
            pen=None,
            symbol="o",
            symbolSize=3,
            symbolPen=None,
            symbolBrush="#719099",
        )
        for mark in rec.marks:
            self.plot.addItem(
                pg.InfiniteLine(
                    pos=mark.time_s,
                    pen=pg.mkPen("#74797d", style=Qt.PenStyle.DashLine),
                    label=mark.label or "Mark",
                    labelOpts={"color": "#4c5155"},
                )
            )
        if result is None:
            self.plot.enableAutoRange()
            return
        peak, obs = result.peak, result.observation
        if peak.sample_slice is not None:
            left, right = peak.sample_slice
            region = slice(left - obs.sample_offset, right - obs.sample_offset)
            self.plot.plot(
                times[region], values[region], pen=pg.mkPen("#185c70", width=1.5)
            )
        self.visible_events = tuple(
            e
            for e in peak.events
            if self.crossings.isChecked() or e.kind in {"minimum", "maximum"}
        )
        symbols = {"maximum": "t1", "minimum": "t", "up": "o", "down": "s"}
        self.markers.setData(
            [
                {
                    "pos": (e.time_s, e.value),
                    "data": index,
                    "symbol": symbols[e.kind],
                    "brush": "w" if e.censored else "#953f23",
                    "pen": "#953f23",
                    "size": 9,
                }
                for index, e in enumerate(self.visible_events)
            ]
        )
        self.events.addItems(
            [f"{e.kind.capitalize()} · {e.time_s:g} s" for e in self.visible_events]
        )
        period = peak.timing.period_mean_s
        counts = (
            "Counts unavailable"
            if peak.n_cycles is None
            else f"{peak.n_cycles} complete cycles"
        )
        timing = (
            f"{period:g} s crossing interval"
            + ("" if peak.timing.cadence_supported else " · limited cadence support")
            if period is not None
            else f"Timing unavailable · {peak.timing.status.replace('_', ' ')}"
        )
        self.summary.setText(
            f"{counts}  ·  {peak.status.replace('_', ' ')}  ·  {timing}"
        )
        self.plot.enableAutoRange()

    def _select_marker(self, _item: object, points: list[Any], _event: object) -> None:
        if len(points):
            self.events.setCurrentIndex(int(points[0].data()))

    def show_event(self, index: int) -> None:
        """Show the original sample and confirmation for the selected event."""
        if not 0 <= index < len(self.visible_events):
            return
        e = self.visible_events[index]
        self.selected_marker.setData([e.time_s], [e.value])
        confirmation = (
            "unconfirmed"
            if e.confirmed_s is None
            else f"confirmed at {e.confirmed_s:g} s"
        )
        self.detail.setText(
            f"Sample {e.sample_index}  ·  value {e.value:.6g}  ·  {confirmation}"
            + ("  ·  censored" if e.censored else "")
        )

    def choose_export(self) -> None:
        """Export exactly the result displayed in the inspector."""
        if self.result is None:
            return
        parent = W.QFileDialog.getExistingDirectory(self, "Folder for this export")
        if parent:
            try:
                saved = export_results(self.result, parent)
                self.statusBar().showMessage(f"Exported to {saved}")
            except (OSError, ValueError) as exc:
                W.QMessageBox.warning(self, "Could not export", str(exc))


def main() -> int:
    """Launch the read-only inspector, optionally opening a mapped recording."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", nargs="?", type=Path)
    parser.add_argument("--mapping", type=Path)
    parser.add_argument("--settings", type=Path)
    parser.add_argument("--sheet")
    args = parser.parse_args()
    app = W.QApplication(sys.argv[:1])
    view = Inspector()
    if args.file:
        view.open_path(
            args.file,
            load_column_mapping(args.mapping) if args.mapping else None,
            load_settings(args.settings) if args.settings else None,
            args.sheet,
        )
    view.show()
    return app.exec()
