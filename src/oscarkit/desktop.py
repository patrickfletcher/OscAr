"""Read-only desktop inspection of one recording and its headless peak result."""

from __future__ import annotations

import argparse
import hashlib
import math
import sys
from dataclasses import replace
from pathlib import Path
from typing import Any, Literal, cast, override

import pyqtgraph as pg  # type: ignore[import-untyped]
from PySide6 import QtWidgets as W
from PySide6.QtCore import QSettings, Qt
from PySide6.QtGui import QCloseEvent, QKeySequence

from oscarkit import (
    DataError,
    Draft,
    Project,
    ProjectConflictError,
    create_example,
    export_results,
)
from oscarkit._session_dialogs import dialog_buttons, edit_window, reconcile_source
from oscarkit.compute import ObservationResult
from oscarkit.io import (
    AmbiguousRowsError,
    ColumnMapping,
    ImportResult,
    LayoutOptions,
    MappingRequiredError,
    SheetSelectionError,
    _reimport_channels,
    load_column_mapping,
    load_settings,
    read_csv,
    read_workbook,
)
from oscarkit.model import Recording, SignalColumn, Window
from oscarkit.results import DetectorEvent
from oscarkit.settings import (
    BaselineSettings,
    PolynomialFit,
    ProjectSettings,
    ReadoutSettings,
)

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


class Inspector(W.QMainWindow):
    """Open one source recording and inspect the result returned by analyze."""

    def __init__(self) -> None:
        super().__init__()
        self.setWindowTitle("OscarKit")
        self.resize(960, 590)
        self.draft: Draft | None = None
        self.project: Project | None = None
        self.result: ObservationResult | None = None
        self.visible_events: tuple[DetectorEvent, ...] = ()
        toolbar = self.addToolBar("Recording")
        toolbar.setMovable(False)
        toolbar.addAction("Open recording…", self.choose_recording)
        toolbar.addAction("Open example…", self.open_example)
        toolbar.addAction("Open project…", self.choose_project)
        self.save_action = toolbar.addAction(
            "Save project", lambda: self.save_project()
        )
        self.save_action.setShortcut(QKeySequence.StandardKey.Save)
        self.export_action = toolbar.addAction("Export result…", self.choose_export)
        self.export_action.setEnabled(False)
        file_menu = self.menuBar().addMenu("File")
        file_menu.addAction(self.save_action)
        self.save_as_action = file_menu.addAction(
            "Save as project…", lambda: self.save_project(save_as=True)
        )
        self.reimport_action = file_menu.addAction(
            "Re-import source…", self.choose_reimport
        )
        edit_menu = self.menuBar().addMenu("Edit")
        self.undo_action = edit_menu.addAction("Undo", lambda: self._step_history())
        self.undo_action.setShortcut(QKeySequence.StandardKey.Undo)
        self.redo_action = edit_menu.addAction(
            "Redo", lambda: self._step_history(redo=True)
        )
        self.redo_action.setShortcut(QKeySequence.StandardKey.Redo)
        central = W.QWidget()
        self.setCentralWidget(central)
        layout = W.QVBoxLayout(central)
        controls = W.QHBoxLayout()
        self.columns = W.QComboBox()
        self.baseline = W.QComboBox()
        self.baseline.addItem("None", BaselineSettings())
        self.baseline.addItem(
            "Subtract constant",
            BaselineSettings(fit=PolynomialFit(), correction="subtract"),
        )
        self.crossings = W.QCheckBox("Show crossings")
        controls.addWidget(W.QLabel("Region and channel"))
        controls.addWidget(self.columns, 1)
        controls.addWidget(W.QLabel("Baseline"))
        controls.addWidget(self.baseline)
        controls.addWidget(self.crossings)
        layout.addLayout(controls)
        self.window_controls = W.QWidget()
        window_row = W.QHBoxLayout(self.window_controls)
        window_row.setContentsMargins(0, 0, 0, 0)
        self.windows = W.QComboBox()
        window_row.addWidget(W.QLabel("Window"))
        window_row.addWidget(self.windows, 1)
        self.add_window_button = W.QPushButton("Add window…")
        self.edit_window_button = W.QPushButton("Edit bounds…")
        self.exclude_button = W.QPushButton("Exclude region…")
        window_row.addWidget(self.add_window_button)
        window_row.addWidget(self.edit_window_button)
        window_row.addWidget(self.exclude_button)
        layout.addWidget(self.window_controls)
        self.plot = pg.PlotWidget(background="w")
        self.plot.setLabel("bottom", "Source time", units="s")
        self.plot.showGrid(x=True, y=True, alpha=0.13)
        self.plot.setMinimumHeight(220)
        layout.addWidget(self.plot, 1)
        self.summary = W.QLabel("Open an Excel recording or the manufactured example.")
        self.summary.setWordWrap(True)
        self.summary.setTextFormat(Qt.TextFormat.PlainText)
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
        self.baseline.currentIndexChanged.connect(self._set_baseline)
        self.windows.currentIndexChanged.connect(self.recalculate)
        self.add_window_button.clicked.connect(lambda: self._edit_window(add=True))
        self.edit_window_button.clicked.connect(lambda: self._edit_window())
        self.exclude_button.clicked.connect(self._exclude_region)
        self.crossings.toggled.connect(self.draw_result)
        self.events.currentIndexChanged.connect(self.show_event)
        self._update_controls()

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
        settings: ProjectSettings | ReadoutSettings | Path | None = None,
        sheet: str | None = None,
    ) -> bool:
        """Start a session from a source recording."""
        imported = self._read_path(path, mapping, sheet)
        if imported is None or not self._finish_editing():
            return False
        self._remember_view()
        self.project = None
        self.plot.enableAutoRange()
        if isinstance(settings, Path):
            channels = tuple(
                dict.fromkeys(c.channel for c in imported.recording.columns)
            )
            settings = load_settings(settings, legacy_readout=channels)
        self._show_draft(Draft.start(imported.recording, settings))
        issues = ", ".join(sorted({i.kind for i in imported.issues}))
        self.statusBar().showMessage(
            f"{path.name}  ·  Source marks: {len(imported.recording.marks)}"
            + (f"  ·  {issues}" if issues else "")
        )
        return True

    def _read_path(
        self,
        path: Path,
        mapping: MappingOptions | None,
        sheet: str | None,
        interval: float | None = None,
    ) -> ImportResult | None:
        while True:
            try:
                if path.suffix.lower() == ".csv":
                    if not isinstance(mapping, ColumnMapping):
                        mapping = _column_dialog(self)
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
                    self, "Choose a sheet", "Sheet", list(exc.sheets), 0, False
                )
                if not ok:
                    return None
            except MappingRequiredError as exc:
                if sheet is None and len(exc.sheets) > 1:
                    sheet, ok = W.QInputDialog.getItem(
                        self, "Choose a sheet", "Sheet", list(exc.sheets), 0, False
                    )
                    if not ok:
                        return None
                mapping = _column_dialog(self)
                if mapping is None:
                    return None
            except AmbiguousRowsError as exc:
                mapping = _roles_dialog(self, exc, mapping or LayoutOptions())
                if mapping is None:
                    return None
            except DataError as exc:
                if interval is not None:
                    W.QMessageBox.warning(self, "Could not open recording", str(exc))
                    return None
                interval, ok = W.QInputDialog.getDouble(
                    self, "Sampling interval", f"{exc}\n\nSeconds", 1.0, 1e-6, 1e9, 6
                )
                if not ok:
                    return None
            except (ValueError, OSError, ImportError) as exc:
                W.QMessageBox.warning(self, "Could not open recording", str(exc))
                return None

    @property
    def recording(self) -> Recording | None:
        """Return the source currently displayed in the inspector."""
        return None if self.draft is None else self.draft.recording

    def _column(self) -> SignalColumn | None:
        value = self.columns.currentData()
        return value if isinstance(value, SignalColumn) else None

    def _window_id(self) -> str | None:
        value = self.windows.currentData()
        return value if isinstance(value, str) else None

    def _window(self) -> Window | None:
        if self.draft is None:
            return None
        name = self._window_id()
        return next((w for w in self.draft.windows if w.window_id == name), None)

    def _show_draft(
        self,
        draft: Draft,
        window_id: str | None = None,
        region_channel: tuple[str, str] | None = None,
    ) -> None:
        self.draft = draft
        self.columns.blockSignals(True)
        self.columns.clear()
        for column in draft.recording.columns:
            for spec in draft.readouts:
                if column.channel == spec.expr.channel:
                    self.columns.addItem(
                        f"{column.roi_id} · {spec.key}",
                        replace(column, channel=spec.key, unit=spec.unit),
                    )
                    if (column.roi_id, spec.key) == region_channel:
                        self.columns.setCurrentIndex(self.columns.count() - 1)
        self.columns.blockSignals(False)
        self.windows.blockSignals(True)
        self.windows.clear()
        self.windows.addItem("Full recording", None)
        for w in draft.windows:
            self.windows.addItem(
                f"{w.window_id}  ·  {w.start_s:g} to {w.end_s:g} s", w.window_id
            )
        self.windows.setCurrentIndex(max(0, self.windows.findData(window_id)))
        self.windows.blockSignals(False)
        self.recalculate()

    def _show_baseline(self, choice: BaselineSettings) -> None:
        self.baseline.blockSignals(True)
        if self.baseline.count() > 2:
            self.baseline.removeItem(2)
        index = next((i for i in range(2) if self.baseline.itemData(i) == choice), -1)
        if index < 0:
            fit = choice.fit
            label = (
                f"Degree {fit.degree}"
                if isinstance(fit, PolynomialFit)
                else "Anchored filter"
            )
            self.baseline.addItem(f"{label}, {choice.correction}", choice)
            index = 2
        self.baseline.setCurrentIndex(index)
        self.baseline.blockSignals(False)

    def _apply_draft(self, draft: Draft, window_id: str | None) -> None:
        column = self._column()
        identity = None if column is None else (column.roi_id, column.channel)
        self._show_draft(draft, window_id, identity)

    def _update_controls(self) -> None:
        draft = self.draft
        self.export_action.setText(
            "Export project…" if self.project is not None else "Export result…"
        )
        if self.project is not None and draft is not None:
            self.export_action.setEnabled(not draft.dirty)
        self.window_controls.setVisible(draft is not None)
        self.save_action.setEnabled(
            draft is not None and (draft.dirty or self.project is None)
        )
        self.save_as_action.setEnabled(draft is not None)
        self.reimport_action.setEnabled(draft is not None)
        self.undo_action.setEnabled(draft is not None and draft.can_undo)
        self.redo_action.setEnabled(draft is not None and draft.can_redo)
        has_window = self._window_id() is not None
        self.edit_window_button.setEnabled(has_window)
        self.exclude_button.setEnabled(has_window and self._column() is not None)
        if draft is not None:
            name = (
                draft.recording.source.filename
                if self.project is None
                else self.project.path.name
            )
            self.setWindowTitle(f"{name}{' *' if draft.dirty else ''} — OscarKit")

    def _edit_window(self, *, add: bool = False) -> None:
        if self.draft is None:
            return
        current = self._window()
        if add or current is not None:
            edited = edit_window(self, self.draft, None if add else current)
            if edited is not None:
                self._apply_draft(*edited)

    def _exclude_region(self) -> None:
        draft, column, window_id = self.draft, self._column(), self._window_id()
        if draft is None or column is None or window_id is None:
            return
        prior = draft.exclusion_reason(window_id, column.roi_id)
        reason = prior or ""
        while True:
            reason, ok = W.QInputDialog.getText(
                self,
                "Exclude region",
                f"Reason for excluding {column.roi_id} in {window_id} (all channels)",
                text=reason,
            )
            if not ok:
                return
            try:
                changed = draft.exclude(window_id, column.roi_id, reason)
            except ValueError as exc:
                W.QMessageBox.information(self, "Exclude region", str(exc))
            else:
                self._apply_draft(changed, window_id)
                return

    def _set_baseline(self, index: int) -> None:
        column = self._column()
        if self.draft is not None and column is not None:
            self.draft = self.draft.set_settings(
                replace(
                    self.draft.settings_file.for_readout(column.channel),
                    baseline=self.baseline.itemData(index),
                ),
                readout=column.channel,
            )
            self.recalculate()

    def _step_history(self, *, redo: bool = False) -> None:
        if self.draft is not None:
            next_draft = self.draft.redo() if redo else self.draft.undo()
            self._apply_draft(next_draft, self._window_id())

    def choose_project(self) -> None:
        """Choose an existing OscarKit project folder."""
        location = W.QFileDialog.getExistingDirectory(self, "Open project")
        if location:
            self.open_project(Path(location))

    def open_project(self, path: Path) -> bool:
        """Read the saved decisions through the shared project API."""
        if not self._finish_editing():
            return False
        try:
            project = Project.open(path)
        except (OSError, ValueError) as exc:
            W.QMessageBox.warning(self, "Could not open project", str(exc))
            return False
        self._remember_view()
        self.project = project
        self.plot.enableAutoRange()
        draft = project.draft
        window_id = draft.windows[0].window_id if draft.windows else None
        self._show_draft(draft, window_id)
        self._restore_view()
        self.statusBar().showMessage(f"Opened project {project.path.name}")
        return True

    def save_project(self, *, save_as: bool = False) -> bool:
        """Save the current draft, or write a copy to a new project folder."""
        draft = self.draft
        if draft is None:
            return False
        try:
            if self.project is None or save_as:
                name = Path(draft.recording.source.filename).stem + "-project"
                path, _ = W.QFileDialog.getSaveFileName(
                    self, "Name a new project folder", name
                )
                if not path:
                    return False
                self.project = Project.create(path, draft)
                self.draft = self.project.draft
            else:
                self.draft = self.project.save(draft)
        except ProjectConflictError as exc:
            W.QMessageBox.warning(
                self,
                "Project changed on disk",
                f"{exc}. Your edits are still open. "
                "Use File → Save as project… to save a copy.",
            )
            return False
        except (OSError, ValueError) as exc:
            W.QMessageBox.warning(self, "Could not save project", str(exc))
            return False
        self._update_controls()
        self._remember_view()
        self.statusBar().showMessage(f"Saved project to {self.project.path}")
        return True

    def choose_reimport(self) -> None:
        """Read a replacement source and reconcile its regions with the draft."""
        draft = self.draft
        if draft is None:
            return
        path, _ = W.QFileDialog.getOpenFileName(
            self, "Re-import source", "", "Recordings (*.xls *.xlsx *.csv)"
        )
        if not path:
            return
        # Carry channel labels and a declared interval forward. Resolve columns
        # and rows on the new file.
        options = LayoutOptions(channel_keys=_reimport_channels(draft.recording))
        imported = self._read_path(
            Path(path), options, None, draft.recording.timebase.declared_interval_s
        )
        if imported is not None:
            changed = reconcile_source(self, draft, imported.recording)
            if changed is not None:
                self._apply_draft(changed, self._window_id())

    def _finish_editing(self) -> bool:
        if self.draft is None or not self.draft.dirty:
            return True
        buttons = W.QMessageBox.StandardButton
        action = W.QMessageBox.question(
            self,
            "Unsaved edits",
            "Save the project before leaving this recording?",
            buttons.Save | buttons.Discard | buttons.Cancel,
            buttons.Save,
        )
        if action == buttons.Save:
            return self.save_project()
        return action == buttons.Discard

    def _view_key(self, project: Project) -> str:
        digest = hashlib.sha256(str(project.path).encode("utf-8")).hexdigest()
        return f"project-view/{digest}"

    def _remember_view(self) -> None:
        column = self._column()
        if self.project is not None and column is not None:
            x, y = self.plot.viewRange()
            QSettings("OscarKit", "Inspector").setValue(
                self._view_key(self.project),
                [
                    self._window_id() or "",
                    column.roi_id,
                    column.channel,
                    *map(str, x + y),
                ],
            )

    def _restore_view(self) -> None:
        if self.project is None or self.draft is None:
            return
        values = QSettings("OscarKit", "Inspector").value(self._view_key(self.project))
        if isinstance(values, list) and len(values) == 7:
            name, roi, channel, x0, x1, y0, y1 = values
            if name and name not in {w.window_id for w in self.draft.windows}:
                return
            if (roi, channel) in {
                (c.roi_id, r.key)
                for c in self.draft.recording.columns
                for r in self.draft.readouts
                if c.channel == r.expr.channel
            }:
                self._show_draft(self.draft, name or None, (roi, channel))
                try:
                    left, right, bottom, top = map(float, (x0, x1, y0, y1))
                except (ValueError, TypeError):
                    return
                if all(map(math.isfinite, (left, right, bottom, top))) and (
                    left < right and bottom < top
                ):
                    self.plot.setRange(
                        xRange=(left, right), yRange=(bottom, top), padding=0
                    )

    @override
    def closeEvent(self, event: QCloseEvent) -> None:
        """Keep the session open when close is canceled or save fails."""
        if self._finish_editing():
            self._remember_view()
            event.accept()
        else:
            event.ignore()

    def recalculate(self) -> None:
        """Clear superseded events before measuring a new selection."""
        self.result = None
        self.export_action.setEnabled(False)
        self._update_controls()
        column = self._column()
        if self.draft is None or column is None:
            self.draw_result()
            return
        try:
            measured = self.draft.measure(
                self._window_id(), column.roi_id, column.channel
            )
            settings = self.draft.settings_for(column.channel)
            self._show_baseline(settings.resolved_baseline)
            if measured.scopes:
                self.export_action.setEnabled(
                    self.project is not None and not self.draft.dirty
                )
                self.plot.clear()
                if measured.observation is not None:
                    self.plot.plot(
                        measured.observation.time_s,
                        measured.observation.values,
                        pen="k",
                    )
                self.events.clear()
                self.detail.clear()
                self.summary.setText(
                    "Excluded · " + "; ".join(reason for _, reason in measured.scopes)
                )
                return
            self.result = measured.result
        except (ValueError, ArithmeticError) as exc:
            self.draw_result()
            self.summary.setText(f"Measurement unavailable · {exc}")
            return
        self.export_action.setEnabled(self.project is None or not self.draft.dirty)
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
        column = self._column()
        rec = self.recording
        if rec is None or column is None:
            return
        result = self.result
        times = rec.timebase.time_s
        values, unit, scale = column.values, column.unit, ""
        if (
            result is not None
            and result.settings.resolved_baseline.correction != "none"
        ):
            times = result.observation.time_s
            values, unit = result.baseline.corrected, result.baseline.unit
            scale = (
                " fractional change"
                if result.settings.resolved_baseline.correction == "fractional"
                else " - baseline"
            )
        self.plot.setLabel("left", f"{column.channel}{scale} ({unit})")
        self.plot.plot(
            times,
            values,
            pen=None,
            symbol="o",
            symbolSize=3,
            symbolPen=None,
            symbolBrush="#719099",
        )
        if self.draft is not None:
            for window in self.draft.windows:
                selected = window.window_id == self._window_id()
                excluded = self.draft.exclusion_reason(window.window_id, column.roi_id)
                color = (167, 96, 49) if excluded else (24, 92, 112)
                bounds = pg.LinearRegionItem(
                    values=(window.start_s, window.end_s),
                    movable=False,
                    brush=pg.mkBrush(*color, 40 if selected else 15),
                    pen=pg.mkPen(color, width=1) if selected else pg.mkPen(None),
                )
                bounds.setZValue(-1)
                self.plot.addItem(bounds)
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
            return
        peak, obs = result.peak, result.observation
        detector_values = result.prepared.values
        for segment in peak.segments:
            for left, right in segment.runs:
                region = slice(left - obs.sample_offset, right - obs.sample_offset)
                self.plot.plot(
                    obs.time_s[region],
                    detector_values[region],
                    pen=pg.mkPen("#185c70", width=1.5),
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
        period = peak.timing.crossing_to_crossing_mean_s
        counts = (
            "Counts unavailable"
            if peak.n_cycles is None
            else f"{peak.n_cycles} complete cycles"
        )
        timing = (
            f"{period:g} s crossing interval"
            + ("" if peak.timing.period_supported else " · too few adjacent intervals")
            if period is not None
            else f"Timing unavailable · {peak.timing.status.description}"
        )
        samples = f"{obs.time_s.size} samples  ·  " if self._window_id() else ""
        cutoff = result.settings.detector_input.lowpass_cutoff_hz
        smoothing = (
            f"  ·  Detector low-pass {cutoff:g} Hz" if cutoff is not None else ""
        )
        status = peak.status.description
        if skipped := peak.n_unanalyzed_segments:
            status += f"  ·  {skipped} of {len(peak.segments)} segments skipped"
        self.summary.setText(f"{samples}{counts}  ·  {status}  ·  {timing}{smoothing}")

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
            f"Sample {e.sample}  ·  value {e.value:.6g}  ·  {confirmation}"
            + ("  ·  censored" if e.censored else "")
        )

    def choose_export(self) -> None:
        """Export the saved project, or the displayed result for a single recording."""
        if self.project is None and self.result is None:
            return
        parent = W.QFileDialog.getExistingDirectory(self, "Folder for this export")
        if parent:
            try:
                if self.project is not None:
                    saved = self.project.export(parent, draft=self.draft)
                elif self.result is not None:
                    saved = export_results(self.result, parent)
                else:
                    return
                self.statusBar().showMessage(f"Exported to {saved}")
            except (OSError, ValueError) as exc:
                W.QMessageBox.warning(self, "Could not export", str(exc))


def main() -> int:
    """Launch the inspector, optionally opening a recording or project folder."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", nargs="?", type=Path)
    parser.add_argument("--mapping", type=Path)
    parser.add_argument("--settings", type=Path)
    parser.add_argument("--sheet")
    args = parser.parse_args()
    app = W.QApplication(sys.argv[:1])
    view = Inspector()
    if args.file and args.file.is_dir():
        view.open_project(args.file)
    elif args.file:
        view.open_path(
            args.file,
            load_column_mapping(args.mapping) if args.mapping else None,
            args.settings,
            args.sheet,
        )
    view.show()
    return app.exec()
