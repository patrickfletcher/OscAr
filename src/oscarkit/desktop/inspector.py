"""Inspect a recording or project with the same measurements as a script."""

from __future__ import annotations

import argparse
import sys
from collections.abc import Callable
from dataclasses import replace
from pathlib import Path
from typing import Any, override

from PySide6 import QtWidgets as W
from PySide6.QtCore import QEvent, QObject, QSignalBlocker, Qt, QTimer
from PySide6.QtGui import QCloseEvent, QKeyEvent, QKeySequence

from oscarkit import Draft, Project, ProjectConflictError, create_example
from oscarkit.io import (
    LayoutOptions,
    load_column_mapping,
    load_settings,
    reimport_channel_keys,
)
from oscarkit.model import ObservationKey, Recording
from oscarkit.results import ObservationResult
from oscarkit.settings import (
    BaselineSettings,
    PolynomialFit,
    ProjectSettings,
    ReadoutSettings,
)

from .bounds import BoundsEditor, Grips
from .dialogs import edit_window, reconcile_source
from .display import DisplayMenu, restore_display, save_display
from .jobs import BackgroundCompute
from .model import (
    BaselineShortcuts,
    ComputeService,
    InspectorModel,
    ModelEvent,
    Navigation,
)
from .overlay import ReadoutOverlay
from .plots import Bounds, ReadoutPlots
from .preferences import RecordingView, frequency_scale, status_text, time_text
from .settings import SettingsDialog
from .sources import MappingOptions, read_path
from .spectrum import SpectrumPanel
from .style import PlotStyle


def _choices[T](combo: W.QComboBox, items: list[tuple[str, T]], active: T) -> None:
    with QSignalBlocker(combo):
        combo.clear()
        for text, key in items:
            combo.addItem(text, key)
            if key == active:
                combo.setCurrentIndex(combo.count() - 1)


class Inspector(W.QMainWindow):
    """Forward edits to a model and render its current measurements."""

    def __init__(self, compute: ComputeService | None = None) -> None:
        super().__init__()
        self.setWindowTitle("OscarKit")
        self.resize(1140, 730)
        self.model: InspectorModel | None = None
        self.compute = compute or BackgroundCompute(self)
        self._unsubscribe: Callable[[], None] | None = None
        self.plots: dict[str, ReadoutPlots] = {}
        self._grips: list[Grips] = []
        self._followed_window: str | None = None
        self.plot_style = PlotStyle()
        self._arrivals: dict[str, set[ObservationKey]] = {}
        self._fit_on_arrival = False
        self._redraw = QTimer(self)
        self._redraw.setSingleShot(True)
        self._redraw.timeout.connect(self.draw_results)
        toolbar = self.addToolBar("Recording")
        toolbar.setMovable(False)
        self.open_action = toolbar.addAction("Open recording…", self.choose_recording)
        self.open_action.setShortcut(QKeySequence.StandardKey.Open)
        open_example = toolbar.addAction("Open example…", self.open_example)
        open_project = toolbar.addAction("Open project…", self.choose_project)
        self._open_actions = (self.open_action, open_example, open_project)
        self.save_action = toolbar.addAction(
            "Save project", lambda: self.save_project()
        )
        self.save_action.setShortcut(QKeySequence.StandardKey.Save)
        self.export_action = toolbar.addAction("Export result…", self.choose_export)
        self.export_action.setEnabled(False)
        file_menu = self.menuBar().addMenu("File")
        file_menu.addAction(self.open_action)
        file_menu.addAction(open_project)
        file_menu.addSeparator()
        file_menu.addAction(self.save_action)
        self.save_as_action = file_menu.addAction(
            "Save as project…", lambda: self.save_project(save_as=True)
        )
        self.reimport_action = file_menu.addAction(
            "Re-import source…", self.choose_reimport
        )
        edit_menu = self.menuBar().addMenu("Edit")
        self.settings_dialog: SettingsDialog | None = None
        self.settings_action = toolbar.addAction(
            "Measurement settings…", self._settings
        )
        edit_menu.addAction(self.settings_action)
        edit_menu.addSeparator()
        self.undo_action = edit_menu.addAction("Undo", self._undo)
        self.undo_action.setShortcut(QKeySequence.StandardKey.Undo)
        self.redo_action = edit_menu.addAction("Redo", self._redo)
        self.redo_action.setShortcut(QKeySequence.StandardKey.Redo)
        self.view_menu = DisplayMenu(self)
        self.menuBar().addMenu(self.view_menu)
        self.view_menu.changed.connect(self._display_changed)
        self.view_menu.points_changed.connect(self._points_changed)
        self.view_menu.fit.triggered.connect(lambda: self._fit_view(active=False))
        self.view_menu.follow.triggered.connect(lambda: self._fit_view(active=True))
        self.overlay: ReadoutOverlay | None = None
        self._displayed: str | None = None
        app = W.QApplication.instance()
        if app:
            app.installEventFilter(self)
        central = W.QWidget()
        self.setCentralWidget(central)
        layout = W.QVBoxLayout(central)
        self.controls = W.QWidget()
        rows = W.QVBoxLayout(self.controls)
        rows.setContentsMargins(0, 3, 0, 3)
        select = W.QHBoxLayout()
        rows.addLayout(select)
        self.recordings = W.QComboBox()
        self.windows = W.QComboBox()
        self.rois = W.QComboBox()
        self.readouts = W.QComboBox()
        for label, combo, stretch in (
            ("Recording", self.recordings, 2),
            ("Window", self.windows, 3),
            ("ROI", self.rois, 2),
            ("Readout", self.readouts, 2),
        ):
            combo.setAccessibleName(label)
            combo.setSizeAdjustPolicy(
                W.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon
            )
            combo.setMinimumContentsLength(5)
            select.addWidget(W.QLabel(label))
            select.addWidget(combo, stretch)
            combo.currentIndexChanged.connect(self._select)
        edits = W.QHBoxLayout()
        rows.addLayout(edits)
        self.baseline = W.QComboBox()
        self.baseline.setSizeAdjustPolicy(W.QComboBox.SizeAdjustPolicy.AdjustToContents)
        defaults = BaselineShortcuts()
        self._show_baseline(defaults, defaults.off)
        edits.addWidget(W.QLabel("Baseline"))
        edits.addWidget(self.baseline)
        edits.addStretch()
        self.overlay_button = W.QToolButton()
        self.overlay_button.setDefaultAction(self.view_menu.options["overlay"])
        edits.addWidget(self.overlay_button)
        visible = self.view_menu.options["events"]
        self.point_toggle = W.QCheckBox(visible.text())
        self.point_toggle.setChecked(visible.isChecked())
        self.point_toggle.toggled.connect(visible.setChecked)
        visible.toggled.connect(self.point_toggle.setChecked)
        edits.addWidget(self.point_toggle)
        points = W.QPushButton("Event points…")
        points.clicked.connect(self.view_menu.show_points.trigger)
        edits.addWidget(points)
        edits.addStretch()
        self.add_window_button = W.QPushButton("Add window…")
        self.edit_window_button = W.QPushButton("Edit bounds…")
        self.exclude_button = W.QPushButton("Exclude ROI…")
        for button in (
            self.add_window_button,
            self.edit_window_button,
            self.exclude_button,
        ):
            edits.addWidget(button)
        layout.addWidget(self.controls)
        self.bounds = BoundsEditor()
        self.bounds.entered.connect(self._trim)
        self.bounds.step.connect(self._step_bound)
        for field in self.bounds.fields:
            field.textEdited.connect(self._update_controls)
        rows.addWidget(self.bounds)
        self.trace_layout = W.QHBoxLayout()
        layout.addLayout(self.trace_layout, 1)
        self.summary = W.QLabel(
            "Open a recording, a project or the manufactured example."
        )
        self.summary.setWordWrap(True)
        self.summary.setTextFormat(Qt.TextFormat.PlainText)
        layout.addWidget(self.summary)
        self.baseline.currentIndexChanged.connect(self._set_baseline)
        self.add_window_button.clicked.connect(lambda: self._edit_window(add=True))
        self.edit_window_button.clicked.connect(lambda: self._edit_window())
        self.exclude_button.clicked.connect(self._exclude_roi)
        self._update_controls()

    @property
    def draft(self) -> Draft | None:
        """Return the draft being edited."""
        return self.model.draft if self.model else None

    @property
    def project(self) -> Project | None:
        """Return the current project once saved."""
        return self.model.project if self.model else None

    @property
    def result(self) -> ObservationResult | None:
        """Return only the active observation's result."""
        measured = self.model.current if self.model else None
        return measured.result if measured else None

    @property
    def recording(self) -> Recording | None:
        """Return the source currently displayed in the inspector."""
        return None if self.draft is None else self.draft.recording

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
        imported = read_path(self, path, mapping, sheet)
        if imported is None or not self._finish_editing():
            return False
        try:
            if isinstance(settings, Path):
                settings = load_settings(settings)
            draft = Draft.start(imported.recording, settings)
        except (OSError, ValueError) as exc:
            W.QMessageBox.warning(self, "Could not start recording", str(exc))
            return False
        self._open(draft, None)
        issues = ", ".join(sorted({i.kind for i in imported.issues}))
        self.statusBar().showMessage(
            f"{path.name}  ·  Protocol marks: {len(imported.recording.marks)}"
            + (f"  ·  {issues}" if issues else "")
        )
        return True

    def _open(self, draft: Draft, project: Project | None) -> None:
        self._remember_view()
        if self._unsubscribe:
            self._unsubscribe()
        self.model = InspectorModel(draft, project, self.compute)
        restore_display(self.model)
        self.view_menu.restore(self.model.preferences, len(draft.readouts))
        self.overlay_button.setVisible(len(draft.readouts) == 2)
        self._unsubscribe = self.model.subscribe(self._changed)
        self._displayed = None
        self._build_plots(self.model)
        self._changed(ModelEvent())

    def _build_plots(self, model: InspectorModel) -> None:
        while item := self.trace_layout.takeAt(0):
            widget = item.widget()
            if widget:
                widget.hide()
                widget.deleteLater()
        self.plots.clear()
        self._grips.clear()
        self.overlay = None
        self.plot_style = PlotStyle.for_theme(dark="dark" in model.preferences.layers)
        for index, spec in enumerate(model.draft.readouts):
            plots = ReadoutPlots(spec, index, self.plot_style)
            self.plots[spec.key] = plots
            self._attach_grips(plots.raw)
            self.trace_layout.addWidget(plots, 1)
            for plot in plots.panels:
                if plot is not self.time_axis:
                    plot.setXLink(self.time_axis)
        if len(self.plots) == 2:
            self.overlay = ReadoutOverlay(self.plot_style)
            self._attach_grips(self.overlay.raw.plot)
            self.trace_layout.addWidget(self.overlay, 1)
            self.overlay.hide()

    def _attach_grips(self, plot: Any) -> None:
        plot.scene().sigMouseClicked.connect(
            lambda event: self._pick_window(plot, event)
        )
        self._grips.append(
            Grips(plot, self.plot_style, self._preview_bounds, self._finish_drag)
        )

    def _pick_window(self, plot: Any, event: Any) -> None:
        model = self.model
        if (
            not model
            or event.button() != Qt.MouseButton.LeftButton
            or event.isAccepted()
            or event.double()
        ):
            return
        view = plot.getViewBox()
        if view.sceneBoundingRect().contains(event.scenePos()):
            t = view.mapSceneToView(event.scenePos()).x()
            matches = [
                w.window_id for w in model.draft.windows if w.start_s <= t <= w.end_s
            ]
            if len(matches) == 1:
                model.select(window_id=matches[0])

    def _preview_bounds(self, start: float, end: float) -> None:
        model = self.model
        if model is None or (window := model.window) is None:
            return
        first = model.moving_bounds is None
        model.moving_bounds = (start, end)
        for grips in self._grips:
            grips.move(start, end)
        index = model.draft.windows.index(window)
        for plots in self.plots.values():
            plots.guides.preview_bounds(index, start, end)
        if self.overlay and not self.overlay.isHidden():
            self.overlay.guides.preview_bounds(index, start, end)
        self.bounds.display(model, start, end)
        if first:
            # Clear affected results immediately. Subsequent moves update only
            # grips, shading and the sample count until mouse release.
            self._arrivals.clear()
            self.draw_results()

    def _finish_drag(self) -> None:
        if self.model and self.model.moving_bounds is not None:
            self._trim(*self.model.moving_bounds)

    def _finish_bounds(self) -> bool:
        if self.model is None or self.model.window is None:
            return True
        if self.model.moving_bounds is not None:
            return False
        pair = self.bounds.pending()
        return not pair or self._trim(*pair)

    def _trim(self, start: float, end: float) -> bool:
        if self.model:
            try:
                self.model.trim(start, end)
            except ValueError as exc:
                self.statusBar().showMessage(str(exc))
                return False
            else:
                self.statusBar().clearMessage()
        return True

    def _step_bound(self, edge: int, direction: int) -> None:
        if self.model:
            try:
                self.model.step_bound(edge, direction)
            except ValueError as exc:
                self.statusBar().showMessage(str(exc))
            else:
                self.statusBar().clearMessage()

    @property
    def time_axis(self) -> Any:
        """Return the visible time axis, always in native seconds."""
        if self.overlay and not self.overlay.isHidden():
            return self.overlay.raw.plot
        return next(iter(self.plots.values())).raw

    def _points_changed(self) -> None:
        """Refresh just the markers, leaving zoom, selection and draft alone."""
        if self.model is None:
            return
        self.model.preferences = self.view_menu.preferences()
        for plots in self.plots.values():
            plots.show_points(self.model)
        if self.overlay and not self.overlay.isHidden():
            self.overlay.show_points(tuple(self.plots.values()))

    def _display_changed(self) -> None:
        if self.model is None:
            return
        self._capture()
        old = self.model.preferences
        self.model.preferences = self.view_menu.preferences()
        if ("dark" in old.layers) != ("dark" in self.model.preferences.layers):
            self._build_plots(self.model)
        self._displayed = None
        self._changed(ModelEvent())

    def _active_bounds(self) -> Bounds | None:
        if self.model and self.model.window and self.view_menu.follow.isChecked():
            return self.model.window.start_s, self.model.window.end_s
        return None

    def _fit_time(self) -> None:
        if self.model is None:
            return
        if bounds := self._active_bounds():
            self.time_axis.setXRange(*bounds, padding=0.04)
        else:
            t = self.model.draft.recording.timebase.time_s
            # Leave room for censored markers at both recording edges.
            self.time_axis.setXRange(float(t[0]), float(t[-1]), padding=0.02)

    def _fit_view(self, *, active: bool) -> None:
        if self.model is None:
            return
        # Explicit commands also reset clipped axes when scale locks are on.
        self.view_menu.follow.setChecked(active)
        # A fit includes later results for this selection, even when locked.
        self._fit_on_arrival = True
        self._fit_time()
        bounds = self._active_bounds()
        spectra = self._visible_spectra()
        if spectra:
            next(iter(spectra.values())).frequency_axis(self.model, refit=True)
            for spectrum in spectra.values():
                spectrum.fit_density()
        if self.overlay and not self.overlay.isHidden():
            self.overlay.fit_y(bounds, refit=True)
        else:
            for plots in self.plots.values():
                plots.fit_y(bounds, refit=True)

    def _visible_spectra(self) -> dict[str, SpectrumPanel]:
        if self.model is None or "spectrum" not in self.model.preferences.layers:
            return {}
        if self.overlay and not self.overlay.isHidden():
            return dict(zip(self.plots, self.overlay.spectra, strict=True))
        return {key: p.spectrum for key, p in self.plots.items() if p.spectrum}

    @override
    def eventFilter(self, watched: QObject, event: QEvent) -> bool:
        """Leave navigation keys with text and numeric editors while typing."""
        if (
            event.type() == QEvent.Type.KeyPress
            and isinstance(event, QKeyEvent)
            and isinstance(watched, W.QWidget)
            and watched.window() is self
            and self.model is not None
        ):
            if isinstance(
                self.focusWidget(),
                (W.QLineEdit, W.QTextEdit, W.QPlainTextEdit, W.QAbstractSpinBox),
            ):
                return False
            ctrl, alt = (
                Qt.KeyboardModifier.ControlModifier,
                Qt.KeyboardModifier.AltModifier,
            )
            step = {
                (ctrl, Qt.Key.Key_Left): Navigation.PREVIOUS_WINDOW,
                (ctrl, Qt.Key.Key_Right): Navigation.NEXT_WINDOW,
                (ctrl, Qt.Key.Key_Up): Navigation.PREVIOUS_ROI,
                (ctrl, Qt.Key.Key_Down): Navigation.NEXT_ROI,
                (alt, Qt.Key.Key_Left): Navigation.PREVIOUS_RECORDING,
                (alt, Qt.Key.Key_Right): Navigation.NEXT_RECORDING,
            }.get((event.modifiers(), Qt.Key(event.key())))
            if step:
                self.model.navigate(step)
                return True
        return super().eventFilter(watched, event)

    def _select(self) -> None:
        if not self.model:
            return
        recording = self.recordings.currentData()
        if recording != self.model.selection.recording_id:
            self.model.select(recording_id=recording)
        else:
            self.model.select(
                window_id=self.windows.currentData(),
                roi_id=self.rois.currentData(),
                readout=self.readouts.currentData(),
            )

    def _changed(self, event: ModelEvent) -> None:
        model = self.model
        if model is None:
            return
        if event.completed:
            obs = event.completed.observation
            self._arrivals.setdefault(obs.readout, set()).add(obs)
            # Coalesce completions but clear superseded items on edits immediately.
            if isinstance(self.compute, BackgroundCompute):
                if not self._redraw.isActive():
                    self._redraw.start(16)
            else:
                self.draw_results()
            return
        self._redraw.stop()
        self._arrivals.clear()
        model.moving_bounds = None
        draft, s = model.draft, model.selection
        switching = self._displayed != s.recording_id
        state = model.views.get(s.recording_id, RecordingView())
        if switching:
            self._capture()
            self._displayed = s.recording_id
            self.view_menu.follow.setChecked(state.follow)
        # A new selection ends the previous fit. Leaving a followed window
        # for Full recording should also bring the complete trace into view.
        show_full = self.view_menu.follow.isChecked() and model.window is None
        self._fit_on_arrival = show_full
        if show_full:
            self.view_menu.follow.setChecked(False)
        layers = model.preferences.layers
        overlay = self.overlay is not None and "overlay" in layers
        if self.overlay:
            self.overlay.setVisible(overlay)
            if overlay:
                self.overlay.show_recording(model)
        for plots in self.plots.values():
            plots.setVisible(not overlay)
        _choices(
            self.recordings,
            [
                (r.recording.recording_id, r.recording.recording_id)
                for r in draft.recordings
            ],
            s.recording_id,
        )
        _choices(
            self.windows,
            [("Full recording", None)]
            + [
                (
                    f"{w.window_id}  ·  {time_text(w.start_s, model.time_unit)} to "
                    f"{time_text(w.end_s, model.time_unit)}  {w.condition}",
                    w.window_id,
                )
                for w in draft.windows
            ],
            s.window_id,
        )
        _choices(
            self.rois,
            [
                (
                    r.label + (f" · child of {r.parent_id}" if r.parent_id else ""),
                    r.roi_id,
                )
                for r in draft.current.rois
            ],
            s.roi_id,
        )
        _choices(self.readouts, [(r.label, r.key) for r in draft.readouts], s.readout)
        self._show_baseline(
            model.baseline_shortcuts, model.analysis.settings_for(s.readout).baseline
        )
        self.bounds.setVisible(model.window is not None)
        if window := model.window:
            self.bounds.display(model, window.start_s, window.end_s)
        for grips in self._grips:
            grips.show(model)
        first_frequency = None
        for plots in self.plots.values():
            new_panel = plots.spectrum is None
            plots.show_recording(model)
            if plots.spectrum and not plots.spectrum.plot.isHidden():
                if first_frequency is None:
                    first_frequency = plots.spectrum.plot
                    plots.spectrum.frequency_axis(model)
                elif new_panel:
                    plots.spectrum.plot.setXLink(first_frequency)
        self.draw_results()
        # Keep the clock steady during trims, including repeated sample steps.
        changed_window = self._followed_window != s.window_id
        self._followed_window = s.window_id
        if show_full or (self._active_bounds() and (switching or changed_window)):
            self._fit_time()
        elif switching:
            if state.time_range_s is None:
                self._fit_time()
            else:
                self.time_axis.setXRange(*state.time_range_s, padding=0)

    def _show_baseline(
        self, choices: BaselineShortcuts, active: BaselineSettings
    ) -> None:
        items = [("None", choices.off), ("Subtract constant", choices.constant)]
        if custom := choices.custom:
            label = (
                f"Degree {custom.fit.degree}"
                if isinstance(custom.fit, PolynomialFit)
                else "Anchored filter"
            )
            items.append((f"{label}, {custom.correction}", custom))
        _choices(self.baseline, items, active)

    def _update_controls(self) -> None:
        draft = self.draft
        editing = self.settings_dialog is not None
        preview = self.model is not None and self.model.preview is not None
        for action in self._open_actions:
            action.setEnabled(not editing)
        self.bounds.setEnabled(not editing)
        self.baseline.setEnabled(not editing)
        self.add_window_button.setEnabled(not editing)
        for grips in self._grips:
            for line in grips.lines:
                line.setVisible(
                    not editing
                    and self.model is not None
                    and self.model.window is not None
                )
        pending = self.bounds.pending() is not None
        self.export_action.setText(
            "Export saved project…"
            if editing and self.project
            else "Export project…"
            if self.project is not None
            else "Export result…"
        )
        moving = self.model is not None and self.model.moving_bounds is not None
        self.export_action.setEnabled(
            not pending
            and not moving
            and (
                draft is not None and not draft.dirty
                if self.project
                else not editing and self.result is not None
            )
        )
        self.controls.setVisible(draft is not None)
        self.view_menu.fit.setEnabled(draft is not None)
        self.view_menu.follow.setEnabled(
            self.model is not None and self.model.window is not None
        )
        self.save_action.setEnabled(
            draft is not None
            and not editing
            and not moving
            and (pending or draft.dirty or self.project is None)
        )
        self.save_as_action.setEnabled(draft is not None and not editing)
        self.settings_action.setEnabled(
            draft is not None and not moving and not editing
        )
        self.reimport_action.setEnabled(draft is not None and not editing)
        self.undo_action.setEnabled(
            not editing and draft is not None and draft.can_undo
        )
        self.redo_action.setEnabled(
            not editing and draft is not None and draft.can_redo
        )
        has_window = (
            not editing and self.model is not None and self.model.window is not None
        )
        self.edit_window_button.setEnabled(has_window)
        self.exclude_button.setEnabled(has_window)
        if draft is not None:
            name = (
                draft.recording.source.filename
                if self.project is None
                else self.project.path.name
            )
            prefix = "Preview · " if preview else ""
            self.setWindowTitle(
                f"{prefix}{name}{' *' if draft.dirty else ''} — OscarKit"
            )

    def _edit_window(self, *, add: bool = False) -> None:
        if self.model:
            current = None if add else self.model.window
            edited = edit_window(self, self.model.draft, current, self.model.time_unit)
            if edited:
                draft, name = edited
                self.model.apply(lambda _: draft, window_id=name)

    def _exclude_roi(self) -> None:
        model = self.model
        if model is None or model.window is None:
            return
        roi, window = model.selection.roi_id, model.window.window_id
        reason = model.draft.exclusion_reason(window, roi) or ""
        while True:
            reason, ok = W.QInputDialog.getText(
                self,
                "Exclude ROI",
                f"Reason for excluding {roi} in {window} (all readouts)",
                text=reason,
            )
            if not ok:
                return
            try:
                edited = model.draft.exclude(window, roi, reason)
                break
            except ValueError as exc:
                W.QMessageBox.information(self, "Exclude ROI", str(exc))
        model.apply(lambda _: edited)

    def _settings(self) -> None:
        model = self.model
        if model is None or not self._finish_bounds():
            return
        dialog = SettingsDialog(
            self, model.draft, model.selection.readout, model.time_unit
        )
        self.settings_dialog = dialog
        self._update_controls()
        dialog.preview.connect(model.preview_settings)

        def finish(code: int) -> None:
            self.settings_dialog = None
            model.finish_settings(
                dialog.candidate if code == W.QDialog.DialogCode.Accepted else None
            )
            self._update_controls()
            dialog.deleteLater()

        dialog.finished.connect(finish)
        # Leave navigation and the plots accessible during comparison.
        dialog.show()

    def _set_baseline(self, index: int) -> None:
        if self.model:
            key = self.model.selection.readout
            self.model.apply(
                lambda d: d.set_settings(
                    replace(
                        d.settings_for(key), baseline=self.baseline.itemData(index)
                    ),
                    readout=key,
                )
            )

    def _undo(self) -> None:
        if self.model:
            self.model.undo()

    def _redo(self) -> None:
        if self.model:
            self.model.redo()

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
        self._open(project.draft, project)
        self.statusBar().showMessage(f"Opened project {project.path.name}")
        return True

    def save_project(self, *, save_as: bool = False) -> bool:
        """Save the current draft, or write a copy to a new project folder."""
        if not self._finish_bounds():
            return False
        draft = self.draft
        if draft is None or self.model is None:
            return False
        try:
            if self.project is None or save_as:
                name = draft.recording.recording_id + "-project"
                path, _ = W.QFileDialog.getSaveFileName(
                    self, "Name a new project folder", name
                )
                if not path:
                    return False
                self.model.save(Path(path))
            else:
                self.model.save()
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
        assert self.project is not None
        self._remember_view()
        self.statusBar().showMessage(f"Saved project to {self.project.path}")
        return True

    def choose_reimport(self) -> None:
        """Read a replacement source and reconcile its ROIs with the draft."""
        draft = self.draft
        if draft is None or self.model is None:
            return
        path, _ = W.QFileDialog.getOpenFileName(
            self, "Re-import source", "", "Recordings (*.xls *.xlsx *.csv)"
        )
        if not path:
            return
        # Carry channel labels and a declared interval forward. Resolve columns
        # and rows on the new file.
        options = LayoutOptions(channel_keys=reimport_channel_keys(draft.recording))
        imported = read_path(
            self,
            Path(path),
            options,
            None,
            draft.recording.timebase.declared_interval_s,
        )
        if imported is not None:
            changed = reconcile_source(self, draft, imported.recording)
            if changed is not None:
                self.model.apply(lambda _: changed)

    def _finish_editing(self) -> bool:
        if self.settings_dialog is not None:
            self.settings_dialog.raise_()
            self.settings_dialog.activateWindow()
            self.statusBar().showMessage("Apply or cancel measurement settings first.")
            return False
        if not self._finish_bounds():
            return False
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

    def _capture(self) -> None:
        if self.model and self._displayed:
            left, right = self.time_axis.viewRange()[0]
            self.model.views[self._displayed] = RecordingView(
                time_range_s=(left, right),
                follow=self.view_menu.follow.isChecked(),
            )

    def _remember_view(self) -> None:
        if self.model:
            self._capture()
            save_display(self.model)

    @override
    def closeEvent(self, event: QCloseEvent) -> None:
        """Keep the session open when close is canceled or save fails."""
        if self._finish_editing():
            self._remember_view()
            self._redraw.stop()
            app = W.QApplication.instance()
            if app:
                app.removeEventFilter(self)
            if isinstance(self.compute, BackgroundCompute):
                self.compute.stop()
            event.accept()
        else:
            event.ignore()

    def draw_results(self) -> None:
        """Update every readout from the model, including pending and failed states."""
        model = self.model
        if model is None:
            return
        s = model.selection
        arrivals, self._arrivals = self._arrivals, {}
        # A peer completing does not change the foreground or its markers.
        layers = model.preferences.layers
        bounds = self._active_bounds()
        overlay = self.overlay is not None and not self.overlay.isHidden()
        changed = set()
        spectra = self._visible_spectra()
        for key, plots in self.plots.items():
            completed = arrivals.get(key, set())
            if not arrivals or any(obs.roi_id == s.roi_id for obs in completed):
                plots.show_results(model)
                changed.add(key)
            elif key in arrivals:
                plots.show_context(model)
            else:
                continue
            if key in spectra:
                spectra[key].draw(model, key, completed)
            if not overlay and model.moving_bounds is None:
                plots.fit_y(bounds, refit=self._fit_on_arrival or "fit_y" in layers)
        if not changed:
            return
        if self.overlay and not self.overlay.isHidden():
            self.overlay.draw(tuple(self.plots.values()), layers)
            self.overlay.fit_y(
                bounds,
                refit=self._fit_on_arrival
                or ("fit_y" in layers and "lock" not in layers),
            )
        if s.readout not in changed:
            return
        self._update_controls()
        measured = model.current
        if model.moving_bounds is not None:
            text = "Preview · Release to update measurements for this window."
        elif measured is None:
            text = (
                "Pending…"
                if model.request(s.window_id, s.roi_id, s.readout)
                else "Missing channel for this ROI."
            )
        elif measured.diagnostic:
            text = f"Measurement failed · {measured.diagnostic}"
        elif measured.result is None:
            text = "Excluded · " + "; ".join(reason for _, reason in measured.scopes)
        else:
            text = self._summary(measured.result, model.time_unit)
        self.summary.setText(("Preview · " if model.preview else "") + text)

    @staticmethod
    def _summary(result: ObservationResult, unit: str) -> str:
        peak, obs = result.peak, result.observation
        period = peak.timing.crossing_to_crossing_mean_s
        counts = (
            "Counts unavailable"
            if peak.n_cycles is None
            else f"{peak.n_cycles} complete cycles"
        )
        timing = (
            f"{time_text(period, unit)} crossing interval"
            + (
                ""
                if peak.timing.enough_adjacent_intervals
                else " · too few adjacent intervals"
            )
            if period is not None
            else f"Timing unavailable · {status_text(result, peak.timing.status)}"
        )
        samples = f"{obs.time_s.size} samples  ·  "
        cutoff = result.settings.detector_input.lowpass_cutoff_hz
        smoothing = ""
        if cutoff is not None:
            factor, frequency = frequency_scale(unit)
            value = f"{cutoff * factor:g}"
            if value == "1" and unit == "min":
                frequency = "cycle/min"
            smoothing = f"  ·  Detector low-pass {value} {frequency}"
        status = status_text(result, peak.status).rstrip(".")
        if peak.n_cycles is None:
            return f"{samples}Peak detector  ·  {counts}  ·  {status}{smoothing}"
        if skipped := peak.n_unanalyzed_segments:
            status += f"  ·  {skipped} of {len(peak.segments)} segments skipped"
        return (
            f"{samples}Peak detector  ·  {counts}  ·  {status}  ·  {timing}{smoothing}"
        )

    def choose_export(self) -> None:
        """Export the saved project, or the displayed result for a single recording."""
        if self.model and self.export_action.isEnabled():
            parent = W.QFileDialog.getExistingDirectory(self, "Folder for this export")
            if parent:
                try:
                    saved = self.model.export(Path(parent))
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
