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
from PySide6.QtGui import QAction, QActionGroup, QCloseEvent, QKeyEvent, QKeySequence

from oscarkit import Draft, Project, ProjectConflictError, create_example
from oscarkit.io import (
    LayoutOptions,
    load_column_mapping,
    load_settings,
    read_roi_outlines,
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

from .availability import detector_details, trace_summary
from .bounds import BoundsEditor, Grips
from .cohort_view import CohortView
from .dialogs import add_window, reconcile_source
from .display import DisplayMenu, restore_display, save_display
from .explorer import Explorer
from .folders import add_recording, open_folders
from .inclusion import InclusionMenu, edit_inclusion, exclusion_text
from .jobs import BackgroundCompute, BackgroundExport
from .metadata import MetadataDialog, TermEdit
from .model import (
    BaselineShortcuts,
    ComputeService,
    InspectorModel,
    ModelEvent,
    Navigation,
)
from .overlay import ReadoutOverlay
from .plots import Bounds, ReadoutPlots
from .preferences import RecordingView
from .results_view import ResultsBrowser
from .sample_exclusions import SampleExclusionsDialog
from .save import SaveDialog
from .settings import SettingsDialog
from .sources import MappingOptions, read_path
from .spectrum import SpectrumPanel
from .style import PlotStyle


class _PlotStack(W.QWidget):
    """Let only the plots scroll when wrapped captions no longer fit."""

    @override
    def heightForWidth(self, width: int) -> int:
        # PlotWidget's preferred height would force scrolling even with room.
        layout = self.layout()
        return layout.minimumHeightForWidth(width) if layout else -1


class Inspector(W.QMainWindow):
    """Forward edits to a model and render its current measurements."""

    def __init__(self, compute: ComputeService | None = None) -> None:
        super().__init__()
        self.setWindowTitle("OscarKit")
        self.resize(1140, 730)
        self.model: InspectorModel | None = None
        self._saving = False
        self.compute = compute or BackgroundCompute(self)
        self.exporter = BackgroundExport(self)
        self.exporter.finished.connect(self._export_finished)
        self.export_progress = W.QLabel()
        self.export_progress.setTextFormat(Qt.TextFormat.PlainText)
        self.export_progress.setMaximumWidth(480)
        self.export_progress.hide()
        self.statusBar().addPermanentWidget(self.export_progress)
        # A generated export path can be wider than the window.
        self.statusBar().messageChanged.connect(self.statusBar().setToolTip)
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
        self.file_bar = toolbar
        toolbar.setMovable(False)
        self.open_action = toolbar.addAction("Open recording…", self.choose_recording)
        self.open_action.setShortcut(QKeySequence.StandardKey.Open)
        open_example = toolbar.addAction("Open example…", self.open_example)
        open_project = toolbar.addAction("Open project…", self.choose_project)
        file_menu = self.menuBar().addMenu("File")
        file_menu.addAction(self.open_action)
        self.folders_action = file_menu.addAction(
            "Open recording folders…", self.choose_folders
        )
        self._open_actions = (
            self.open_action,
            self.folders_action,
            open_example,
            open_project,
        )
        file_menu.addAction(open_example)
        file_menu.addAction(open_project)
        file_menu.addSeparator()
        self.add_recording_action = file_menu.addAction(
            "Add recording…", self.choose_add_recording
        )
        self.save_action = file_menu.addAction(
            "Save project", lambda: self.save_project()
        )
        self.save_action.setShortcut(QKeySequence.StandardKey.Save)
        self.save_as_action = file_menu.addAction(
            "Save as project…", lambda: self.save_project(save_as=True)
        )
        self.include_workbook = file_menu.addAction("Include Excel feature workbook")
        self.include_workbook.setCheckable(True)
        self.include_workbook.setToolTip("Write features.xlsx alongside the CSV tables")
        self.export_action = file_menu.addAction("Export result…", self.choose_export)
        self.reimport_action = file_menu.addAction(
            "Re-import source…", self.choose_reimport
        )
        self.outlines_action = file_menu.addAction(
            "Attach ROI outlines…", self.choose_outlines
        )
        self.remove_outlines_action = file_menu.addAction(
            "Remove ROI outlines", self.remove_outlines
        )
        edit_menu = self.menuBar().addMenu("Edit")
        self.settings_dialog: SettingsDialog | None = None
        self.undo_action = edit_menu.addAction("Undo", self._undo)
        self.undo_action.setShortcut(QKeySequence.StandardKey.Undo)
        self.redo_action = edit_menu.addAction("Redo", self._redo)
        self.redo_action.setShortcut(QKeySequence.StandardKey.Redo)
        self.metadata_action = edit_menu.addAction(
            "Recording metadata…", self._edit_metadata
        )
        self.add_window_action = edit_menu.addAction("Add window…", self._add_window)
        self.condition_action = edit_menu.addAction(
            "Window condition", self._focus_condition
        )
        self.inclusion_menu = InclusionMenu(self)
        self.inclusion_menu.requested.connect(self._edit_inclusion)
        self.inclusion_menu.samples.triggered.connect(self._edit_samples)
        edit_menu.addMenu(self.inclusion_menu)
        self.view_menu = DisplayMenu(self)
        self.menuBar().addMenu(self.view_menu)
        self.settings_menu = self.menuBar().addMenu("Settings")
        self.settings_menu.addSection("Project measurements")
        self.settings_action = self.settings_menu.addAction(
            "Measurement settings…", self._settings
        )
        self.settings_action.setIconText("Settings…")
        self.settings_action.setToolTip("Preview measurement settings for the project")
        self.baselines: dict[str, QActionGroup] = {}
        self._display_section = self.settings_menu.addSection("Display only")
        self.settings_menu.addAction(self.view_menu.show_points)
        self.view_menu.changed.connect(self._display_changed)
        self.view_menu.annotations_changed.connect(self._annotations_changed)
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
        layout.setContentsMargins(8, 5, 8, 4)
        self.controls = W.QSplitter()
        self.controls.setChildrenCollapsible(False)
        layout.addWidget(self.controls, 1)
        self.explorer = Explorer()
        self.controls.addWidget(self.explorer)
        canvas = W.QWidget()
        self.tabs = W.QTabWidget()
        self.tabs.setDocumentMode(True)
        self.tabs.addTab(canvas, "Traces")
        self.cohort = CohortView()
        self.tabs.addTab(self.cohort, "Cohort")
        self.results = ResultsBrowser(self.tabs)
        self.results.features.inspect.connect(self._inspect_result)
        self.project_settings = W.QPushButton(self.settings_action.text())
        self.project_settings.setToolTip(self.settings_action.toolTip())
        self.project_settings.clicked.connect(self.settings_action.trigger)
        self.settings_action.enabledChanged.connect(self.project_settings.setEnabled)
        self.tabs.setCornerWidget(self.project_settings)
        self.cohort.edit_metadata.clicked.connect(self.metadata_action.trigger)
        self.cohort.selected.connect(self._select_recording)
        self.cohort.inspect.connect(lambda: self.tabs.setCurrentIndex(0))
        self.tabs.currentChanged.connect(self._change_tab)
        self.controls.addWidget(self.tabs)
        self.controls.setStretchFactor(0, 0)
        self.controls.setStretchFactor(1, 1)
        self.controls.setSizes([238, 884])
        charts = W.QVBoxLayout(canvas)
        charts.setContentsMargins(0, 0, 0, 0)
        charts.setSpacing(3)
        self._view_tools()
        charts.addWidget(self.view_bar)
        self.selection_caption = W.QLabel()
        self.selection_caption.setTextFormat(Qt.TextFormat.PlainText)
        self.selection_caption.setWordWrap(True)
        self.selection_caption.hide()
        charts.addWidget(self.selection_caption)
        self._curation_tools(charts)
        self.plot_area = W.QScrollArea()
        self.plot_area.setFrameShape(W.QFrame.Shape.NoFrame)
        self.plot_area.setWidgetResizable(True)
        self.plot_area.setMinimumHeight(180)
        stack = _PlotStack()
        self.trace_layout = W.QHBoxLayout(stack)
        self.trace_layout.setContentsMargins(0, 0, 0, 0)
        self.trace_layout.setSpacing(3)
        self.plot_area.setWidget(stack)
        charts.addWidget(self.plot_area, 1)
        self.summary = W.QLabel(
            "Open a recording, a project or the manufactured example."
        )
        self.summary.setWordWrap(True)
        self.summary.setTextFormat(Qt.TextFormat.PlainText)
        layout.addWidget(self.summary)
        self._update_controls()

    def _select_recording(self, name: str) -> None:
        if self.model is not None:
            self.model.select(recording_id=name)

    def _inspect_result(self, key: ObservationKey) -> None:
        if (
            self.model is None
            or self.model.draft.dirty
            or self.model.preview is not None
        ):
            return
        self.model.select(
            recording_id=key.recording_id, window_id=key.window_id, roi_id=key.roi_id
        )
        self.tabs.setCurrentIndex(0)
        # Bring an off-screen result into view without changing Fit window.
        window = self.model.window
        start, end = self.time_axis.viewRange()[0]
        if start > window.start_s or end < window.end_s:
            self.time_axis.setXRange(window.start_s, window.end_s, padding=0.04)

    def _change_tab(self, index: int) -> None:
        model = self.model
        if model is None:
            return
        if model.traces_visible and index != 0 and not self._finish_window():
            self.tabs.setCurrentIndex(0)
            return
        # Leave the plotted recording and window in place. Returning to
        # the same trace must not refit a manually zoomed active window.
        self.summary.setVisible(index == 0)
        if model.traces_visible == (index == 0):
            # Switching between project tables needs no new trace requests.
            self._changed(ModelEvent())
        else:
            model.show_traces(index == 0)

    def _view_tools(self) -> None:
        """Reuse the menu actions so shortcuts and buttons have one state."""
        self.view_bar = W.QToolBar("View")
        bar = self.view_bar
        bar.setMovable(False)
        bar.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
        bar.setStyleSheet(
            "QToolBar { spacing: 1px }"
            "QToolBar::separator { background: palette(mid); margin: 4px; width: 1px }"
        )
        self.view_menu.addSeparator()
        self.panel_action = self.view_menu.addAction("Explorer")
        self.panel_action.setCheckable(True)
        self.panel_action.setChecked(True)
        self.panel_action.setToolTip("Show or hide the project explorer")
        self.panel_action.toggled.connect(self._toggle_panel)
        bar.addAction(self.panel_action)
        bar.addSeparator()
        bar.addAction(self.view_menu.fit)
        bar.addAction(self.view_menu.follow)
        bar.addSeparator()

        # Standard actions also appear in the overflow menu on narrow screens.
        def toggle(key: str) -> W.QToolButton:
            action = self.view_menu.options[key]
            bar.addAction(action)
            button = bar.widgetForAction(action)
            assert isinstance(button, W.QToolButton)
            return button

        self.overlay_button = toggle("overlay")
        bar.addAction(self.view_menu.options["separate"])
        bar.addAction(self.view_menu.options["spectrum"])
        bar.addSeparator()
        self.point_toggle = toggle("events")
        bar.addAction(self.view_menu.show_points)
        self._settings_separator = bar.addSeparator()

    def _toggle_panel(self, visible: bool) -> None:
        """Preserve the current task when expanding the plotting area."""
        self.explorer.setVisible(visible)
        self.selection_caption.setVisible(not visible)

    def _curation_tools(self, charts: W.QVBoxLayout) -> None:
        """Keep edits to the recording beside the traces they affect."""
        actions = W.QWidget()
        edits = W.QHBoxLayout(actions)
        edits.setContentsMargins(0, 0, 0, 0)
        edits.setSpacing(4)
        self._space_for_window = False
        self.add_window_button = W.QPushButton(self.add_window_action.text())
        self.add_window_button.clicked.connect(self.add_window_action.trigger)
        edits.addWidget(self.add_window_button)
        edits.addSpacing(4)
        label = W.QLabel("Condition")
        self.condition = TermEdit()
        self.condition.setAccessibleName("Condition")
        self.condition.setToolTip(
            "The window conditions in time order form the recording's protocol."
        )
        self.condition.setMaximumWidth(150)
        self.condition.setMinimumWidth(86)
        self.condition.setPlaceholderText("Label window")
        label.setBuddy(self.condition)
        edits.addWidget(label)
        edits.addWidget(self.condition)
        self.condition.textEdited.connect(self._update_controls)
        self.condition.editingFinished.connect(self._condition_entered)
        self.condition.suggestions.activated.connect(self._finish_condition)
        self.allow_crossing = W.QCheckBox("Allow mark crossing")
        self.allow_crossing.setToolTip(
            "Let this window extend past a protocol mark during a solution delay. "
            "Free the samples in the adjacent window first."
        )
        self.allow_crossing.clicked.connect(self._set_crossing)
        edits.addWidget(self.allow_crossing)
        self.bounds = BoundsEditor()
        self.bounds.entered.connect(self._trim)
        self.bounds.step.connect(self._step_bound)
        for field in self.bounds.fields:
            field.textEdited.connect(self._update_controls)
        self.inclusion_button = W.QPushButton("Inclusion and notes")
        self.inclusion_button.setMenu(self.inclusion_menu)
        trailing = W.QHBoxLayout()
        trailing.addWidget(self.bounds)
        trailing.addWidget(self.inclusion_button)
        trailing.addStretch()
        row = W.QFormLayout()
        row.setRowWrapPolicy(W.QFormLayout.RowWrapPolicy.WrapLongRows)
        row.setHorizontalSpacing(12)
        row.setVerticalSpacing(3)
        row.addRow(actions, trailing)
        charts.addLayout(row)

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
        """Return the first readout in project order for single-trace callers."""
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

    def choose_add_recording(self) -> None:
        """Extend the draft without replacing pending edits or project settings."""
        model = self.model
        if model is None or not self._finish_window():
            return
        path, _ = W.QFileDialog.getOpenFileName(
            self, "Add recording", "", "Recordings (*.xls *.xlsx *.csv)"
        )
        if not path:
            return
        try:
            changed = add_recording(self, model.draft, Path(path))
        except (OSError, ValueError) as exc:
            W.QMessageBox.warning(self, "Could not add recording", str(exc))
            return
        if changed is not None:
            # A fresh acquisition can reuse the ID of an undone addition.
            name = changed.recording.recording_id
            model.positions.pop(name, None)
            model.views.pop(name, None)
            if self._displayed == name:
                self._displayed = None
            model.apply(lambda _: changed)
            self.statusBar().showMessage(
                f"Added {changed.recording.recording_id}. Use Save project to keep it."
            )

    def choose_folders(self) -> None:
        """Start a project from one or more recording folders."""
        location = W.QFileDialog.getExistingDirectory(
            self, "Recording folder or parent folder"
        )
        if not location:
            return
        try:
            draft = open_folders(self, Path(location))
        except (OSError, ValueError) as exc:
            W.QMessageBox.warning(self, "Could not open recording folders", str(exc))
            return
        if draft is not None and self._finish_editing():
            self._open(draft, None)
            self.statusBar().showMessage(
                f"Recordings opened: {len(draft.recordings)}. "
                "Use Save project to keep them."
            )

    def choose_outlines(self) -> None:
        """Attach an explicitly chosen ROI file to the active recording."""
        model = self.model
        if model is None or not self._finish_window():
            return
        name = model.selection.recording_id
        filename, _ = W.QFileDialog.getOpenFileName(
            self, f"ROI outlines for {name}", "", "ROI outlines (*.RGN *.rgn)"
        )
        if not filename:
            return
        try:
            outlines = read_roi_outlines(filename)
            model.apply(lambda d: d.set_roi_outlines(outlines))
        except (OSError, ValueError) as exc:
            W.QMessageBox.warning(self, "Could not attach ROI outlines", str(exc))
            return
        self.statusBar().showMessage(
            f"{name} · {outlines.filename} · "
            f"{len(self.explorer.roi_map.boxes)} matched outlines"
        )

    def remove_outlines(self) -> None:
        """Restore the workbook estimates as one undoable edit."""
        if self.model is not None and self._finish_window():
            self.model.apply(lambda d: d.set_roi_outlines(None))
            self.statusBar().showMessage("Using the workbook estimates.")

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
            f"  ·  Initial windows: {len(draft.windows)}"
            + (f"  ·  {issues}" if issues else "")
        )
        return True

    def _open(self, draft: Draft, project: Project | None) -> None:
        self._remember_view()
        if self._unsubscribe:
            self._unsubscribe()
        with QSignalBlocker(self.tabs):
            self.tabs.setCurrentIndex(0)
        self.summary.show()
        self.cohort.reset(draft)
        self.results.reset()
        self.model = InspectorModel(draft, project, self.compute)
        restore_display(self.model)
        self.view_menu.restore(self.model.preferences, len(draft.readouts))
        self.view_menu.options["overlay"].setVisible(len(draft.readouts) == 2)
        self._unsubscribe = self.model.subscribe(self._changed)
        self._displayed = None
        self._baseline_menus(self.model)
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
            plots = ReadoutPlots(
                spec, model.readout_names[spec.key], index, self.plot_style
            )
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
        if model is None:
            return
        window = model.window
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
        self._summary_tip("")
        self.summary.setText(
            f"Preview · {self.bounds.sample_text} · Release to measure."
        )
        if first:
            # Clear affected results immediately. Subsequent moves update only
            # grips, shading and the sample count until mouse release.
            self._arrivals.clear()
            self.draw_results()

    def _finish_drag(self) -> None:
        if self.model and self.model.moving_bounds is not None:
            self._trim(*self.model.moving_bounds)

    def _finish_window(self) -> bool:
        if self.model is None:
            return True
        if self.model.moving_bounds is not None:
            return False
        pair = self.bounds.pending()
        self._finish_condition()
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

    def _annotations_changed(self) -> None:
        """Refresh markers and states, leaving zoom, selection and draft alone."""
        if self.model is None:
            return
        self.model.preferences = self.view_menu.preferences()
        if not self.model.traces_visible:
            return
        for plots in self.plots.values():
            plots.show_annotations(self.model)
        if self.overlay and not self.overlay.isHidden():
            self.overlay.show_annotations(
                tuple(self.plots.values()), self.model.preferences.layers
            )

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
        if self.model and self.view_menu.follow.isChecked():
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
            # Qt also steps a focused tree or list on Alt+Up/Down.
            if (
                event.modifiers() == alt
                and event.key() in (Qt.Key.Key_Up, Qt.Key.Key_Down)
                and self.explorer.isAncestorOf(watched)
            ):
                return True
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
        s = model.selection
        self.selection_caption.setText(self.explorer.display(model, self.plot_style))
        self.condition.setText(model.window.condition)
        self.condition.suggest_conditions(model.draft)
        self.allow_crossing.setVisible(bool(model.draft.recording.marks))
        self.allow_crossing.setChecked(model.window.allow_mark_crossing)
        self.bounds.display(model, model.window.start_s, model.window.end_s)
        for key, group in self.baselines.items():
            self._show_baseline(
                group,
                model.baseline_shortcuts(key),
                model.analysis.settings_for(key).baseline,
            )
        if self.tabs.currentWidget() is self.cohort:
            self.cohort.display(model.draft)
        self.results.display(
            model.draft,
            self.cohort.unit_field.currentData(),
            preview=model.preview is not None,
        )
        if not model.traces_visible:
            self._update_controls()
            return
        switching = self._displayed != s.recording_id
        state = model.views.get(s.recording_id, RecordingView())
        if switching:
            self._capture()
            self._displayed = s.recording_id
            self.view_menu.follow.setChecked(state.follow)
        self._fit_on_arrival = False
        layers = model.preferences.layers
        overlay = self.overlay is not None and "overlay" in layers
        if self.overlay:
            self.overlay.setVisible(overlay)
            if overlay:
                self.overlay.show_recording(model)
        for plots in self.plots.values():
            plots.setVisible(not overlay)
        self._space_for_window = model.draft.unused_bounds() is not None
        self.add_window_button.setToolTip(
            "Add a window over unassigned samples"
            if self._space_for_window
            else "All samples belong to windows. Trim a window to free samples first."
        )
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
        if self._active_bounds() and (switching or changed_window):
            self._fit_time()
        elif switching:
            if state.time_range_s is None:
                self._fit_time()
            else:
                self.time_axis.setXRange(*state.time_range_s, padding=0)

    def _baseline_menus(self, model: InspectorModel) -> None:
        """Give each readout its own shortcuts alongside the settings dialog."""
        for group in self.baselines.values():
            menu = group.parent()
            assert isinstance(menu, W.QMenu)
            self.settings_menu.removeAction(menu.menuAction())
            menu.deleteLater()
        self.baselines.clear()
        for spec in model.draft.readouts:
            label = model.readout_names[spec.key].replace("&", "&&")
            menu = W.QMenu(
                f"Baseline for {label} · all recordings",
                self.settings_menu,
            )
            self.settings_menu.insertMenu(self._display_section, menu)
            group = QActionGroup(menu)
            self.baselines[spec.key] = group
            for name in ("None", "Subtract constant", "Custom fit"):
                action = menu.addAction(name)
                action.setCheckable(True)
                group.addAction(action)
            group.triggered.connect(
                lambda action, key=spec.key: self._set_baseline(key, action)
            )
            self.settings_action.enabledChanged.connect(menu.setEnabled)
            menu.setEnabled(self.settings_action.isEnabled())

    @staticmethod
    def _show_baseline(
        group: QActionGroup, choices: BaselineShortcuts, active: BaselineSettings
    ) -> None:
        off, constant, custom = group.actions()
        off.setData(choices.off)
        constant.setData(choices.constant)
        custom.setVisible(choices.custom is not None)
        custom.setData(choices.custom)
        if fit := choices.custom:
            label = (
                f"Degree {fit.fit.degree}"
                if isinstance(fit.fit, PolynomialFit)
                else "Anchored filter"
            )
            custom.setText(f"{label}, {fit.correction}")
        for action in group.actions():
            action.setChecked(action.data() == active)

    def _update_controls(self) -> None:
        draft = self.draft
        editing = self.settings_dialog is not None
        exporting = self.exporter.busy
        preview = self.model is not None and self.model.preview is not None
        for action in self._open_actions:
            action.setEnabled(not editing and not exporting)
        self.bounds.setEnabled(not editing)
        for grips in self._grips:
            for line in grips.lines:
                line.setVisible(not editing and self.model is not None)
        pending = self.bounds.pending() is not None or (
            self.model is not None
            and self.condition.text() != self.model.window.condition
        )
        self.export_action.setText(
            "Export saved project…"
            if editing and self.project
            else "Export project…"
            if self.project is not None
            else "Export result…"
        )
        moving = self.model is not None and self.model.moving_bounds is not None
        self.include_workbook.setEnabled(draft is not None and not exporting)
        self.export_action.setEnabled(
            not exporting
            and not pending
            and not moving
            and (
                draft is not None and not draft.dirty
                if self.project
                else not editing and bool(self._available_readouts())
            )
        )
        self.controls.setVisible(draft is not None)
        self.view_bar.setVisible(draft is not None)
        self.file_bar.setVisible(draft is None)
        self.panel_action.setEnabled(draft is not None)
        # A standalone file opens straight onto its traces.
        cohort = draft is not None and (
            self.project is not None
            or len(draft.recordings) > 1
            or bool(draft.metadata_fields)
        )
        self.tabs.setTabVisible(1, cohort)
        self.results.set_available(self.project is not None)
        self.tabs.tabBar().setVisible(cohort)
        # The menu action stays available from either tab. A single file has
        # no tab bar, so give the same command a compact toolbar button there.
        self.project_settings.setVisible(cohort)
        standalone = draft is not None and not cohort
        self._settings_separator.setVisible(standalone)
        if standalone and self.settings_action not in self.view_bar.actions():
            self.view_bar.addAction(self.settings_action)
        elif not standalone and self.settings_action in self.view_bar.actions():
            self.view_bar.removeAction(self.settings_action)
        traces = self.model is not None and self.model.traces_visible
        self.view_menu.fit.setEnabled(traces)
        self.view_menu.follow.setEnabled(traces)
        self.save_action.setEnabled(
            draft is not None
            and not exporting
            and not editing
            and not moving
            and (pending or draft.dirty or self.project is None)
        )
        self.save_as_action.setEnabled(
            draft is not None and not editing and not exporting
        )
        self.settings_action.setEnabled(
            draft is not None and not moving and not editing
        )
        can_change = draft is not None and not editing and not moving
        self.add_recording_action.setEnabled(can_change)
        self.metadata_action.setEnabled(can_change)
        self.cohort.edit_metadata.setEnabled(can_change)
        # Result rows can be filtered independently of the explorer.
        can_edit_selection = can_change and not self.results.active
        self.reimport_action.setEnabled(can_edit_selection)
        self.inclusion_menu.setEnabled(can_edit_selection)
        self.inclusion_button.setEnabled(can_change)
        self.outlines_action.setEnabled(
            can_edit_selection and bool(self.explorer.roi_map.boxes)
        )
        self.remove_outlines_action.setEnabled(
            can_edit_selection
            and draft is not None
            and draft.recording.roi_outlines is not None
        )
        self.undo_action.setEnabled(
            not editing and draft is not None and draft.can_undo
        )
        self.redo_action.setEnabled(
            not editing and draft is not None and draft.can_redo
        )
        self.add_window_action.setEnabled(
            can_change and traces and self._space_for_window
        )
        self.add_window_button.setEnabled(self.add_window_action.isEnabled())
        self.condition_action.setEnabled(can_change and traces)
        self.condition.setEnabled(can_change)
        self.allow_crossing.setEnabled(can_change)
        if draft is not None and self.model is not None:
            self.inclusion_menu.display(self.model)
            name = (
                draft.recording.source.filename
                if self.project is None
                else self.project.path.name
            )
            # Keep the edit target visible when scrolling or collapsing a family.
            s = self.model.selection
            window = s.window_id
            prefix = "Preview · " if preview else ""
            self.setWindowTitle(
                f"{prefix}{name}{' *' if draft.dirty else ''} — "
                f"{s.recording_id} · {window} · {s.roi_id} — OscarKit"
            )

    def _edit_metadata(self) -> None:
        model = self.model
        if model is None or not self._finish_window():
            return
        dialog = MetadataDialog(self, model.draft)
        try:
            if dialog.exec() == W.QDialog.DialogCode.Accepted:
                changed = dialog.changed
                if changed is not None and changed is not model.draft:
                    model.apply(lambda _: changed)
        finally:
            dialog.deleteLater()

    def _add_window(self) -> None:
        if self.model and self._finish_window():
            edited = add_window(self, self.model.draft, self.model.time_unit)
            if edited:
                draft, name = edited
                self.model.apply(lambda _: draft, window_id=name)

    def _focus_condition(self) -> None:
        self.condition.setFocus()
        self.condition.selectAll()

    def _condition_entered(self) -> None:
        # Return reaches the line edit before the popup activates the choice.
        # Committing the typed prefix too would create a second undo step.
        popup = self.condition.suggestions.popup()
        if (
            self.condition.hasFocus()
            and popup is not None
            and popup.isVisible()
            and popup.currentIndex().isValid()
        ):
            return
        self._finish_condition()

    def _finish_condition(self) -> None:
        model = self.model
        if model is None or self.condition.text() == model.window.condition:
            return
        label = self.condition.text().strip()
        if label != model.window.condition:
            window = replace(model.window, condition=label)
            model.apply(lambda d: d.set_window(window))
        else:
            self.condition.setText(label)
            self._update_controls()

    def _set_crossing(self, checked: bool) -> None:
        model = self.model
        if model is None:
            return
        window = replace(model.window, allow_mark_crossing=checked)
        try:
            model.apply(lambda d: d.set_window(window))
        except ValueError as exc:
            self.allow_crossing.setChecked(model.window.allow_mark_crossing)
            self.statusBar().showMessage(str(exc))
        else:
            self.statusBar().clearMessage()

    def _edit_inclusion(self, scope: str) -> None:
        model = self.model
        if model and self._finish_window():
            draft = edit_inclusion(self, model, scope)
            if draft is not None:
                model.apply(lambda _: draft)

    def _edit_samples(self) -> None:
        model = self.model
        if model and self._finish_window():
            dialog = SampleExclusionsDialog(self, model, self.plot_style)
            if dialog.exec() and (draft := dialog.changed) is not None:
                model.apply(lambda _: draft)
            dialog.deleteLater()

    def _settings(self) -> None:
        model = self.model
        if model is None or not self._finish_window():
            return
        dialog = SettingsDialog(
            self, model.draft, model.draft.readouts[0].key, model.time_unit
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

    def _set_baseline(self, key: str, action: QAction) -> None:
        if self.model:
            self.model.apply(
                lambda d: d.set_settings(
                    replace(d.settings_for(key), baseline=action.data()),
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
        if (
            self._saving
            or self.exporter.busy
            or self.settings_dialog is not None
            or not self._finish_window()
        ):
            return False
        draft = self.draft
        if draft is None or self.model is None:
            return False
        self._saving = True
        try:
            project = None if save_as else self.project
            if project is None:
                name = draft.project_id + "-project"
                path, _ = W.QFileDialog.getSaveFileName(
                    self, "Name a new project folder", name
                )
                if not path:
                    return False
                destination = Path(path)
            else:
                destination = project.path
            saved = SaveDialog(self, draft, destination, project).save()
            if saved is None:
                return False
            self.model.accept_save(saved)
        except ProjectConflictError as exc:
            W.QMessageBox.warning(
                self,
                "Project changed on disk",
                f"{exc}. Your edits are still open. "
                "Use File → Save as project… to save a copy.",
            )
            return False
        except Exception as exc:
            W.QMessageBox.warning(self, "Could not save project", str(exc))
            return False
        finally:
            self._saving = False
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
        if self.exporter.busy:
            self.statusBar().showMessage("Wait for the export to finish first.")
            return False
        if self.settings_dialog is not None:
            self.settings_dialog.raise_()
            self.settings_dialog.activateWindow()
            self.statusBar().showMessage("Apply or cancel measurement settings first.")
            return False
        if not self._finish_window():
            return False
        if self.draft is None or not self.draft.dirty:
            return True
        buttons = W.QMessageBox.StandardButton
        action = W.QMessageBox.question(
            self,
            "Unsaved edits",
            "Save all project edits before continuing?",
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
        if not self._saving and self._finish_editing():
            self._remember_view()
            self._redraw.stop()
            app = W.QApplication.instance()
            if app:
                app.removeEventFilter(self)
            if isinstance(self.compute, BackgroundCompute):
                self.compute.stop()
            self.results.worker.stop()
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
        self._update_controls()
        if model.moving_bounds is not None:
            return  # Keep the live sample count while other results arrive.
        lines = []
        details = []
        for spec in model.draft.readouts:
            measured = model.for_readout(spec.key)
            if measured is None:
                text = (
                    "Pending…"
                    if model.request(s.window_id, s.roi_id, spec.key)
                    else "Missing channel for this ROI."
                )
            elif measured.diagnostic:
                text = f"Measurement failed · {measured.diagnostic}"
            elif measured.result is None:
                text = exclusion_text(measured.scopes)
            else:
                text = trace_summary(measured.result, model.time_unit)
                details.append(detector_details(measured.result, model.time_unit))
            prefix = "Preview · " if model.preview else ""
            lines.append(f"{prefix}{model.readout_names[spec.key]}  ·  {text}")
        self.summary.setText("\n".join(lines))
        self._summary_tip("\n\n".join(details))

    def _summary_tip(self, details: str) -> None:
        previous = self.summary.toolTip()
        if previous and previous != details and W.QToolTip.text() == previous:
            W.QToolTip.hideText()
        self.summary.setToolTip(details)

    def _available_readouts(self) -> dict[str, str]:
        if self.model is None:
            return {}
        return {
            self.model.readout_names[r.key]: r.key
            for r in self.model.draft.readouts
            if (item := self.model.for_readout(r.key)) and item.result is not None
        }

    def choose_export(self) -> None:
        """Choose a readout only when exporting one result from a single file."""
        if self.model and self.export_action.isEnabled():
            readout = None
            if self.project is None and len(self.model.draft.readouts) > 1:
                choices = self._available_readouts()
                choice, ok = W.QInputDialog.getItem(
                    self,
                    "Export result",
                    "Readout",
                    list(choices),
                    0,
                    False,
                )
                if not ok:
                    return
                readout = choices[choice]
            parent = W.QFileDialog.getExistingDirectory(self, "Folder for this export")
            if parent:
                try:
                    request = self.model.export_request(
                        readout=readout,
                        include_workbook=self.include_workbook.isChecked(),
                    )
                    self.exporter.start(request, Path(parent))
                    self.statusBar().clearMessage()
                    self.export_progress.setText(f"Exporting {request.label}…")
                    self.export_progress.setToolTip(self.export_progress.text())
                    self.export_progress.show()
                    self._update_controls()
                except (OSError, ValueError) as exc:
                    W.QMessageBox.warning(self, "Could not export", str(exc))

    def _export_finished(self, label: str, path: Path | None, error: str) -> None:
        self.export_progress.hide()
        self._update_controls()
        if path is None:
            self.statusBar().showMessage(f"Export failed · {label}")
            W.QMessageBox.warning(self, "Could not export", f"{label}\n{error}")
        else:
            self.statusBar().showMessage(f"Exported {label} to {path}")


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
