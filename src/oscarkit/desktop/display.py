"""Keep the inspector's menu, event dialog and local preferences in step."""

import hashlib
import json
import math
from dataclasses import asdict

from PySide6 import QtWidgets as W
from PySide6.QtCore import QSettings, Signal
from PySide6.QtGui import QAction, QActionGroup

from oscarkit import Project

from .dialogs import EventPointsDialog
from .model import InspectorModel, Selection
from .preferences import TIME_UNITS, DisplayPreferences, RecordingView


def _store() -> QSettings:
    # IniFormat keeps preferences in the user's configuration folder on Windows.
    return QSettings(
        QSettings.Format.IniFormat, QSettings.Scope.UserScope, "OscarKit", "Inspector"
    )


def _key(project: Project) -> str:
    digest = hashlib.sha256(str(project.path).encode("utf-8")).hexdigest()
    return f"views/{digest}"


def save_display(model: InspectorModel) -> None:
    """Write no project files, and keep unsaved recordings in memory only."""
    if model.project is None:
        return
    payload = {
        "recording": model.selection.recording_id,
        "positions": {k: asdict(s) for k, s in model.positions.items()},
        "views": {k: asdict(v) for k, v in model.views.items()},
        "layers": sorted(model.preferences.layers),
        "time_unit": model.preferences.time_unit,
    }
    _store().setValue(_key(model.project), json.dumps(payload))


def restore_display(model: InspectorModel) -> None:
    """Ignore malformed preferences and selections removed since the last save."""
    if model.project is None:
        return
    try:
        payload = json.loads(str(_store().value(_key(model.project), "{}")))
    except ValueError:
        return
    if not isinstance(payload, dict):
        return
    layers = payload.get("layers")
    unit = payload.get("time_unit")
    if (
        isinstance(layers, list)
        and all(isinstance(v, str) for v in layers)
        and unit in ("source", *TIME_UNITS)
    ):
        model.preferences = DisplayPreferences(layers=frozenset(layers), time_unit=unit)
    positions, views = payload.get("positions"), payload.get("views")
    if not isinstance(positions, dict) or not isinstance(views, dict):
        return
    for entry in model.draft.recordings:
        name = entry.recording.recording_id
        saved = positions.get(name)
        if not isinstance(saved, dict):
            continue
        roi, window = saved.get("roi_id"), saved.get("window_id")
        if roi not in [r.roi_id for r in entry.rois] or window not in [
            w.window_id for w in entry.windows
        ]:
            continue
        model.positions[name] = Selection(
            recording_id=name, roi_id=roi, window_id=window
        )
        view = views.get(name)
        if isinstance(view, dict):
            bounds = view.get("time_range_s")
            if (
                isinstance(bounds, list)
                and len(bounds) == 2
                and all(
                    isinstance(v, (int, float)) and math.isfinite(v) for v in bounds
                )
                and bounds[0] < bounds[1]
            ):
                model.views[name] = RecordingView(
                    time_range_s=(bounds[0], bounds[1]),
                    follow=view.get("follow") is True,
                )
    selected = payload.get("recording")
    if isinstance(selected, str) and selected in model.positions:
        model.select(recording_id=selected)


class DisplayMenu(W.QMenu):
    """Use each checkable action as the single source for its controls."""

    changed = Signal()
    annotations_changed = Signal()

    def __init__(self, parent: W.QWidget) -> None:
        super().__init__("View", parent)
        self._loading = False
        self.options: dict[str, QAction] = {}
        self.fit = self.addAction("Fit all")
        self.fit.setShortcut("Ctrl+0")
        self.follow = self.addAction("Fit window")
        self.follow.setShortcut("Ctrl+9")
        self.follow.setCheckable(True)
        self.fit.setToolTip(
            "Fit the full recording and stop following the selected window (Ctrl+0)"
        )
        self.follow.setToolTip("Fit this window and each window you select (Ctrl+9)")
        self._option(self, "fit_y", "Fit vertical axes on selection")
        self._option(self, "overlay", "Overlay readouts")
        self.options["overlay"].setIconText("Overlay")
        self._option(self, "lock", "Lock overlay scales")
        self._option(self, "separate", "Separate detector input panel")
        self.options["separate"].setIconText("Detector panel")
        self._option(self, "segments", "Segment strip", annotations=True)
        self.options["segments"].setToolTip(
            "Show the selected runs, breaks and bridges below the raw trace"
        )
        self._option(self, "exclusions", "Excluded sample markers", annotations=True)
        self.options["exclusions"].setToolTip(
            "Mark excluded values with crosses on the raw trace"
        )
        self._option(self, "states", "Plateau states", annotations=True)
        self.options["states"].setToolTip(
            "Show high, low and unknown states below the detector input"
        )
        self._option(self, "spectrum", "Reference spectrum")
        self.options["spectrum"].setIconText("Spectrum")
        self.addSeparator()
        self._option(self, "events", "Show points", annotations=True)
        self.show_points = self.addAction("Point types…")
        self.show_points.setIconText(self.show_points.text())
        self.show_points.setToolTip("Choose which event points to show")
        layers = self.addMenu("Event layers")
        for key, label in (
            ("peak", "Peak detector"),
            ("plateau", "Plateau detector"),
            ("maximum", "Maxima"),
            ("minimum", "Minima"),
            ("up", "Upward crossings"),
            ("down", "Downward crossings"),
            ("censored", "Censored points"),
        ):
            self._option(layers, key, label, annotations=True)
        self._option(self, "context", "Context ROIs")
        self._option(self, "baseline", "Fitted baseline")
        self._option(self, "detector", "Filtered detector input")
        self.addSeparator()
        units = self.addMenu("Time unit")
        self._units = QActionGroup(self)
        for unit in ("source", *TIME_UNITS):
            action = units.addAction("Source file" if unit == "source" else unit)
            action.setData(unit)
            action.setCheckable(True)
            self._units.addAction(action)
        self._units.triggered.connect(self._change)
        self._option(self, "smooth", "Smooth line edges")
        self._option(self, "dark", "Dark plots")
        self.dialog = EventPointsDialog(self.options, parent)
        self.show_points.triggered.connect(self._show_points)
        self.restore(DisplayPreferences(), 0)

    def _show_points(self) -> None:
        self.dialog.show()
        self.dialog.raise_()
        self.dialog.activateWindow()

    def _option(
        self, menu: W.QMenu, key: str, text: str, *, annotations: bool = False
    ) -> None:
        action = menu.addAction(text)
        self.options[key] = action
        action.setCheckable(True)
        action.toggled.connect(
            self._change_annotations if annotations else self._change
        )

    def _change_annotations(self) -> None:
        if not self._loading:
            self.annotations_changed.emit()

    def _change(self) -> None:
        if not self._loading:
            self.changed.emit()

    def restore(self, preferences: DisplayPreferences, count: int) -> None:
        """Synchronize menu and dialog without requesting measurements."""
        self._loading = True
        for key, action in self.options.items():
            action.setChecked(key in preferences.layers)
        for action in self._units.actions():
            action.setChecked(action.data() == preferences.time_unit)
        for key in ("overlay", "lock"):
            self.options[key].setEnabled(count == 2)
        self._loading = False

    def preferences(self) -> DisplayPreferences:
        """Read the checked actions without touching the draft."""
        return DisplayPreferences(
            layers=frozenset(
                key for key, act in self.options.items() if act.isChecked()
            ),
            time_unit=self._units.checkedAction().data(),
        )
