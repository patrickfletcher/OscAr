"""Draw library samples at their native times. Break lines at gaps and run ends."""

from collections.abc import Iterable
from typing import Any

import numpy as np
import pyqtgraph as pg  # type: ignore[import-untyped]
from numpy.typing import NDArray
from PySide6 import QtWidgets as W
from PySide6.QtCore import Qt
from PySide6.QtGui import QColor

from oscarkit.model import ReadoutSpec, Recording
from oscarkit.results import ObservationResult

from .model import InspectorModel
from .points import Point, event_point_tooltip, event_points
from .preferences import TIME_UNITS
from .style import PlotStyle, pen

type Array = NDArray[np.float64]
type Trace = tuple[Array, Array]


def display_trace(time: Array, values: Array, gap_s: float) -> Trace:
    """Insert line breaks only in the display arrays."""
    breaks = np.flatnonzero(np.diff(time) > gap_s) + 1
    if not breaks.size:
        return time, values
    return np.insert(time, breaks, np.nan), np.insert(values, breaks, np.nan)


def joined(traces: Iterable[Trace]) -> Trace:
    """Separate different runs and windows even if the samples are adjacent."""
    times: list[Array] = []
    values: list[Array] = []
    for x, y in traces:
        if times:
            times.append(np.array([np.nan]))
            values.append(np.array([np.nan]))
        times.append(x)
        values.append(y)
    if not times:
        return np.array([]), np.array([])
    return np.concatenate(times), np.concatenate(values)


def detector_trace(results: Iterable[ObservationResult], gap_s: float) -> Trace:
    """Keep the detector's own retained runs and native sample offsets."""
    traces = []
    for result in results:
        obs = result.observation
        for segment in result.prepared.segments:
            for start, stop in segment.runs:
                part = slice(start - obs.sample_offset, stop - obs.sample_offset)
                traces.append(
                    display_trace(obs.time_s[part], result.prepared.values[part], gap_s)
                )
    return joined(traces)


def panel(style: PlotStyle) -> Any:
    """Make a trace axis with fixed margins so the time coordinates align."""
    # Generic transforms change a curve without updating its units or events.
    plot = pg.PlotWidget(background=style.background, enableMenu=False)
    plot.showGrid(x=True, y=True, alpha=0.12)
    plot.setMinimumSize(160, 90)
    plot.getAxis("left").setWidth(84)
    for side in ("left", "bottom"):
        axis = plot.getAxis(side)
        axis.setPen(style.context)
        axis.setTextPen(style.foreground)
        axis.enableAutoSIPrefix(False)
    return plot


class ReadoutPlots(W.QWidget):
    """Own the reusable plots and items for one declared readout."""

    def __init__(self, spec: ReadoutSpec, index: int, style: PlotStyle) -> None:
        super().__init__()
        self.spec = spec
        self.plot_style = style
        self.index = index
        self.title = W.QLabel()
        self.title.setTextFormat(Qt.TextFormat.PlainText)
        self.title.setWordWrap(True)
        self.title.setStyleSheet("font-weight: 600; padding: 3px")
        layout = W.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(2)
        layout.addWidget(self.title)
        self.raw = panel(style)
        self.corrected = panel(style)
        self.detector = panel(style)
        self.panels = (self.raw, self.corrected, self.detector)
        for plot in self.panels:
            layout.addWidget(plot, 1)
        self.raw.setLabel("left", f"Raw ({spec.unit})", color=style.foreground)
        self.raw.getAxis("bottom").setStyle(showValues=False)
        self.raw_line = self.raw.plot(
            pen=style.raw(index),
            connect="finite",
            symbol="o",
            symbolSize=3,
            symbolBrush=style.readouts[index % len(style.readouts)],
            symbolPen=None,
        )
        self.baseline = self.raw.plot(
            pen=pen(style.baseline, 1.8, Qt.PenStyle.DashLine), connect="finite"
        )
        self.corrected_line = self.corrected.plot(
            pen=style.raw(index),
            connect="finite",
            symbol="o",
            symbolSize=3,
            symbolPen=None,
            symbolBrush=style.readouts[index % len(style.readouts)],
        )
        self.detector_line = self.corrected.plot(
            pen=pen(style.detector, 1.6, Qt.PenStyle.DashLine), connect="finite"
        )
        self.input_line = self.detector.plot(
            pen=pen(style.detector, 1.6), connect="finite"
        )
        self.markers = pg.ScatterPlotItem(
            hoverable=True,
            tip=event_point_tooltip,
            hoverSize=13,
            hoverPen=pen(style.focus, 2),
        )
        # pyqtgraph reuses a rendered symbol when the pen and brush are shared.
        self._symbols = {
            name: (pg.mkPen(color), pg.mkBrush(color))
            for name, color in (("peak", style.peak), ("plateau", style.plateau))
        }
        self._hollow = pg.mkBrush(None)
        self.corrected.addItem(self.markers)
        self.markers.setZValue(10)
        self.points: list[Point] = []
        self._regions: list[tuple[Any, ...]] = []
        self._marks: list[Any] = []
        self._annotation_key: tuple[object, ...] = ()
        self._peer_results: dict[str, ObservationResult] = {}
        self._context: dict[str, tuple[Any, Any]] = {}
        self._source: Recording | None = None
        self.gap_s = 0.0
        self._scaled: set[Any] = set()
        self.separate_input(False, "s")

    def separate_input(self, visible: bool, unit: str) -> None:
        """Offer a separate detector panel while keeping events on the signal."""
        self.detector.setVisible(visible)
        for plot in self.panels:
            axis = plot.getAxis("bottom")
            if axis.scale != 1 / TIME_UNITS[unit]:
                axis.setScale(1 / TIME_UNITS[unit])
        for plot in (self.corrected, self.detector):
            label = (
                "" if visible and plot is self.corrected else f"Source time ({unit})"
            )
            if plot.getAxis("bottom").labelText != label:
                plot.setLabel("bottom", label, color=self.plot_style.foreground)

    def show_recording(self, model: InspectorModel) -> None:
        """Draw native samples before any calculation returns."""
        draft, s = model.draft, model.selection
        rec = draft.recording
        layers = model.preferences.layers
        for curve in (
            self.raw_line,
            self.corrected_line,
            self.baseline,
            self.input_line,
            self.detector_line,
        ):
            curve.opts["antialias"] = "smooth" in layers
        self.separate_input("separate" in layers, model.time_unit)
        self.detector_line.setVisible("detector" in layers)
        self.baseline.setVisible("baseline" in layers)
        gap = draft.settings_for(self.spec.key).sampling.max_gap_intervals
        # As in the prototype, never draw across a skipped acquisition.
        # Honor a stricter analysis limit too. Neither changes the samples.
        gap_s = min(1.5, gap) * rec.timebase.sampling_interval_s
        refresh = self._source is not rec or self.gap_s != gap_s
        self._source, self.gap_s = rec, gap_s
        parent = next(r.parent_id for r in draft.current.rois if r.roi_id == s.roi_id)
        present = any(
            c.channel == self.spec.expr.channel and c.roi_id == s.roi_id
            for c in rec.columns
        )
        if not present:
            self.raw_line.clear()
        peers = set()
        for col in rec.columns:
            if not present or col.channel != self.spec.expr.channel:
                continue
            if col.roi_id == s.roi_id:
                curve = self.raw_line
            else:
                if "context" not in layers:
                    continue
                peers.add(col.roi_id)
                if col.roi_id not in self._context:
                    self._context[col.roi_id] = (
                        self.raw.plot(connect="finite"),
                        self.corrected.plot(connect="finite"),
                    )
                pair = self._context[col.roi_id]
                is_parent = col.roi_id == parent
                line = pen(
                    self.plot_style.parent if is_parent else self.plot_style.context,
                    1.5 if is_parent else 1,
                    Qt.PenStyle.DashLine if is_parent else Qt.PenStyle.DotLine,
                )
                for item in pair:
                    if item.opts["pen"] != line:
                        item.setPen(line)
                        item.setZValue(-2)
                curve = pair[0]
                if not refresh and curve.xData is not None:
                    continue
            curve.setData(*display_trace(rec.timebase.time_s, col.values, self.gap_s))
        for roi, (raw, _) in self._context.items():
            if roi not in peers and raw.xData is not None:
                raw.clear()
        self._annotate(model)

    def _annotate(self, model: InspectorModel) -> None:
        # Rebuilding region graphics on every ROI change exceeded the UI budget.
        draft, s = model.draft, model.selection
        rec = draft.recording
        excluded = tuple(
            draft.exclusion_reason(w.window_id, s.roi_id) for w in draft.windows
        )
        key = (draft.windows, s.window_id, excluded, rec.marks)
        if self._annotation_key == key:
            return
        self._annotation_key = key
        while len(self._regions) > len(draft.windows):
            for plot, region in zip(self.panels, self._regions.pop(), strict=True):
                plot.removeItem(region)
        for index, window in enumerate(draft.windows):
            if index == len(self._regions):
                regions = tuple(pg.LinearRegionItem(movable=False) for _ in self.panels)
                self._regions.append(regions)
                for plot, region in zip(self.panels, regions, strict=True):
                    region.setZValue(-5)
                    plot.addItem(region, ignoreBounds=True)
            selected = window.window_id == s.window_id
            color = QColor(
                self.plot_style.excluded if excluded[index] else self.plot_style.window
            )
            color.setAlpha(34 if selected else 12)
            for bounds in self._regions[index]:
                bounds.setRegion((window.start_s, window.end_s))
                bounds.setBrush(color)
                for edge in bounds.lines:
                    edge.setPen(
                        pen(self.plot_style.window, 1) if selected else pg.mkPen(None)
                    )
        for item in self._marks:
            self.raw.removeItem(item)
        self._marks.clear()
        for mark in rec.marks:
            line_item = pg.InfiniteLine(
                pos=mark.time_s,
                pen=pen(self.plot_style.foreground, 1, Qt.PenStyle.DashLine),
                label=mark.label or "Protocol mark",
                labelOpts={
                    "color": self.plot_style.foreground,
                    "position": 0.94,
                    "fill": self.plot_style.background,
                },
            )
            self.raw.addItem(line_item, ignoreBounds=True)
            self._marks.append(line_item)

    def show_results(self, model: InspectorModel) -> None:
        """Rebuild derived curves only from measurements for the current inputs."""
        s = model.selection
        key = self.spec.key
        results: list[ObservationResult] = []
        self.points = []
        labels: list[str] = []
        for window in model.windows:
            measured = model.measurement(window, s.roi_id, key)
            name = window or "Full recording"
            if measured is None:
                state = (
                    "pending"
                    if model.request(window, s.roi_id, key)
                    else "missing channel"
                )
            elif measured.diagnostic:
                state = "failed"
            elif measured.result is None:
                state = "excluded"
            else:
                result = measured.result
                results.append(result)
                # Counts in the export include crossings even when hidden.
                before = len(self.points)
                self.points.extend(
                    event_points(result, window, model.preferences, model.time_unit)
                )
                if result.peak.n_events is None:
                    state = result.peak.status.description
                elif "events" not in model.preferences.layers:
                    state = "markers hidden"
                else:
                    shown = len(self.points) - before
                    state = "1 marker shown" if shown == 1 else f"{shown} markers shown"
            labels.append(f"{name} · {state}")
        self.title.setText(f"{self.spec.label}    |    " + "     ".join(labels))
        unit = f" ({results[0].baseline.unit})" if results else ""
        for plot, role in (
            (self.corrected, "Corrected signal"),
            (self.detector, "Detector input"),
        ):
            if plot.getAxis("left").labelText != role + unit:
                plot.setLabel("left", role + unit, color=self.plot_style.foreground)
        self.baseline.setData(
            *joined(
                display_trace(r.observation.time_s, fit, self.gap_s)
                for r in results
                if (fit := r.baseline.fitted) is not None
            )
        )
        self.corrected_line.setData(
            *joined(
                display_trace(r.observation.time_s, r.baseline.corrected, self.gap_s)
                for r in results
            )
        )
        self.input_line.setData(*detector_trace(results, self.gap_s))
        self.detector_line.setData(
            *detector_trace(
                (
                    r
                    for r in results
                    if any(seg.cutoff_hz for seg in r.prepared.segments)
                ),
                self.gap_s,
            )
        )
        self.show_context(model)
        # Newly created axes have a 0 to 1 range. Fit the first available
        # data even when the user wants to keep the scale across selections.
        for plot, curve in zip(
            self.panels,
            (self.raw_line, self.corrected_line, self.input_line),
            strict=True,
        ):
            fit_y = "fit_y" in model.preferences.layers
            if (
                plot not in self._scaled
                and curve.yData is not None
                and np.isfinite(curve.yData).any()
            ):
                plot.enableAutoRange(axis="y", enable=True)
                plot.getViewBox().updateAutoRange()
                self._scaled.add(plot)
            plot.enableAutoRange(axis="y", enable=fit_y)
        shapes = {"maximum": "t1", "minimum": "t", "up": "s", "down": "o"}
        plateau = {"maximum": "star", "minimum": "d", "up": "+", "down": "x"}
        self.corrected.getViewBox().setToolTip("")
        self.markers.setData(
            [
                {
                    "pos": (p.event.time_s, p.event.value),
                    "data": p,
                    "symbol": (shapes if p.event.detector == "peak" else plateau)[
                        p.event.kind
                    ],
                    "brush": self._hollow if p.event.censored else brush,
                    "pen": outline,
                    "size": self.plot_style.marker_size,
                }
                for p in self.points
                for outline, brush in [self._symbols[p.event.detector]]
            ]
        )

    def show_context(self, model: InspectorModel) -> None:
        """Refresh only the comparison curves whose inputs have changed."""
        s, key = model.selection, self.spec.key
        active = model.measurement(s.window_id, s.roi_id, key)
        for roi, (_, curve) in self._context.items():
            peer = model.measurement(s.window_id, roi, key)
            if (
                "context" in model.preferences.layers
                and active
                and active.result
                and roi != s.roi_id
                and peer
                and peer.result
            ):
                if self._peer_results.get(roi) is peer.result:
                    continue
                r = peer.result
                self._peer_results[roi] = r
                curve.setData(
                    *display_trace(
                        r.observation.time_s, r.baseline.corrected, self.gap_s
                    )
                )
            elif self._peer_results.pop(roi, None) is not None:
                curve.clear()
