"""Draw library samples at their native times. Break lines at gaps and run ends."""

from collections.abc import Iterable
from dataclasses import dataclass
from typing import Any

import numpy as np
import pyqtgraph as pg  # type: ignore[import-untyped]
from numpy.typing import NDArray
from PySide6 import QtWidgets as W
from PySide6.QtCore import Qt
from PySide6.QtGui import QColor

from oscarkit.model import ReadoutSpec
from oscarkit.results import DetectorEvent, ObservationResult

from .model import InspectorModel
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


def detector_trace(results: Iterable[ObservationResult]) -> Trace:
    """Keep the detector's own retained runs and native sample offsets."""
    traces = []
    for result in results:
        obs = result.observation
        for segment in result.prepared.segments:
            for start, stop in segment.runs:
                part = slice(start - obs.sample_offset, stop - obs.sample_offset)
                traces.append((obs.time_s[part], result.prepared.values[part]))
    return joined(traces)


@dataclass(frozen=True, slots=True, kw_only=True)
class Point:
    """Keep the window and readout attached to each clickable event."""

    window: str | None
    readout: str
    event: DetectorEvent


def panel(style: PlotStyle) -> Any:
    """Make a trace axis with fixed margins so the time coordinates align."""
    plot = pg.PlotWidget(background=style.background)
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
        self.markers = pg.ScatterPlotItem()
        self.focus = pg.ScatterPlotItem(size=17, pen=pen(style.focus, 2), brush=None)
        for item in (self.markers, self.focus):
            self.corrected.addItem(item)
            item.setZValue(10)
        self.points: list[Point] = []
        self._annotations: list[tuple[Any, Any]] = []
        self._context: dict[str, tuple[Any, Any]] = {}
        self.separate_input(False)

    def separate_input(self, visible: bool) -> None:
        """Offer a separate detector panel while keeping events on the signal."""
        self.detector.setVisible(visible)
        self.corrected.setLabel("bottom", "" if visible else "Source time (s)")
        self.detector.setLabel("bottom", "Source time (s)")

    def show_recording(self, model: InspectorModel) -> None:
        """Draw native samples before any calculation returns."""
        draft, s = model.draft, model.selection
        rec = draft.recording
        gap = draft.settings_for(self.spec.key).sampling.max_gap_intervals
        self.gap_s = gap * rec.timebase.sampling_interval_s
        self.raw_line.clear()
        for pair in self._context.values():
            for curve in pair:
                curve.clear()
        parent = next(r.parent_id for r in draft.current.rois if r.roi_id == s.roi_id)
        present = any(
            c.channel == self.spec.expr.channel and c.roi_id == s.roi_id
            for c in rec.columns
        )
        for col in rec.columns:
            if not present or col.channel != self.spec.expr.channel:
                continue
            if col.roi_id == s.roi_id:
                curve = self.raw_line
            else:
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
                    item.setPen(line)
                    item.setZValue(-2)
                curve = pair[0]
            curve.setData(*display_trace(rec.timebase.time_s, col.values, self.gap_s))
        for plot, item in self._annotations:
            plot.removeItem(item)
        self._annotations.clear()
        for window in draft.windows:
            selected = window.window_id == s.window_id
            excluded = draft.exclusion_reason(window.window_id, s.roi_id)
            color = QColor(
                self.plot_style.excluded if excluded else self.plot_style.window
            )
            color.setAlpha(34 if selected else 12)
            for plot in self.panels:
                bounds = pg.LinearRegionItem(
                    values=(window.start_s, window.end_s),
                    movable=False,
                    brush=color,
                    pen=pen(self.plot_style.window, 1) if selected else pg.mkPen(None),
                )
                bounds.setZValue(-5)
                plot.addItem(bounds, ignoreBounds=True)
                self._annotations.append((plot, bounds))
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
            self._annotations.append((self.raw, line_item))

    def show_results(self, model: InspectorModel, *, crossings: bool) -> None:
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
                state = (
                    f"{result.peak.n_events} peak events"
                    if result.peak.n_events is not None
                    else result.peak.status.description
                )
                self.points.extend(
                    Point(window=window, readout=key, event=e)
                    for e in result.peak.events
                    if crossings or e.kind in ("maximum", "minimum")
                )
            labels.append(f"{name} · {state}")
        self.title.setText(f"{self.spec.label}    |    " + "     ".join(labels))
        unit = f" ({results[0].baseline.unit})" if results else ""
        self.corrected.setLabel(
            "left", "Corrected signal" + unit, color=self.plot_style.foreground
        )
        self.detector.setLabel(
            "left", "Detector input" + unit, color=self.plot_style.foreground
        )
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
        self.input_line.setData(*detector_trace(results))
        self.detector_line.setData(
            *detector_trace(
                r for r in results if any(seg.cutoff_hz for seg in r.prepared.segments)
            )
        )
        active = model.measurement(s.window_id, s.roi_id, key)
        for roi, (_, curve) in self._context.items():
            peer = model.measurement(s.window_id, roi, key)
            if active and active.result and roi != s.roi_id and peer and peer.result:
                r = peer.result
                curve.setData(
                    *display_trace(
                        r.observation.time_s, r.baseline.corrected, self.gap_s
                    )
                )
            else:
                curve.clear()
        self.focus.clear()
        shapes = {"maximum": "t1", "minimum": "t", "up": "s", "down": "o"}
        self.markers.setData(
            [
                {
                    "pos": (p.event.time_s, p.event.value),
                    "data": p,
                    "symbol": shapes[p.event.kind],
                    "brush": None if p.event.censored else self.plot_style.peak,
                    "pen": self.plot_style.peak,
                    "size": self.plot_style.marker_size,
                }
                for p in self.points
            ]
        )
