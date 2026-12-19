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
from .preferences import TIME_UNITS, status_text
from .spectrum import SpectrumPanel
from .style import PlotStyle, pen

type Array = NDArray[np.float64]
type Trace = tuple[Array, Array]
type Bounds = tuple[float, float]


def fit_curves_y(
    view: Any,
    curves: Iterable[Any],
    bounds: Bounds | None,
    *,
    symmetric: bool = False,
) -> bool:
    """Fit finite points on visible curves, limited to the active window if given."""
    # Adapted from the prototype. The time margin is for drawing only.
    arrays = []
    for curve in curves:
        if not curve.isVisible():
            continue
        x, y = curve.getData()
        if y is None:
            continue
        used = np.isfinite(y)
        if bounds is not None:
            used &= (x >= bounds[0]) & (x <= bounds[1])
        if used.any():
            arrays.append(y[used])
    if not arrays:
        return False
    values = np.concatenate(arrays)
    low, high = float(values.min()), float(values.max())
    if symmetric:
        limit = max(abs(low), abs(high))
        low, high = -limit, limit
    padding = max((high - low) * 0.12, 1e-5)
    view.setYRange(low - padding, high + padding, padding=0)
    return True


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


class EventMarkers(pg.ScatterPlotItem):  # type: ignore[misc]
    """Draw the same event identities on a readout's own vertical axis."""

    def __init__(self, style: PlotStyle, *, overlay_index: int | None = None) -> None:
        super().__init__(
            hoverable=True,
            tip=event_point_tooltip,
            hoverSize=13,
            hoverPen=pen(style.focus, 2),
        )
        self.setZValue(10)
        self._size = style.marker_size
        self._hollow = pg.mkBrush(None)
        # Shape identifies the detector in both views. In the overlay, match
        # the color to the trace and axis so a point can be read on its scale.
        self._symbols = {}
        for detector, color, shapes in (
            (
                "peak",
                style.peak,
                {"maximum": "t1", "minimum": "t", "up": "s", "down": "o"},
            ),
            (
                "plateau",
                style.plateau,
                {"maximum": "star", "minimum": "d", "up": "+", "down": "x"},
            ),
        ):
            if overlay_index is not None:
                color = style.readouts[overlay_index]
            # Shared pens and brushes let pyqtgraph reuse the rendered symbol.
            self._symbols[detector] = pg.mkPen(color), pg.mkBrush(color), shapes

    def draw(self, points: list[Point]) -> None:
        """Remove obsolete hover text together with the previous markers."""
        self.getViewBox().setToolTip("")
        spots = []
        for p in points:
            outline, brush, shapes = self._symbols[p.event.detector]
            spots.append(
                {
                    "pos": (p.event.time_s, p.event.value),
                    "data": p,
                    "symbol": shapes[p.event.kind],
                    "brush": self._hollow if p.event.censored else brush,
                    "pen": outline,
                    "size": self._size,
                }
            )
        self.setData(spots)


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
        self._stack = layout
        self.spectrum: SpectrumPanel | None = None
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
            symbolSize=1,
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
            symbolSize=1,
            symbolPen=None,
            symbolBrush=style.readouts[index % len(style.readouts)],
        )
        # Drawing one antialiased path for the entire trace blocked the
        # event loop. Draw the same finite pairs on the solid lines.
        for curve in (self.raw_line, self.corrected_line):
            curve.curve.setSegmentedLineMode("on")
        self.detector_line = self.corrected.plot(
            pen=pen(style.detector, 1.6, Qt.PenStyle.DashLine), connect="finite"
        )
        self.input_line = self.detector.plot(
            pen=pen(style.detector, 1.6), connect="finite"
        )
        self.markers = EventMarkers(style)
        self.corrected.addItem(self.markers)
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
        view = self.raw.getViewBox()
        view.sigXRangeChanged.connect(self._update_samples)
        view.sigResized.connect(self._update_samples)

    def _update_samples(self) -> None:
        # A row of overlapping dots hides the line. Keep isolated samples
        # visible at any zoom, and enlarge dots when they are easy to separate.
        if self._source is None:
            return
        view = self.raw.getViewBox()
        left, right = view.viewRange()[0]
        step = self._source.timebase.sampling_interval_s
        size = 4 if step * view.width() >= 8 * (right - left) else 1
        for curve in (self.raw_line, self.corrected_line):
            if curve.opts["symbolSize"] != size:
                curve.setSymbolSize(size)
        for mark in self._marks:
            mark.label.setVisible(left <= mark.value() <= right)

    def separate_input(self, visible: bool, unit: str) -> None:
        """Offer a separate detector panel while keeping events on the signal."""
        self.detector.setVisible(visible)
        ticks = self.corrected.getAxis("bottom")
        if ticks.style["showValues"] == visible:
            ticks.setStyle(showValues=not visible)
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
        if "spectrum" in layers and self.spectrum is None:
            self.spectrum = SpectrumPanel(
                panel(self.plot_style), self.plot_style, self.index
            )
            # Keep all plots in one layout so they share the available height.
            self._stack.addWidget(self.spectrum.caption)
            self._stack.addWidget(self.spectrum.plot, 1)
        if self.spectrum is not None:
            self.spectrum.caption.setVisible("spectrum" in layers)
            self.spectrum.plot.setVisible("spectrum" in layers)
            # The last time plot also needs space for its ticks and axis title.
            last = self.detector if "separate" in layers else self.corrected
            for plot in (self.corrected, self.detector):
                plot.setMinimumHeight(
                    128 if "spectrum" in layers and plot is last else 90
                )
        self.detector_line.setVisible("detector" in layers)
        self.baseline.setVisible("baseline" in layers)
        gap = model.analysis.settings_for(self.spec.key).sampling.max_gap_intervals
        # As in the prototype, never draw across a skipped acquisition.
        # Honor a stricter analysis limit too. Neither changes the samples.
        gap_s = min(1.5, gap) * rec.timebase.sampling_interval_s
        refresh = self._source is not rec or self.gap_s != gap_s
        self._source, self.gap_s = rec, gap_s
        parent = model.parent_id
        comparisons = set(model.comparison_rois) if "context" in layers else set()
        peers = set()
        present = any(
            c.channel == self.spec.expr.channel and c.roi_id == s.roi_id
            for c in rec.columns
        )
        if not present:
            self.raw_line.clear()
        for col in rec.columns:
            if not present or col.channel != self.spec.expr.channel:
                continue
            if col.roi_id == s.roi_id:
                curve = self.raw_line
            else:
                if col.roi_id not in comparisons:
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
                    1.4 if is_parent else 1,
                    Qt.PenStyle.DashLine if is_parent else Qt.PenStyle.SolidLine,
                )
                for item in pair:
                    if item.opts["antialias"] != ("smooth" in layers):
                        item.opts["antialias"] = "smooth" in layers
                        item.updateItems()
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
        self._update_samples()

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
            color.setAlpha(20 if selected else 6)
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

    def preview_bounds(self, index: int, start: float, end: float) -> None:
        """Keep the shading aligned while the draft still holds the old bounds."""
        for region in self._regions[index]:
            region.setRegion((start, end))
        self._annotation_key = ()

    def show_points(self, model: InspectorModel) -> list[ObservationResult]:
        """Refresh point layers and counts from the current window results."""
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
                    state = status_text(result, result.peak.status)
                elif "events" not in model.preferences.layers:
                    state = "markers hidden"
                else:
                    shown = len(self.points) - before
                    state = "1 marker shown" if shown == 1 else f"{shown} markers shown"
            labels.append(f"{name} · {state}")
        parent = model.parent_id
        name = self.spec.label
        if (
            parent
            and parent in self._context
            and self._context[parent][0].xData is not None
        ):
            name += f" · parent {parent} dashed"
        self.title.setText(f"{name}    |    " + "     ".join(labels))
        self.markers.draw(self.points)
        return results

    def show_results(self, model: InspectorModel) -> None:
        """Rebuild derived curves only from measurements for the current inputs."""
        results = self.show_points(model)
        gap = "<br>" if "spectrum" in model.preferences.layers else " "
        unit = f"{gap}({results[0].baseline.unit})" if results else ""
        for plot, role in (
            (self.corrected, "Corrected signal"),
            (self.detector, "Detector input"),
        ):
            if plot.getAxis("left").labelText != role + unit:
                plot.setLabel("left", role + unit, color=self.plot_style.foreground)
                # A fixed-width axis can receive units after its last resize.
                # Recenter the longer label when a pending result arrives.
                plot.getAxis("left").resizeEvent(None)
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

    def fit_y(self, bounds: Bounds | None, *, refit: bool) -> None:
        """Fit the selection or the whole comparison, even on a late first draw."""
        raw = [self.raw_line, self.baseline]
        corrected = [self.corrected_line, self.detector_line, self.markers]
        if bounds is None:
            for other_raw, other_corrected in self._context.values():
                if other_raw.xData is not None:
                    raw.append(other_raw)
                if other_corrected.xData is not None:
                    corrected.append(other_corrected)
        for panel, curves in zip(
            self.panels, (raw, corrected, [self.input_line]), strict=True
        ):
            if refit or panel not in self._scaled:
                if fit_curves_y(panel, curves, bounds):
                    self._scaled.add(panel)
                else:
                    self._scaled.discard(panel)

    def show_context(self, model: InspectorModel) -> None:
        """Refresh only the comparison curves whose inputs have changed."""
        s, key = model.selection, self.spec.key
        active = model.measurement(s.window_id, s.roi_id, key)
        # Only children have corrected comparisons, from the selected window.
        parent = model.parent_id
        for roi, (raw, curve) in self._context.items():
            peer = model.measurement(s.window_id, roi, key)
            if (
                parent is not None
                and raw.xData is not None
                and active
                and active.result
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
