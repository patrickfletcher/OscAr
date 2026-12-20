"""Keep protocol marks and window bounds consistent on all time plots."""

from typing import Any

import pyqtgraph as pg  # type: ignore[import-untyped]
from PySide6.QtCore import Qt
from PySide6.QtGui import QColor

from oscarkit.model import ProtocolMark

from .model import InspectorModel
from .preferences import time_text
from .style import PlotStyle, pen


def mark_tooltips(
    marks: tuple[ProtocolMark, ...], unit: str
) -> tuple[tuple[float, str], ...]:
    """Keep every label when several marks share the same time."""
    lines: dict[float, list[str]] = {}
    for mark in marks:
        name = mark.label or "Protocol mark"
        lines.setdefault(mark.time_s, []).append(
            f"{name} · {time_text(mark.time_s, unit)}"
        )
    return tuple((t, "\n".join(labels)) for t, labels in lines.items())


class TraceGuides:
    """Reuse one set of shaded intervals per trace layout."""

    def __init__(self, panels: tuple[Any, ...], style: PlotStyle) -> None:
        self.panels = panels
        self.plot_style = style
        self.regions: list[tuple[Any, ...]] = []
        self.marks: list[Any] = []
        self._annotation_key: tuple[object, ...] = ()
        self._conditions: tuple[str, ...] = ()
        self.labels: list[tuple[float, str]] = []
        raw = panels[0]
        self._axis = raw.getAxis("top")
        self._axis.setStyle(tickLength=0)
        self._axis.setPen(style.context)
        self._axis.setTextPen(style.foreground)
        self._axis.enableAutoSIPrefix(False)
        self._axis.setTicks([])
        raw.getViewBox().sigXRangeChanged.connect(self._label_windows)
        raw.getViewBox().sigResized.connect(self._label_windows)

    def _label_windows(self) -> None:
        # Reserve the top axis for plain text so a label never hides a peak.
        if not self._conditions:
            return
        raw = self.panels[0]
        view = raw.getViewBox()
        left, right = view.viewRange()[0]
        scale = view.width() / (right - left)
        labels = []
        for text, regions in zip(self._conditions, self.regions, strict=True):
            if not text.strip():
                continue
            start, end = regions[0].getRegion()
            middle = (start + end) / 2
            room = min(middle - max(left, start), min(right, end) - middle)
            if 2 * room * scale >= raw.fontMetrics().horizontalAdvance(text) + 8:
                labels.append((middle, text))
        if self.labels != labels:
            self.labels = labels
            self._axis.setTicks([labels])

    def draw(self, model: InspectorModel) -> None:
        """Shade every named window and keep mark text off the signal."""
        # Rebuilding region graphics on every ROI change exceeded the UI budget.
        draft, s = model.draft, model.selection
        rec = draft.recording
        excluded = tuple(
            draft.exclusion_reason(w.window_id, s.roi_id) for w in draft.windows
        )
        key = (draft.windows, s.window_id, excluded, rec.marks, model.time_unit)
        if self._annotation_key == key:
            return
        self._annotation_key = key
        self._conditions = ()
        while len(self.regions) > len(draft.windows):
            for plot, region in zip(self.panels, self.regions.pop(), strict=True):
                plot.removeItem(region)
        for index, window in enumerate(draft.windows):
            if index == len(self.regions):
                regions = tuple(pg.LinearRegionItem(movable=False) for _ in self.panels)
                self.regions.append(regions)
                for plot, region in zip(self.panels, regions, strict=True):
                    region.setZValue(-5)
                    plot.addItem(region, ignoreBounds=True)
            selected = window.window_id == s.window_id
            color = QColor(
                self.plot_style.excluded if excluded[index] else self.plot_style.window
            )
            edge_color = QColor(color)
            edge_color.setAlpha(215 if selected else 95)
            color.setAlpha(30 if selected else 13)
            for bounds in self.regions[index]:
                bounds.setRegion((window.start_s, window.end_s))
                bounds.setBrush(color)
                for edge in bounds.lines:
                    edge.setPen(pg.mkPen(edge_color, width=1))
        self._conditions = tuple(w.condition for w in draft.windows)
        self.panels[0].showAxis("top", show=any(t.strip() for t in self._conditions))
        self._label_windows()
        for item in self.marks:
            self.panels[0].removeItem(item)
        self.marks.clear()
        for time_s, tooltip in mark_tooltips(rec.marks, model.time_unit):
            line_item = pg.InfiniteLine(
                pos=time_s,
                pen=pen(self.plot_style.foreground, 1, Qt.PenStyle.DashLine),
            )
            line_item.setToolTip(tooltip)
            self.panels[0].addItem(line_item, ignoreBounds=True)
            self.marks.append(line_item)

    def preview_bounds(self, index: int, start: float, end: float) -> None:
        """Keep the shading aligned while the draft still holds the old bounds."""
        for region in self.regions[index]:
            region.setRegion((start, end))
        self._label_windows()
        self._annotation_key = ()
