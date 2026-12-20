"""Show where measured segments start and stop without drawing interpolated samples."""

from typing import Any, override

import pyqtgraph as pg  # type: ignore[import-untyped]
from PySide6 import QtWidgets as W
from PySide6.QtCore import QLineF, QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QPainter

from .segments import ExcludedSample, SegmentGuide, TraceInterval
from .style import PlotStyle, pen
from .trace_strip import TraceStrip


def _tip(x: float, y: float, data: ExcludedSample) -> str:
    return data.tip


class ExcludedMarkers(pg.ScatterPlotItem):  # type: ignore[misc]
    """Mark actual omitted values on their own raw vertical axis."""

    def __init__(self, style: PlotStyle) -> None:
        super().__init__(
            symbol="x",
            size=10,
            brush=style.excluded,
            pen=pen(style.background, 0.8),
            hoverable=True,
            hoverSize=14,
            hoverPen=pen(style.focus, 1),
            tip=_tip,
        )
        self.setZValue(4)

    def mouseClickEvent(self, event: Any) -> None:  # noqa: N802
        """Let the raw plot select the window even on an excluded sample."""
        event.ignore()

    def draw(self, guide: SegmentGuide) -> None:
        """Clear old markers and hover text when a calculation goes away."""
        if self.data.size or guide.samples:
            box = self.getViewBox()
            if box.toolTip() and box.toolTip() == W.QToolTip.text():
                W.QToolTip.hideText()
            box.setToolTip("")
            self.setData(
                [{"pos": (p.time_s, p.value), "data": p} for p in guide.samples]
            )


class SegmentStrip(TraceStrip[SegmentGuide]):
    """Follow the selected segments below each raw trace."""

    caption = "Segments"
    axes = ("Left axis", "Right axis")
    help_text = (
        "Solid lines show the selected segments. Gray marks other times.\n"
        "A cross marks an excluded span. A circle marks a bridge."
    )

    def __init__(self, raw: Any, style: PlotStyle, index: int = 0) -> None:
        super().__init__(raw, style, index)
        self.setAccessibleName("Selected segments")

    @override
    def _tip(self, guide: SegmentGuide, x: int, dy: float) -> str | None:
        # Prefer a narrow excluded span to the window or run beneath it.
        for span in reversed(guide.intervals):
            start, end = self._x(span.start_s), self._x(span.end_s)
            pad = 0.5 if span.kind in ("window", "run") else 2
            if start - pad <= x <= end + pad:
                return span.tip
        return None

    @override
    def _draw_row(self, p: QPainter, guide: SegmentGuide, color: str, y: float) -> None:
        for span in guide.intervals:
            self._draw(p, span, color, y)

    def _draw(self, p: QPainter, span: TraceInterval, color: str, y: float) -> None:
        x, end = self._x(span.start_s), self._x(span.end_s)
        style = self._style
        if span.kind == "window":
            p.setPen(pen(style.context, 1))
        elif span.kind == "run":
            p.setPen(pen(color, 4))
        elif span.kind == "bridge":
            p.setPen(pen(style.bridge, 2, Qt.PenStyle.DotLine))
        elif span.kind == "excluded":
            p.setPen(pen(style.excluded, 1))
        else:
            # Keep even a very short segment break visible when zoomed out.
            middle = (x + end) / 2
            p.fillRect(QRectF(middle - 2, y - 4, 4, 8), QColor(style.background))
            return
        line = p.pen()
        line.setCapStyle(Qt.PenCapStyle.FlatCap)
        p.setPen(line)
        p.drawLine(QLineF(x, y, end, y))
        if span.kind == "run":
            p.setPen(pen(color, 1.4))
            for edge in (x, end):
                p.drawLine(QLineF(edge, y - 4, edge, y + 4))
        elif span.kind in ("bridge", "excluded"):
            mid = (x + end) / 2
            if span.kind == "bridge":
                p.setPen(pen(style.bridge, 1.6))
                p.setBrush(QColor(style.background))
                p.drawEllipse(QPointF(mid, y), 3, 3)
            else:
                p.setPen(pen(style.excluded, 1.8))
                p.drawLine(QLineF(mid - 3, y - 3, mid + 3, y + 3))
                p.drawLine(QLineF(mid - 3, y + 3, mid + 3, y - 3))
