"""Show where measured segments start and stop without drawing interpolated samples."""

from typing import Any, override

import pyqtgraph as pg  # type: ignore[import-untyped]
from PySide6 import QtWidgets as W
from PySide6.QtCore import QEvent, QLineF, QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QHelpEvent, QPainter, QPaintEvent

from .segments import ExcludedSample, SegmentGuide, TraceInterval
from .style import PlotStyle, pen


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


class SegmentStrip(W.QWidget):
    """Follow a raw plot's clock, with a separate row for each overlaid readout."""

    def __init__(self, raw: Any, style: PlotStyle, index: int = 0) -> None:
        super().__init__()
        self._view = raw.getViewBox()
        self._style = style
        self._index = index
        self.guides: tuple[SegmentGuide, ...] = ()
        self._height = self.fontMetrics().height() + 4
        self.setAccessibleName("Selected segments")
        self._view.sigXRangeChanged.connect(self.update)
        self._view.sigResized.connect(self.update)
        self.hide()

    def display(self, guides: tuple[SegmentGuide, ...], visible: bool) -> None:
        """Leave ordinary uninterrupted recordings the full plot height."""
        if self.underMouse():
            W.QToolTip.hideText()
        self.guides = guides
        self.setFixedHeight(self._height * len(guides))
        self.setVisible(visible)
        self.update()

    def _x(self, time_s: float) -> float:
        return float(self._view.mapViewToScene(QPointF(time_s, 0)).x())

    def tip_at(self, x: int, y: int) -> str:
        """Prefer a narrow excluded span to the window or run beneath it."""
        row = y // self._height
        view = self._view.sceneBoundingRect()
        if 0 <= row < len(self.guides) and view.left() <= x <= view.right():
            for span in reversed(self.guides[row].intervals):
                start, end = self._x(span.start_s), self._x(span.end_s)
                pad = 0.5 if span.kind in ("window", "run") else 2
                if start - pad <= x <= end + pad:
                    return span.tip
        return (
            "Solid lines show the selected segments. Gray marks other times.\n"
            "A cross marks an excluded span. A circle marks a bridge."
        )

    @override
    def event(self, event: QEvent) -> bool:
        if isinstance(event, QHelpEvent) and event.type() == QEvent.Type.ToolTip:
            W.QToolTip.showText(
                event.globalPos(), self.tip_at(event.x(), event.y()), self
            )
            return True
        return super().event(event)

    @override
    def paintEvent(self, event: QPaintEvent) -> None:
        """Use the same native coordinates for painting and inspection."""
        style = self._style
        view = self._view.sceneBoundingRect()
        with QPainter(self) as p:
            p.fillRect(self.rect(), QColor(style.background))
            p.setRenderHint(QPainter.RenderHint.Antialiasing)
            # The axes reserve a fixed margin. Fit both captions to it without
            # scaling the time coordinates or moving the rows during a drag.
            labels = (
                ("Segments",) if len(self.guides) == 1 else ("Left axis", "Right axis")
            )
            metrics = p.fontMetrics()
            scale = min(
                1.0,
                max(1.0, view.left() - 4)
                / max(metrics.horizontalAdvance(s) for s in labels),
                (self._height - 2) / metrics.height(),
            )
            for i, guide in enumerate(self.guides):
                color = style.readouts[(self._index + i) % len(style.readouts)]
                y = self._height * i
                p.setPen(QColor(color))
                p.save()
                p.translate(0.0, float(y))
                p.scale(scale, scale)
                p.drawText(
                    QRectF(0, 0, view.left() / scale, self._height / scale),
                    Qt.AlignmentFlag.AlignCenter,
                    labels[i],
                )
                p.restore()
                p.save()
                p.setClipRect(QRectF(view.left(), y, view.width(), self._height))
                for span in guide.intervals:
                    self._draw(p, span, color, y + self._height / 2)
                p.restore()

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
