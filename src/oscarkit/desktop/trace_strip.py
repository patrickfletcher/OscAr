"""Keep small, readout-specific annotations aligned with the trace clock."""

from typing import Any, override

from PySide6 import QtWidgets as W
from PySide6.QtCore import QEvent, QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QHelpEvent, QPainter, QPaintEvent

from .style import PlotStyle


class TraceStrip[T](W.QWidget):
    """One row per readout in a common, clipped time coordinate system."""

    caption: str
    axes: tuple[str, str]
    help_text: str

    def __init__(self, raw: Any, style: PlotStyle, index: int = 0) -> None:
        super().__init__()
        self._view = raw.getViewBox()
        self._style = style
        self._index = index
        self.guides: tuple[T, ...] = ()
        self._lines = len(self.caption.splitlines())
        self._height = self.fontMetrics().height() * self._lines + 4
        self._shown_tip = ""
        self._view.sigXRangeChanged.connect(self._refresh)
        self._view.sigResized.connect(self._refresh)
        self.hide()

    def display(self, guides: tuple[T, ...], visible: bool) -> None:
        """Refresh all visible rows without changing the underlying results."""
        self.guides = guides
        self.setFixedHeight(self._height * len(guides))
        self.setVisible(visible)
        self._refresh()

    def _refresh(self) -> None:
        # A keyboard fit can move a different interval under the pointer.
        if self._shown_tip and self._shown_tip == W.QToolTip.text():
            W.QToolTip.hideText()
        self._shown_tip = ""
        self.update()

    def _x(self, time_s: float) -> float:
        return float(self._view.mapViewToScene(QPointF(time_s, 0)).x())

    def tip_at(self, x: int, y: int) -> str:
        """Resolve a tooltip only inside the corresponding axis and row."""
        row = y // self._height
        view = self._view.sceneBoundingRect()
        if 0 <= row < len(self.guides) and view.left() <= x <= view.right():
            dy = y - (row + 0.5) * self._height
            if tip := self._tip(self.guides[row], x, dy):
                return tip
        return self.help_text

    def _tip(self, guide: T, x: int, dy: float) -> str | None:
        raise NotImplementedError

    def _draw_row(self, p: QPainter, guide: T, color: str, y: float) -> None:
        raise NotImplementedError

    @override
    def event(self, event: QEvent) -> bool:
        if isinstance(event, QHelpEvent) and event.type() == QEvent.Type.ToolTip:
            self._shown_tip = self.tip_at(event.x(), event.y())
            W.QToolTip.showText(event.globalPos(), self._shown_tip, self)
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
            labels = (self.caption,) if len(self.guides) == 1 else self.axes
            metrics = p.fontMetrics()
            scale = min(
                1.0,
                max(1.0, view.left() - 4)
                / max(
                    metrics.horizontalAdvance(s)
                    for label in labels
                    for s in label.splitlines()
                ),
                (self._height - 2) / (self._lines * metrics.height()),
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
                self._draw_row(p, guide, color, y + self._height / 2)
                p.restore()
