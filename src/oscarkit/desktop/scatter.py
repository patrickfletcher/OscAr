"""Plot paired measurements and keep one-sided observations off the value plane."""

from math import ceil, floor, log10
from typing import override

from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QIcon, QPainter, QPaintEvent, QPixmap, QPolygonF

from .feature_pairs import MATCHES, Axes, Group
from .feature_table import FeatureTable
from .observation_plot import ObservationPlot, observation_label
from .results_model import ResultRow, Rows
from .style import PlotStyle, pen

type Limits = tuple[float, float] | None
_CENTER = Qt.AlignmentFlag.AlignCenter


def _fraction(value: float, limits: Limits) -> float:
    assert limits is not None
    low, high = limits
    return (value - low) / (high - low) if high > low else 0.5


def _ticks(limits: Limits, n: int) -> list[tuple[float, str]]:
    if limits is None:
        return []
    low, high = limits
    if low == high:
        return [(0.5, f"{low:.6g}")]
    values = [low + (high - low) * i / n for i in range(n + 1)]
    for precision in (4, 6, 8):
        labels = [f"{v:.{precision}g}" for v in values]
        if len(set(labels)) == len(labels):
            break
    return [(i / n, text) for i, text in enumerate(labels)]


def _symbol(p: QPainter, point: QPointF, group: Group, style: PlotStyle) -> None:
    color = {
        Group.HIGHER: style.detector,
        Group.UNMATCHED: style.excluded,
        Group.UNTESTED: style.parent,
        Group.X_ONLY: style.window,
        Group.Y_ONLY: style.window,
    }.get(group, style.readouts[0])
    fill = QColor(color)
    fill.setAlpha(155)
    p.setPen(pen(color, 1.3))
    p.setBrush(fill)
    x, y = point.x(), point.y()
    if group == Group.HIGHER:
        p.drawPolygon(
            QPolygonF(
                [
                    QPointF(x - 5, y),
                    QPointF(x, y - 5),
                    QPointF(x + 5, y),
                    QPointF(x, y + 5),
                ]
            )
        )
    elif group == Group.UNMATCHED:
        p.setBrush(Qt.BrushStyle.NoBrush)
        p.drawRect(QRectF(x - 4, y - 4, 8, 8))
    else:
        p.drawEllipse(point, 4, 4)


class Scatter(ObservationPlot):
    """Keep the full readout scale when a count narrows the rows."""

    def __init__(self) -> None:
        super().__init__()
        self.axes = Axes()
        self.groups: dict[Group, Rows] = {}
        self.x_limits: Limits = None
        self.y_limits: Limits = None
        self.x_title = self.y_title = ""
        self.setAccessibleName("Feature relationship")
        self.setMinimumSize(320, 175)

    @property
    def style_colors(self) -> PlotStyle:
        """Use the same marker colors in the key and plot."""
        return PlotStyle.for_theme(dark=self.palette().base().color().lightness() < 128)

    def icon(self, group: Group) -> QIcon:
        """Draw a group selector with the symbol used in the plot."""
        pixmap = QPixmap(16, 16)
        pixmap.fill(Qt.GlobalColor.transparent)
        with QPainter(pixmap) as p:
            p.setRenderHint(QPainter.RenderHint.Antialiasing)
            _symbol(p, QPointF(8, 8), group, self.style_colors)
        return QIcon(pixmap)

    @override
    def label(self, row: ResultRow) -> str:
        return observation_label(row, self.axes.x, self.axes.y)

    def display(self, model: FeatureTable, axes: Axes) -> None:
        """Get both coordinates and their support from the same observation."""
        self.points.clear()
        self.axes = axes
        self.groups = axes.partition(model.rows)
        self.x_title, self.y_title = (
            model.definitions[f].name for f in (axes.x, axes.y)
        )
        if axes.shared_scale:
            limits = model.plot_limits(axes.x, axes.y)
            if axes.timing and limits and limits[1] > 0:
                # Keep four simple tick intervals even when the spectral
                # estimate sits just beyond a whole number of seconds.
                high = limits[1]
                step = 10.0 ** (floor(log10(high)) - 1)
                limits = (0.0, 4 * step * ceil(high / (4 * step)))
            self.x_limits = self.y_limits = limits
        else:
            self.x_limits = model.plot_limits(axes.x)
            self.y_limits = model.plot_limits(axes.y)
        self.update()

    @property
    def diagonal(self) -> bool:
        """Draw equality only when the scales are comparable and nonconstant."""
        limits = self.x_limits
        return self.axes.shared_scale and limits is not None and limits[0] < limits[1]

    @property
    def both(self) -> Rows:
        """Collect the observations inside the plot, including unmatched pairs."""
        return tuple(row for g in (Group.BOTH, *MATCHES) for row in self.groups[g])

    @override
    def paintEvent(self, event: QPaintEvent) -> None:
        self.points.clear()
        if not self.groups:
            return
        style = self.style_colors
        with QPainter(self) as p:
            p.fillRect(self.rect(), QColor(style.background))
            p.setRenderHint(QPainter.RenderHint.Antialiasing)
            area = self._axes(p, style)
            gutter = self.fontMetrics().height()
            for group, rows in self.groups.items():
                for row in rows:
                    x, y = row.value(self.axes.x), row.value(self.axes.y)
                    if x is None and y is None:
                        continue
                    point = QPointF(
                        area.right() + gutter
                        if x is None
                        else area.left() + _fraction(x, self.x_limits) * area.width(),
                        area.bottom() + gutter
                        if y is None
                        else area.bottom()
                        - _fraction(y, self.y_limits) * area.height(),
                    )
                    self.points.append((point, row))
                    _symbol(p, point, group, style)
            if not self.both:
                p.setPen(QColor(style.foreground))
                p.drawText(area, _CENTER, "No observations with both values")
            self.highlight(p, style, keep_symbol=True)

    def _axes(self, p: QPainter, style: PlotStyle) -> QRectF:
        fm = self.fontMetrics()
        line = fm.height()
        tick = fm.horizontalAdvance("-0.000000e-000") + 8
        x_only = bool(self.groups[Group.X_ONLY])
        y_only = bool(self.groups[Group.Y_ONLY])
        area = QRectF(self.rect()).adjusted(
            tick + line,
            line + 8,
            -max(tick / 2, line * (3 if y_only else 1)),
            -line * (4 if x_only else 2.5) - 8,
        )
        x0, y0, w, h = area.left(), area.top(), area.width(), area.height()
        right, bottom = area.right(), area.bottom()
        p.setPen(QColor(style.foreground))
        p.drawText(
            QRectF(x0, self.height() - line - 3, w, line),
            _CENTER,
            "X · " + self.x_title,
        )
        p.save()
        p.translate(2, self.height())
        p.rotate(-90)
        p.drawText(QRectF(0, 0, self.height(), line), _CENTER, "Y · " + self.y_title)
        p.restore()
        shade = QColor(style.context)
        shade.setAlpha(55)
        if x_only:
            p.fillRect(QRectF(x0 - 8, bottom + line / 2, w + 16, line), shade)
            p.drawText(
                QRectF(0, bottom + line / 2, x0 - 14, line),
                Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
                "X only",
            )
        if y_only:
            p.fillRect(QRectF(right + line / 2, y0 - 8, line, h + 16), shade)
            p.drawText(
                QRectF(right + line - tick / 2, 0, tick, line), _CENTER, "Y only"
            )
        for t, text in _ticks(self.x_limits, 4 if w > tick * 4 else 2):
            x = x0 + t * w
            p.setPen(pen(style.context, 1, Qt.PenStyle.DotLine))
            p.drawLine(QPointF(x, y0), QPointF(x, bottom))
            p.setPen(QColor(style.foreground))
            p.drawText(
                QRectF(x - tick / 2, self.height() - 2 * line - 6, tick, line),
                _CENTER,
                text,
            )
        for t, text in _ticks(self.y_limits, 4 if h > line * 5 else 2):
            y = bottom - t * h
            p.setPen(pen(style.context, 1, Qt.PenStyle.DotLine))
            p.drawLine(QPointF(x0, y), QPointF(right, y))
            p.setPen(QColor(style.foreground))
            p.drawText(
                QRectF(line, y - line / 2, tick - 10, line),
                Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
                text,
            )
        if self.diagonal:
            p.setPen(pen(style.parent, 1.5, Qt.PenStyle.DashLine))
            p.drawLine(area.bottomLeft(), area.topRight())
        return area
