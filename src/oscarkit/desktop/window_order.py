"""Draw one row per ROI, using the saved window positions of one recording."""

from typing import override

from PySide6 import QtWidgets as W
from PySide6.QtCore import QAbstractTableModel, QModelIndex, QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QPainter

from oscarkit.model import ObservationKey

from .cohort import condition_label
from .feature_sets import Feature
from .feature_table import DISPLAY, Index, explanation, value_text
from .results_model import ResultRow, Rows
from .style import PlotStyle, pen

_ROOT = QModelIndex()


class WindowGrid(QAbstractTableModel):
    """Keep holes in a diagnostic subset in their original time slots."""

    def __init__(self, parent: W.QWidget) -> None:
        super().__init__(parent)
        self.series: tuple[Rows, ...] = ()
        self.visible: set[ObservationKey] = set()
        self.feature = Feature.PEAK_INTERVAL
        self.limits: tuple[float, float] | None = None

    def display(
        self,
        series: tuple[Rows, ...],
        visible: set[ObservationKey],
        feature: Feature,
        limits: tuple[float, float] | None,
    ) -> None:
        """Use one scale for this feature across recordings and filters."""
        self.beginResetModel()
        self.series, self.visible = series, visible
        self.feature, self.limits = feature, limits
        self.endResetModel()

    @override
    def rowCount(self, parent: Index = _ROOT) -> int:
        return 0 if parent.isValid() else len(self.series)

    @override
    def columnCount(self, parent: Index = _ROOT) -> int:
        return 0 if parent.isValid() or not self.series else len(self.series[0])

    @override
    def headerData(
        self, section: int, orientation: Qt.Orientation, role: int = DISPLAY
    ) -> object:
        if not self.series or role not in (DISPLAY, Qt.ItemDataRole.ToolTipRole):
            return None
        if orientation == Qt.Orientation.Vertical:
            return self.series[section][0].key.roi_id
        row = self.series[0][section]
        return f"{row.key.window_id} · {condition_label(row.condition)}"

    def observation(self, index: Index) -> ResultRow | None:
        """Only observations in the current count can open a trace."""
        if index.isValid():
            row = self.series[index.row()][index.column()]
            if row.key in self.visible:
                return row
        return None

    @override
    def flags(self, index: Index) -> Qt.ItemFlag:
        if self.observation(index) is None:
            return Qt.ItemFlag.NoItemFlags
        return super().flags(index)

    @override
    def data(self, index: Index, role: int = DISPLAY) -> object:
        if not index.isValid() or role not in (DISPLAY, Qt.ItemDataRole.ToolTipRole):
            return None
        row = self.observation(index)
        if row is None:
            return "Outside count"
        value = value_text(row, self.feature)
        if role == DISPLAY:
            return value
        return f"{value} · {explanation(row, self.feature)}"

    def height_fraction(self, i: int, j: int) -> float | None:
        """Place an isolated or constant value in the middle of the lane."""
        if self.limits is None or not 0 <= j < self.columnCount():
            return None
        row = self.series[i][j]
        value = row.value(self.feature)
        if row.key not in self.visible or value is None:
            return None
        low, high = self.limits
        return (value - low) / (high - low) if high > low else 0.5


class WindowPoints(W.QStyledItemDelegate):
    """Paint only visible cells. The entire cell is a keyboard and mouse target."""

    @override
    def paint(
        self, painter: QPainter, option: W.QStyleOptionViewItem, index: Index
    ) -> None:
        grid = index.model()
        assert isinstance(grid, WindowGrid)
        i, j = index.row(), index.column()
        rect = QRectF(option.rect)
        style = PlotStyle.for_theme(
            dark=option.palette.base().color().lightness() < 128
        )
        active = bool(option.state & W.QStyle.StateFlag.State_Selected)
        painter.save()
        painter.setClipRect(rect)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        if active:
            painter.fillRect(rect, option.palette.base())
            shade = QColor(style.readouts[0])
            shade.setAlpha(40)
            painter.fillRect(rect, shade)
            painter.setPen(pen(style.readouts[0], 1.5))
            painter.drawRect(rect.adjusted(1, 1, -1, -1))
        height = grid.height_fraction(i, j)
        label = str(index.data())
        if height is None:
            painter.setPen(
                QColor(style.excluded if grid.observation(index) else style.parent)
            )
            painter.drawText(rect, Qt.AlignmentFlag.AlignCenter, label)
        else:
            font = option.font
            font.setBold(active)
            painter.setFont(font)
            line = painter.fontMetrics().height()
            area = rect.adjusted(0, line + 12, 0, -10)
            point = QPointF(area.center().x(), area.bottom() - height * area.height())
            # Each neighbor paints the other half. Each column has equal width.
            painter.setPen(pen(style.window, 2))
            for step in (-1, 1):
                other = grid.height_fraction(i, j + step)
                if other is not None:
                    painter.drawLine(
                        point,
                        QPointF(
                            point.x() + step * area.width(),
                            area.bottom() - other * area.height(),
                        ),
                    )
            painter.setBrush(QColor(style.readouts[0]))
            painter.setPen(pen(style.readouts[0], 2))
            painter.drawEllipse(point, 4, 4)
            painter.setPen(QColor(style.foreground))
            rect.setTop(point.y() - line - 9)
            rect.setHeight(line)
            painter.drawText(rect, Qt.AlignmentFlag.AlignCenter, label)
        painter.restore()
