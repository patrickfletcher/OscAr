"""Compare individual observations across conditions on a common value axis."""

from typing import override

from PySide6 import QtWidgets as W
from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QPainter, QPaintEvent

from .cohort import condition_label
from .feature_sets import Feature
from .observation_plot import (
    ObservationPicker,
    ObservationPlot,
    choices,
    observation_label,
)
from .results_model import Outcome, ResultRow, Rows, by_condition
from .style import PlotStyle, pen


class _Strip(ObservationPlot):
    """Spread dots vertically to separate equal values. Only x encodes a value."""

    def __init__(
        self, rows: Rows, feature: Feature, limits: tuple[float, float] | None
    ) -> None:
        super().__init__()
        self.feature = feature
        self.limits = limits
        self.rows = tuple(sorted(rows, key=lambda r: r.value(feature) or 0.0))

    @override
    def label(self, row: ResultRow) -> str:
        return observation_label(row, self.feature)

    @override
    def paintEvent(self, event: QPaintEvent) -> None:
        style = PlotStyle.for_theme(
            dark=self.palette().base().color().lightness() < 128
        )
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        self.points.clear()
        if self.limits is None or not self.rows:
            painter.drawText(self.rect(), Qt.AlignmentFlag.AlignCenter, "No values")
            return
        low, high = self.limits
        line = self.fontMetrics().height()
        tick = self.fontMetrics().horizontalAdvance("-0.00000e-000") + 8
        bounds = QRectF(self.rect()).adjusted(tick / 2, 4, -tick / 2, -line - 6)
        n = 4 if bounds.width() >= 4 * tick else 2
        precision = 6 if f"{low:.4g}" == f"{high:.4g}" else 4
        # The full readout supplies the scale even when a count filters rows.
        for i in range(n + 1):
            if high == low and i != n // 2:
                continue
            x = bounds.left() + bounds.width() * i / n
            painter.setPen(pen(style.context, 1, Qt.PenStyle.DotLine))
            painter.drawLine(QPointF(x, bounds.top()), QPointF(x, bounds.bottom()))
            painter.setPen(QColor(style.foreground))
            painter.drawText(
                QRectF(x - tick / 2, bounds.bottom() + 2, tick, line),
                Qt.AlignmentFlag.AlignCenter,
                f"{low + (high - low) * i / n:.{precision}g}",
            )
        middle = bounds.center()
        last: dict[int, float] = {}
        lanes = [0]
        for i in range(1, int((bounds.height() - 14) / 22) + 1):
            lanes.extend((i, -i))
        color = QColor(style.readouts[0])
        color.setAlpha(155)
        painter.setPen(pen(style.readouts[0], 1))
        painter.setBrush(color)
        for row in self.rows:
            value = row.value(self.feature)
            assert value is not None
            x = middle.x()
            if high > low:
                x = bounds.left() + bounds.width() * ((value - low) / (high - low))
            lane = next((k for k in lanes if x - last.get(k, -20) > 10), None)
            if lane is None:
                lane = min(lanes, key=last.__getitem__)
            last[lane] = x
            point = QPointF(x, middle.y() + 11 * lane)
            self.points.append((point, row))
            painter.drawEllipse(point, 4, 4)
        self.highlight(painter, style)


class ConditionPlot(W.QWidget):
    """Keep repeated exposures and observations without a value addressable."""

    chosen = Signal(object)

    def __init__(self) -> None:
        super().__init__()
        self.rows: Rows = ()
        self.strips: list[_Strip] = []
        layout = W.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        self.table = W.QTableWidget(0, 3)
        self.table.setAccessibleName("Observations by condition")
        self.table.setAlternatingRowColors(True)
        self.table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionMode(W.QAbstractItemView.SelectionMode.NoSelection)
        self.table.setShowGrid(False)
        self.table.verticalHeader().hide()
        header = self.table.horizontalHeader()
        header.setMinimumSectionSize(
            max(140, self.fontMetrics().horizontalAdvance("Unavailable · 0000") + 40)
        )
        header.setSectionResizeMode(1, W.QHeaderView.ResizeMode.Stretch)
        self.table.verticalHeader().setMinimumSectionSize(
            max(110, self.fontMetrics().height() * 6)
        )
        self.table.verticalHeader().setSectionResizeMode(
            W.QHeaderView.ResizeMode.Stretch
        )
        layout.addWidget(self.table, 1)
        controls = W.QHBoxLayout()
        controls.addWidget(W.QLabel("Observation"))
        self.picker = ObservationPicker("Observation by condition")
        self.picker.chosen.connect(self.chosen)
        controls.addWidget(self.picker, 1)
        note = W.QLabel(
            "One dot per ROI and window · Gold rings follow the selected ROI"
        )
        note.setWordWrap(True)
        controls.addWidget(note, 1)
        layout.addLayout(controls)

    def clear(self) -> None:
        """Release the previous rows and all observation choices."""
        self.rows = ()
        self.strips.clear()
        self.picker.clear()
        self.table.setRowCount(0)

    def display(
        self,
        rows: Rows,
        feature: Feature,
        field: str | None,
        heading: str,
        limits: tuple[float, float] | None,
    ) -> None:
        """Group only visible observations, using the same IDs as Diagnostics."""
        self.clear()
        self.rows = rows
        self.picker.display(rows, lambda row: observation_label(row, feature))
        groups = by_condition(rows, feature, field)
        self.table.setHorizontalHeaderLabels(
            ["Condition · shown", heading, "Without a value"]
        )
        self.table.setRowCount(len(groups))
        for i, group in enumerate(groups):
            available = group.outcome(Outcome.AVAILABLE)
            n = group.counts[0].value
            ids = group.counts[-1].value
            unit = f"{field} IDs" if field else "ROIs"
            title = (
                f"{condition_label(group.label)}\n{available.value}/{n} available"
                f"\n{unit} · {ids}"
            )
            if group.missing_ids:
                title += f"\nMissing IDs · {group.missing_ids}"
            item = W.QTableWidgetItem(title)
            item.setData(Qt.ItemDataRole.UserRole, group.label)
            item.setToolTip(title)
            self.table.setItem(i, 0, item)
            strip = _Strip(available.rows, feature, limits)
            strip.chosen.connect(self.chosen)
            self.strips.append(strip)
            self.table.setCellWidget(i, 1, strip)
            if n > available.value:
                panel = W.QWidget()
                buttons = W.QVBoxLayout(panel)
                buttons.setContentsMargins(4, 4, 4, 4)
                buttons.setSpacing(2)
                for status in (Outcome.UNAVAILABLE, Outcome.EXCLUDED, Outcome.FAILED):
                    count = group.outcome(status)
                    if count.value:
                        button = W.QPushButton(f"{status} · {count.value}")
                        button.setMenu(
                            choices(button, count.rows, strip.label, self.chosen.emit)
                        )
                        buttons.addWidget(button)
                self.table.setCellWidget(i, 2, panel)

    def select(self, row: ResultRow) -> None:
        """Follow the same row through the list, dots, table and trace."""
        self.picker.setCurrentIndex(self.rows.index(row))
        for i, strip in enumerate(self.strips):
            strip.current = row
            strip.update()
            item = self.table.item(i, 0)
            assert item is not None
            font = item.font()
            active = row.condition == item.data(Qt.ItemDataRole.UserRole)
            font.setBold(active)
            item.setFont(font)
            if active:
                self.table.scrollToItem(item)
