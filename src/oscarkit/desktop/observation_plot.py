"""Point selection shared by the cohort plots."""

from collections.abc import Callable
from functools import partial
from typing import override

from PySide6 import QtWidgets as W
from PySide6.QtCore import QPointF, Qt, Signal
from PySide6.QtGui import QColor, QMouseEvent, QPainter

from .cohort import condition_label
from .feature_sets import Feature
from .feature_table import value_text
from .results_model import ResultRow, Rows
from .style import PlotStyle, pen

type Label = Callable[[ResultRow], str]


class ObservationPicker(W.QComboBox):
    """Give keyboard access to every row, including those without coordinates."""

    chosen = Signal(object)

    def __init__(self, name: str) -> None:
        super().__init__()
        self.setAccessibleName(name)
        self.setSizeAdjustPolicy(
            W.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon
        )
        self.activated.connect(self._pick)
        self.currentTextChanged.connect(self.setToolTip)

    def display(self, rows: Rows, label: Label) -> None:
        """Replace all choices without navigating to the first one."""
        self.clear()
        for row in rows:
            self.addItem(label(row), row)

    def _pick(self, index: int) -> None:
        self.chosen.emit(self.itemData(index))


def observation_label(row: ResultRow, *features: Feature) -> str:
    """Include the window even when a condition repeats."""
    key = row.key
    identity = (
        condition_label(row.condition),
        key.recording_id,
        key.window_id,
        key.roi_id,
    )
    # A reference interval's H2 describes the spectral peak, never its
    # relationship to an arbitrary second feature.
    harmonic = len(features) == 1 or Feature.PERIOD in features
    values = [value_text(row, f, harmonic=harmonic) for f in features]
    if len(values) == 2:
        values = [f"X {values[0]}", f"Y {values[1]}"]
    return " · ".join((*identity, *values))


def choices(
    parent: W.QWidget, rows: Rows, label: Label, select: Callable[[ResultRow], None]
) -> W.QMenu:
    """Keep coincident and missing observations individually selectable."""
    menu = W.QMenu(parent)
    menu.setStyleSheet("QMenu { menu-scrollable: 1; }")
    for row in rows:
        action = menu.addAction(label(row).replace("&", "&&"))
        action.triggered.connect(partial(select, row))
    return menu


class ObservationPlot(W.QWidget):
    """Use painted positions for selection without rounding or moving values."""

    chosen = Signal(object)

    def __init__(self) -> None:
        super().__init__()
        self.current: ResultRow | None = None
        self.points: list[tuple[QPointF, ResultRow]] = []
        self.setMouseTracking(True)
        self.setFocusPolicy(Qt.FocusPolicy.NoFocus)

    def label(self, row: ResultRow) -> str:
        """Identify an observation and its displayed values."""
        raise NotImplementedError

    def highlight(
        self, painter: QPainter, style: PlotStyle, *, keep_symbol: bool = False
    ) -> None:
        """Ring other exposures of this ROI in this recording only."""
        if not self.current:
            return
        painter.setPen(pen(style.selected_roi, 2.5))
        for point, row in self.points:
            if row.unit(None) != self.current.unit(None):
                continue
            active = row.key == self.current.key
            radius = 9 if active and keep_symbol else 6
            fill = style.selected_roi if active and not keep_symbol else "transparent"
            painter.setBrush(QColor(fill))
            painter.drawEllipse(point, radius, radius)

    def _hits(self, pos: QPointF) -> Rows:
        return tuple(
            row
            for p, row in self.points
            if (p.x() - pos.x()) ** 2 + (p.y() - pos.y()) ** 2 <= 7**2
        )

    @override
    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        hits = self._hits(event.position())
        self.setCursor(
            Qt.CursorShape.PointingHandCursor if hits else Qt.CursorShape.ArrowCursor
        )
        if hits:
            tip = self.label(hits[0])
            if len(hits) > 1:
                tip = f"{len(hits)} observations · Select to choose one"
            W.QToolTip.showText(event.globalPosition().toPoint(), tip, self)
        else:
            W.QToolTip.hideText()

    @override
    def mousePressEvent(self, event: QMouseEvent) -> None:
        if event.button() != Qt.MouseButton.LeftButton:
            return
        hits = self._hits(event.position())
        if len(hits) == 1:
            self.chosen.emit(hits[0])
        elif hits:
            menu = choices(self, hits, self.label, self.chosen.emit)
            menu.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
            menu.popup(event.globalPosition().toPoint())
