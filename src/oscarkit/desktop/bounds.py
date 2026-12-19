"""Edit the selected window on the source clock, in either raw plot."""

from collections.abc import Callable
from typing import Any

import pyqtgraph as pg  # type: ignore[import-untyped]
from PySide6 import QtWidgets as W
from PySide6.QtCore import QRectF, Qt, Signal

from .guides import mark_tooltips
from .model import InspectorModel
from .preferences import TIME_UNITS, time_text
from .style import PlotStyle, pen

_GRIP_RADIUS = 12


class _BoundaryHitArea(pg.GraphicsObject):  # type: ignore[misc]
    """Keep the prototype's 24-pixel target independent of the visible grip."""

    def __init__(self, line: Any) -> None:
        super().__init__()
        self.line = line
        self.setParentItem(line)
        self.setCursor(Qt.CursorShape.SizeHorCursor)

    def boundingRect(self) -> QRectF:  # noqa: N802
        rect = QRectF(self.line.boundingRect())
        _, perpendicular = self.line.pixelVectors(direction=pg.Point(1, 0))
        margin = (
            abs(perpendicular.y()) * _GRIP_RADIUS if perpendicular is not None else 0
        )
        rect.setTop(min(rect.top(), -margin))
        rect.setBottom(max(rect.bottom(), margin))
        return rect

    def paint(self, painter: Any, option: Any, widget: Any = None) -> None:
        pass

    def viewTransformChanged(self) -> None:  # noqa: N802
        self.prepareGeometryChange()
        self.update()

    def hoverEvent(self, event: Any) -> None:  # noqa: N802
        self.line.hoverEvent(event)

    def mouseDragEvent(self, event: Any) -> None:  # noqa: N802
        self.line.mouseDragEvent(event)

    def mouseClickEvent(self, event: Any) -> None:  # noqa: N802
        self.line.mouseClickEvent(event)


class Grips:
    """Attach two independent handles without stealing pan from the region."""

    def __init__(
        self,
        plot: Any,
        style: PlotStyle,
        preview: Callable[[float, float], None],
        finish: Callable[[], None],
    ) -> None:
        self.lines: list[Any] = []
        self._view = plot.getViewBox()
        self._marks: tuple[tuple[float, str], ...] = ()
        for name in ("Start", "End"):
            line = pg.InfiniteLine(
                movable=True, pen=pen(style.window, 1), hoverPen=pen(style.baseline, 2)
            )
            line.setZValue(20)
            line.addMarker("o", position=0.88, size=6)
            line.setCursor(Qt.CursorShape.SizeHorCursor)
            line.hint = f"Drag the {name.lower()} of the selected window"
            line.hit_area = _BoundaryHitArea(line)
            plot.addItem(line, ignoreBounds=True)
            self.lines.append(line)
            line.sigDragged.connect(
                lambda _: preview(self.lines[0].value(), self.lines[1].value())
            )
            line.sigPositionChangeFinished.connect(lambda _: finish())
        self._view.sigXRangeChanged.connect(self._update_tips)
        self._view.sigResized.connect(self._update_tips)

    def _update_tips(self) -> None:
        # The transparent grip hit area takes hover events from marks below it.
        left, right = self._view.viewRange()[0]
        radius = (right - left) * _GRIP_RADIUS / max(1, self._view.width())
        for line in self.lines:
            marks = [
                text
                for time, text in self._marks
                if abs(time - line.value()) <= radius and left <= time <= right
            ]
            tip = "\n".join([line.hint, *marks])
            if tip != line.toolTip():
                line.setToolTip(tip)
                line.hit_area.setToolTip(tip)

    def show(self, model: InspectorModel) -> None:
        """Limit edits to the recording while leaving exact off-sample times intact."""
        t = model.draft.recording.timebase.time_s
        self._marks = mark_tooltips(model.draft.recording.marks, model.time_unit)
        for line in self.lines:
            # A shortcut can change the selected window between mouse moves.
            # Never let the old gesture continue on the new target.
            line.moving = False
            line.setVisible(model.window is not None)
            line.setBounds((t[0], t[-1]))
        if window := model.window:
            self.move(window.start_s, window.end_s)

    def move(self, start: float, end: float) -> None:
        """Synchronize an edit from another panel without emitting a drag."""
        self.lines[0].setValue(start)
        self.lines[1].setValue(end)
        self._update_tips()


class BoundsEditor(W.QWidget):
    """Display the exact editable bounds and the samples they contain."""

    entered = Signal(float, float)
    step = Signal(int, int)

    def __init__(self) -> None:
        super().__init__()
        self._unit = "s"
        self._seconds = (0.0, 0.0)
        self.fields: list[W.QLineEdit] = []
        self.labels: list[W.QLabel] = []
        self.sample_text = ""
        layout = W.QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(3)
        for i, edge in enumerate(("Start", "End")):
            if i:
                layout.addSpacing(6)
            label = W.QLabel(edge)
            self.labels.append(label)
            layout.addWidget(label)
            field = W.QLineEdit()
            field.setAccessibleName(edge)
            field.setMinimumWidth(54)
            field.setMaximumWidth(108)
            label.setBuddy(field)
            field.editingFinished.connect(self._entered)
            self.fields.append(field)
            layout.addWidget(field)
            for direction, arrow, word in (
                (-1, Qt.ArrowType.LeftArrow, "previous"),
                (1, Qt.ArrowType.RightArrow, "next"),
            ):
                button = W.QToolButton()
                button.setArrowType(arrow)
                text = f"Move {edge.lower()} to the {word} sample"
                button.setAccessibleName(text)
                button.setToolTip(text)
                button.clicked.connect(
                    lambda checked=False, edge=i, delta=direction: self.step.emit(
                        edge, delta
                    )
                )
                layout.addWidget(button)
        layout.addStretch()

    def display(self, model: InspectorModel, start: float, end: float) -> None:
        """Count original samples using the library's inclusive window rule."""
        self._unit = model.time_unit
        self._seconds = (start, end)
        for label, field, name, value in zip(
            self.labels, self.fields, ("Start", "End"), self._seconds, strict=True
        ):
            label.setText(f"{name} ({self._unit})")
            field.setText(str(value / TIME_UNITS[self._unit]))
            field.setCursorPosition(0)
        clock = model.draft.recording.timebase
        try:
            span = clock.index_range(start, end)
        except ValueError:
            self.sample_text = "Invalid bounds"
        else:
            t = clock.time_s[span]
            self.sample_text = (
                f"{len(t)} samples  ·  {time_text(t[0], self._unit)} to "
                f"{time_text(t[-1], self._unit)}"
            )
        self.setToolTip(self.sample_text)

    def _entered(self) -> None:
        if pair := self.pending():
            self.entered.emit(*pair)

    def pending(self) -> tuple[float, float] | None:
        """Read pending text too, since a save shortcut keeps keyboard focus."""
        if self.isHidden():
            return None
        # A change to one end must not round the other through display units.
        factor = TIME_UNITS[self._unit]
        pair = list(self._seconds)
        for i, field in enumerate(self.fields):
            try:
                value = float(field.text())
            except ValueError:
                value = float("nan")
            if value != pair[i] / factor:
                pair[i] = value * factor
        return (pair[0], pair[1]) if tuple(pair) != self._seconds else None
