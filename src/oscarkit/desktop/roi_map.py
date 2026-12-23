"""Fit measured ROIs to the explorer without inventing an image boundary."""

from typing import override

from PySide6 import QtWidgets as W
from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import (
    QColor,
    QCursor,
    QMouseEvent,
    QPainter,
    QPainterPath,
    QPaintEvent,
)

from oscarkit import Recording, RoiBounds, resolve_roi_bounds

from .model import InspectorModel
from .style import PlotStyle, pen


def _fit(boxes: tuple[RoiBounds, ...], area: QRectF) -> dict[str, QRectF]:
    """Use one scale for both pixel axes and keep the source origin at top left."""
    left = min(b.x_px for b in boxes)
    top = min(b.y_px for b in boxes)
    width = max(b.x_px + b.width_px for b in boxes) - left
    height = max(b.y_px + b.height_px for b in boxes) - top
    scale = min(area.width() / width, area.height() / height)
    x = area.center().x() - width * scale / 2
    y = area.center().y() - height * scale / 2
    return {
        b.roi_id: QRectF(
            x + (b.x_px - left) * scale,
            y + (b.y_px - top) * scale,
            b.width_px * scale,
            b.height_px * scale,
        )
        for b in boxes
    }


def _outline(box: RoiBounds, rect: QRectF) -> QPainterPath:
    """Draw recorded vertices at pixel centres or estimate an ellipse from a box."""
    path = QPainterPath()
    if not box.vertices_px:
        path.addEllipse(rect)
        return path
    # Keep the interior when an acquisition traces a loop more than once
    # in the same direction. Use the same fill rule for clicks and paint.
    path.setFillRule(Qt.FillRule.WindingFill)
    for index, (x, y) in enumerate(box.vertices_px):
        px = rect.left() + (x - box.x_px + 0.5) * rect.width() / box.width_px
        py = rect.top() + (y - box.y_px + 0.5) * rect.height() / box.height_px
        if index == 0:
            path.moveTo(px, py)
        else:
            path.lineTo(px, py)
    path.closeSubpath()
    return path


class RoiMap(W.QWidget):
    """Select an ROI using the same paths that draw the map."""

    picked = Signal(str)

    def __init__(self) -> None:
        super().__init__()
        self.setMinimumHeight(max(108, 2 * self.fontMetrics().height() + 60))
        self.setAccessibleName("ROI map")
        self.setMouseTracking(True)
        self.setFocusPolicy(Qt.FocusPolicy.ClickFocus)
        self._paths: dict[str, QPainterPath] = {}
        self._choices = W.QMenu(self)
        self._choices.triggered.connect(lambda action: self.picked.emit(action.data()))
        self._recording: Recording | None = None
        self.boxes: tuple[RoiBounds, ...] = ()
        self.selected = ""
        self._parent: str | None = None
        self._peers: tuple[str, ...] = ()
        self._style = PlotStyle()
        self.hide()

    def display(self, model: InspectorModel, style: PlotStyle) -> None:
        """Follow recording changes, including replacement of the current source."""
        recording = model.draft.recording
        if self._recording is not recording:
            self._paths.clear()
            self._choices.close()
            self._choices.clear()
            self.unsetCursor()
            self._recording = recording
            self.boxes = resolve_roi_bounds(recording)
            self.setVisible(bool(self.boxes))
        self.selected = model.selection.roi_id
        if not self.boxes:
            self.setToolTip("")
            self.setAccessibleDescription("")
            return
        self._parent = model.parent_id
        self._peers = model.comparison_rois
        self._style = style
        box = next((b for b in self.boxes if b.roi_id == self.selected), None)
        info = (
            f"Selected {self.selected} · top left ({box.x_px}, {box.y_px}) px · "
            f"size {box.width_px} by {box.height_px} px"
            if box
            else f"No matching box for {self.selected}"
        )
        count = len(model.draft.current.rois)
        outlines = recording.roi_outlines
        source = (
            f"Recorded outlines from {outlines.filename}."
            if outlines
            else "Ellipses estimate positions from the reported boxes."
        )
        tip = (
            f"{info}\n{len(self.boxes)} of {count} ROIs have a matching box.\n"
            f"{source} Click a shape to select an ROI."
        )
        self.setToolTip(tip)
        self.setAccessibleDescription(tip)
        self.update()

    @override
    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        """Indicate where a click selects an ROI, including unlabelled shapes."""
        self._cursor_at(event.position())

    def _cursor_at(self, point: QPointF) -> None:
        if any(path.contains(point) for path in self._paths.values()):
            self.setCursor(Qt.CursorShape.PointingHandCursor)
        else:
            self.unsetCursor()

    @override
    def mousePressEvent(self, event: QMouseEvent) -> None:
        """Offer a choice when several ROIs cover the same point."""
        if event.button() != Qt.MouseButton.LeftButton:
            return super().mousePressEvent(event)
        hits = [
            b.roi_id
            for b in self.boxes
            if b.roi_id in self._paths
            and self._paths[b.roi_id].contains(event.position())
        ]
        if len(hits) == 1:
            self.picked.emit(hits[0])
        elif hits:
            self._choices.clear()
            for key in hits:
                action = self._choices.addAction(key.replace("&", "&&"))
                action.setData(key)
            self._choices.popup(event.globalPosition().toPoint())

    def _draw_title(self, painter: QPainter) -> int:
        """Give the selected ID and a missing match priority at narrow widths."""
        font = self.font()
        painter.setFont(font)
        regular = painter.fontMetrics()
        caption = "Recorded" if self.boxes[0].vertices_px else "Approximate"
        width = regular.horizontalAdvance(caption)
        located = any(b.roi_id == self.selected for b in self.boxes)
        heading = ("ROI map   " if located else "No box for ") + self.selected
        font.setBold(True)
        painter.setFont(font)
        bold = painter.fontMetrics()
        height = max(bold.height(), regular.height())
        # Reserve a second line for both states so moving to an unmapped ROI
        # never squeezes the ID between the heading and the caption.
        stack = (
            bold.horizontalAdvance("No box for " + self.selected) + 8 + width
            > self.width()
        )
        title = QRectF(0, 0, self.width(), height)
        room = self.width() if stack else self.width() - width - 8
        text = bold.elidedText(heading, Qt.TextElideMode.ElideRight, room)
        painter.setPen(self.palette().windowText().color())
        painter.drawText(title, Qt.AlignmentFlag.AlignLeft, text)
        font.setBold(False)
        painter.setFont(font)
        if stack:
            title.moveTop(height)
        painter.drawText(
            title,
            Qt.AlignmentFlag.AlignLeft if stack else Qt.AlignmentFlag.AlignRight,
            caption,
        )
        return int(title.bottom()) + 3

    @override
    def paintEvent(self, event: QPaintEvent) -> None:
        """Use the same display theme as the traces."""
        self._paths.clear()
        if not self.boxes:
            return
        style = self._style
        with QPainter(self) as painter:
            painter.setRenderHint(QPainter.RenderHint.Antialiasing)
            panel = QRectF(self.rect())
            panel.setTop(self._draw_title(painter))
            if panel.height() <= 20:
                return
            painter.fillRect(panel, QColor(style.background))
            rects = _fit(self.boxes, panel.adjusted(10, 10, -10, -10))
            # The selected ROI is always in front of nested or overlapping boxes.
            order = sorted(self.boxes, key=lambda box: box.roi_id == self.selected)
            for box in order:
                key = box.roi_id
                active = key == self.selected
                peer = self._parent is not None and key in self._peers
                color = (
                    style.selected_roi
                    if active
                    else style.parent
                    if peer
                    else style.context
                )
                pattern = (
                    Qt.PenStyle.DashLine
                    if key == self._parent
                    else Qt.PenStyle.SolidLine
                )
                painter.setPen(pen(color, 2.5 if active else 1.4, pattern))
                fill = QColor(color)
                fill.setAlpha(76 if active else 28)
                painter.setBrush(fill)
                path = _outline(box, rects[key])
                self._paths[key] = path
                painter.drawPath(path)
            self._labels(painter, rects)
        if self.underMouse():
            self._cursor_at(self.mapFromGlobal(QCursor.pos()).toPointF())

    def _labels(self, painter: QPainter, rects: dict[str, QRectF]) -> None:
        # Keep a label inside its own shape. The heading can always identify
        # a small selection, even among overlapping boxes.
        occupied: list[QRectF] = []
        for key in sorted(rects, key=lambda k: k != self.selected):
            rect = rects[key]
            active = key == self.selected
            font = painter.font()
            font.setBold(active)
            painter.setFont(font)
            metrics = painter.fontMetrics()
            label = QRectF(
                0, 0, metrics.horizontalAdvance(key) + 6, metrics.height() + 2
            )
            label.moveCenter(rect.center())
            if (
                not rect.contains(label)
                or (self.boxes[0].vertices_px and not self._paths[key].contains(label))
                or any(label.intersects(r) for r in occupied)
                or any(
                    other != key
                    and bounds.intersects(label)
                    and not bounds.contains(rect)
                    for other, bounds in rects.items()
                )
            ):
                continue
            occupied.append(label)
            painter.setPen(QColor(self._style.foreground))
            painter.drawText(label, Qt.AlignmentFlag.AlignCenter, key)
