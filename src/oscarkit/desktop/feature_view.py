"""Browse contributing observations without loading native curves into the table."""

from typing import override

from PySide6 import QtWidgets as W
from PySide6.QtCore import (
    QAbstractTableModel,
    QModelIndex,
    QPersistentModelIndex,
    Qt,
    Signal,
)

from oscarkit.results import Status

from .cohort import condition_label
from .inclusion import exclusion_text
from .results_model import Detector, Outcome, ResultRow, Rows

type Index = QModelIndex | QPersistentModelIndex
_DISPLAY = Qt.ItemDataRole.DisplayRole
_DASH = "—"
_ROOT = QModelIndex()


def _value(value: float | None) -> str:
    return _DASH if value is None else f"{value:.6g}"


def _status(value: Status) -> str:
    return "OK" if value == Status.OK else value.description


def _explanation(row: ResultRow, detector: Detector) -> str:
    interval = row.interval(detector)
    if row.scopes:
        return exclusion_text(row.scopes)
    if interval is None:
        return f"{Outcome.FAILED} · {row.failure}"
    if interval.mean_s is None:
        return f"{Outcome.UNAVAILABLE} · {interval.reason}"
    if interval.enough is None:
        return Outcome.AVAILABLE
    return "Meets minimum" if interval.enough else "Below minimum"


class _Features(QAbstractTableModel):
    """Format only visible cells. Keep selection anchored to the observation key."""

    def __init__(self, parent: W.QWidget) -> None:
        super().__init__(parent)
        self.rows: Rows = ()
        self.detector = Detector.PEAK
        self.field: str | None = None
        self.headers: tuple[str, ...] = ()

    def display(self, rows: Rows, detector: Detector, field: str | None) -> None:
        self.beginResetModel()
        self.rows = rows
        self.detector = detector
        self.field = field
        self.headers = (
            "Recording",
            "Window",
            "Condition",
            "ROI",
            *((f"ID · {field}",) if field else ()),
            "Mean (s)",
            "Cycles",
            "Intervals",
            "Longest run",
            "Result",
        )
        self.endResetModel()

    @override
    def rowCount(self, parent: Index = _ROOT) -> int:
        return 0 if parent.isValid() else len(self.rows)

    @override
    def columnCount(self, parent: Index = _ROOT) -> int:
        return 0 if parent.isValid() else len(self.headers)

    @override
    def headerData(
        self, section: int, orientation: Qt.Orientation, role: int = _DISPLAY
    ) -> object:
        if orientation == Qt.Orientation.Horizontal:
            name = self.headers[section]
            if role == _DISPLAY:
                return name
            if role == Qt.ItemDataRole.ToolTipRole:
                return {
                    "Cycles": "Complete cycles",
                    "Intervals": "Crossing intervals used for the mean",
                    "Longest run": "Most consecutive crossing intervals",
                    "Result": "Select a row for the reason and sample counts.",
                }.get(name, name)
        return None

    @override
    def data(self, index: Index, role: int = _DISPLAY) -> object:
        if not index.isValid() or role not in (_DISPLAY, Qt.ItemDataRole.ToolTipRole):
            return None
        row = self.rows[index.row()]
        key = row.key
        interval = row.interval(self.detector)
        values = [
            key.recording_id,
            key.window_id,
            condition_label(row.condition),
            key.roi_id,
        ]
        if self.field:
            values.append(str(row.unit(self.field) or _DASH))
        if interval:
            values.extend(
                _value(n)
                for n in (
                    interval.mean_s,
                    interval.cycles,
                    interval.intervals,
                    interval.longest,
                )
            )
        else:
            values.extend([_DASH] * 4)
        status = row.outcome(self.detector).value
        if interval and interval.mean_s is not None and interval.enough is not None:
            status = "Meets min." if interval.enough else "Below min."
        values.append(status if role == _DISPLAY else _explanation(row, self.detector))
        return values[index.column()]


class FeatureView(W.QWidget):
    """Keep the filtered rows and position when a researcher visits Traces."""

    inspect = Signal(object)
    clear_filter = Signal()

    def __init__(self) -> None:
        super().__init__()
        layout = W.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        actions = W.QHBoxLayout()
        self.caption = W.QLabel()
        self.caption.setTextFormat(Qt.TextFormat.PlainText)
        self.caption.setWordWrap(True)
        actions.addWidget(self.caption, 1)
        self.all_rows = W.QPushButton("All rows")
        self.all_rows.clicked.connect(self.clear_filter)
        actions.addWidget(self.all_rows)
        self.show_trace = W.QPushButton("Show trace")
        self.show_trace.clicked.connect(self._inspect)
        actions.addWidget(self.show_trace)
        layout.addLayout(actions)
        self.table = W.QTableView()
        self.table.setAccessibleName("Feature values")
        self.model = _Features(self.table)
        self.table.setModel(self.model)
        self.table.setSelectionBehavior(
            W.QAbstractItemView.SelectionBehavior.SelectRows
        )
        self.table.setSelectionMode(W.QAbstractItemView.SelectionMode.SingleSelection)
        self.table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setAlternatingRowColors(True)
        self.table.setWordWrap(False)
        self.table.setShowGrid(False)
        self.table.verticalHeader().hide()
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.horizontalHeader().setMinimumSectionSize(42)
        self.table.selectionModel().currentRowChanged.connect(self._details)
        self.table.selectionModel().selectionChanged.connect(self._keep_selection)
        self.table.activated.connect(self._inspect)
        layout.addWidget(self.table, 1)
        # Long exclusion notes must remain readable at laptop size.
        self.detail = W.QPlainTextEdit()
        self.detail.setAccessibleName("Observation details")
        self.detail.setReadOnly(True)
        self.detail.setFrameShape(W.QFrame.Shape.NoFrame)
        self.detail.setFixedHeight(self.detail.fontMetrics().lineSpacing() * 4 + 10)
        layout.addWidget(self.detail)

    def clear(self) -> None:
        """Release the previous revision, including a filtered selection."""
        self.model.display((), Detector.PEAK, None)
        self.caption.clear()
        self._details()

    def display(
        self, rows: Rows, detector: Detector, field: str | None, title: str
    ) -> None:
        """Reset on a change of inputs or filter, never on ordinary tab switching."""
        count = "1 row" if len(rows) == 1 else f"{len(rows)} rows"
        self.caption.setText(f"{title or 'All planned observations'} · {count}")
        self.all_rows.setEnabled(bool(title))
        self.model.display(rows, detector, field)
        fm = self.table.fontMetrics()
        for j, name in enumerate(self.model.headers):
            width = max(fm.horizontalAdvance(name) + 13, 94 if j == 0 else 44)
            if name == "Result":
                width = fm.horizontalAdvance("Unavailable") + 16
            self.table.setColumnWidth(j, min(165, width))
        self.table.scrollToTop()
        self.table.selectRow(0)
        self._details()

    def _keep_selection(self) -> None:
        # As in Cohort, Ctrl-click must not leave a hidden action target.
        index = self.table.currentIndex()
        if index.isValid() and not self.table.selectionModel().hasSelection():
            self.table.selectRow(index.row())

    def _current(self) -> ResultRow | None:
        index = self.table.currentIndex()
        return self.model.rows[index.row()] if index.isValid() else None

    def _inspect(self) -> None:
        if row := self._current():
            self.inspect.emit(row.key)

    def _details(self) -> None:
        row = self._current()
        self.show_trace.setEnabled(row is not None)
        if row is None:
            self.detail.clear()
            return
        key = row.key
        target = f"{key.recording_id} · {key.window_id} · ROI {key.roi_id}"
        if row.parent is not None:
            target += f" · Parent {row.parent}"
        message = f"{target} · {key.readout} · {_explanation(row, self.model.detector)}"
        if measured := row.measurement:
            duration = (
                f"{_value(measured.observed_s)} s observed"
                if measured.observed_s is not None
                else "Observed duration unavailable"
            )
            message += (
                f"\n{measured.selected} of {measured.usable} usable samples selected"
                f" · {measured.excluded} excluded · {duration}"
                f"\nBaseline · {_status(measured.baseline)}"
                f"    Reference spectrum · {_status(measured.spectrum)}"
            )
        self.detail.setPlainText(message)
        self.detail.setToolTip(f"Settings ID · {row.settings_id}")
