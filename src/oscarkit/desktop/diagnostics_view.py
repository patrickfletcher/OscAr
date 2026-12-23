"""Show the observations and distinct IDs that supply the selected feature."""

from PySide6 import QtWidgets as W
from PySide6.QtCore import QSignalBlocker, Qt, Signal

from .cohort import condition_label
from .results_model import (
    Condition,
    Count,
    Detector,
    Feature,
    Outcome,
    Rows,
    by_condition,
    paired,
)


class DiagnosticsView(W.QWidget):
    """Choose a count to see exactly which observations it includes."""

    inspect = Signal(str, object)

    def __init__(self) -> None:
        super().__init__()
        layout = W.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        self.note = W.QLabel()
        self.note.setTextFormat(Qt.TextFormat.PlainText)
        self.note.setWordWrap(True)
        layout.addWidget(self.note)
        self.table = W.QTableWidget()
        self.table.setAccessibleName("Feature availability by condition")
        self.table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionMode(W.QAbstractItemView.SelectionMode.SingleSelection)
        self.table.setAlternatingRowColors(True)
        self.table.setShowGrid(False)
        self.table.setWordWrap(False)
        self.table.verticalHeader().hide()
        self.table.cellClicked.connect(self._inspect)
        self.table.cellActivated.connect(self._inspect)
        layout.addWidget(self.table, 1)

        self.comparison = W.QWidget()
        # Wrap between choices and counts at large font sizes, as in Cohort.
        pairing = W.QFormLayout(self.comparison)
        pairing.setContentsMargins(0, 0, 0, 0)
        pairing.setRowWrapPolicy(W.QFormLayout.RowWrapPolicy.WrapLongRows)
        choices = W.QWidget()
        compare = W.QHBoxLayout(choices)
        compare.setContentsMargins(0, 0, 0, 0)
        compare.addWidget(W.QLabel("Pair"))
        self.first = W.QComboBox()
        self.second = W.QComboBox()
        self.first.setAccessibleName("First condition")
        self.second.setAccessibleName("Second condition")
        for box in (self.first, self.second):
            box.setSizeAdjustPolicy(
                W.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon
            )
            box.setMinimumContentsLength(8)
            box.currentIndexChanged.connect(self._pairs)
        compare.addWidget(self.first, 1)
        compare.addWidget(W.QLabel("with"))
        compare.addWidget(self.second, 1)
        self.both = W.QPushButton()
        self.qualified = W.QPushButton()
        self.both.clicked.connect(lambda: self._inspect_pair(False))
        self.qualified.clicked.connect(lambda: self._inspect_pair(True))
        counts = W.QHBoxLayout()
        counts.addWidget(self.both)
        counts.addWidget(self.qualified)
        pairing.addRow(choices, counts)
        layout.addWidget(self.comparison)
        self.hint = W.QLabel()
        self.hint.setTextFormat(Qt.TextFormat.PlainText)
        self.hint.setWordWrap(True)
        layout.addWidget(self.hint)
        self.groups: tuple[Condition, ...] = ()
        self.rows: Rows = ()
        self._field: str | None = None
        self._feature: Feature = Detector.PEAK
        self._paired: dict[bool, Count] = {}

    def clear(self) -> None:
        """Release the previous revision's contributing observations."""
        self.rows = ()
        self.groups = ()
        self._paired.clear()
        self.table.setRowCount(0)

    def display(self, rows: Rows, feature: Feature, field: str | None) -> None:
        """Use counts for decisions and the returned support flag for qualification."""
        self.rows, self._field, self._feature = rows, field, feature
        self.groups = by_condition(rows, feature, field)
        timing = isinstance(feature, Detector)
        self.qualified.setVisible(timing)
        headers = [
            "Condition",
            "Planned",
            *(s.value for s in Outcome),
            *(["Meet\nminimum"] if timing else []),
            "Distinct\nIDs",
        ]
        table = self.table
        table.setCurrentCell(-1, -1)
        table.setColumnCount(len(headers))
        table.setHorizontalHeaderLabels(headers)
        table.setRowCount(len(self.groups))
        for i, group in enumerate(self.groups):
            label = condition_label(group.label)
            name = W.QTableWidgetItem(label)
            name.setToolTip(label)
            table.setItem(i, 0, name)
            for j, cell in enumerate(group.counts, 1):
                item = W.QTableWidgetItem(str(cell.value))
                item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                if cell.value:
                    font = item.font()
                    font.setUnderline(True)
                    item.setFont(font)
                    count = "1 row" if len(cell.rows) == 1 else f"{len(cell.rows)} rows"
                    item.setToolTip(f"Show {count} in Features")
                table.setItem(i, j, item)
        header = table.horizontalHeader()
        header.setMinimumSectionSize(
            header.fontMetrics().horizontalAdvance("Unavailable") + 16
        )
        header.setSectionResizeMode(W.QHeaderView.ResizeMode.Stretch)
        note = (
            "Available includes short runs."
            if timing
            else "A measured zero is available."
        )
        self.note.setText(f"Select a count to see its rows. {note}")
        ids = table.horizontalHeaderItem(len(headers) - 1)
        assert ids is not None
        ids.setToolTip("Distinct IDs with a value for the selected feature.")
        labels = [g.label for g in self.groups if g.label is not None]
        for i, box in enumerate((self.first, self.second)):
            with QSignalBlocker(box):
                previous = box.currentData()
                box.clear()
                for value in labels:
                    box.addItem(condition_label(value), value)
                box.setCurrentIndex(labels.index(previous) if previous in labels else i)
        self.comparison.setVisible(len(labels) >= 2)
        self._pairs()

    def _inspect(self, i: int, j: int) -> None:
        if j > 0 and (cell := self.groups[i].counts[j - 1]).value:
            heading = self.table.horizontalHeaderItem(j)
            assert heading is not None
            label = condition_label(self.groups[i].label)
            text = heading.text().replace("\n", " ")
            if j == self.table.columnCount() - 1:  # Distinct IDs
                text += f" · {self._id_count(cell)}"
            self.inspect.emit(f"{label} · {text}", cell.rows)

    def _id_count(self, count: Count) -> str:
        unit = f"{self._field} ID" if self._field else "ROI"
        return f"{count.value} {unit}{'s' if count.value != 1 else ''}"

    def _pairs(self) -> None:
        first, second = self.first.currentData(), self.second.currentData()
        for box in (self.first, self.second):
            box.setToolTip(box.currentText())
        self._paired.clear()
        if self._field:
            missing = sum(g.missing_ids for g in self.groups)
            text = (
                f"Counting distinct {self._field} IDs. "
                f"Available rows missing an ID · {missing}."
            )
        else:
            text = (
                "Counting ROIs by recording and ROI ID. "
                "To count biological units, choose a field in Cohort."
            )
        if self.first.count() < 2:
            self.hint.setText(text + " Pairing needs two labelled conditions.")
            return
        if first == second:
            self.hint.setText(text + " Choose two different conditions.")
        else:
            self.hint.setText(
                text + " Values can come from any repeat. Each matching ID counts once."
            )
        for minimum, button, label in (
            (False, self.both, "Available in both"),
            (True, self.qualified, "Meet minimum in both"),
        ):
            if minimum and not isinstance(self._feature, Detector):
                continue
            count = (
                Count(0, ())
                if first == second
                else paired(
                    self.rows,
                    self._feature,
                    self._field,
                    first,
                    second,
                    minimum=minimum,
                )
            )
            self._paired[minimum] = count
            button.setText(f"{label} · {count.value if first != second else '—'}")
            button.setEnabled(count.value > 0)
            button.setToolTip("Show contributing rows in both conditions")

    def _inspect_pair(self, minimum: bool) -> None:
        title = "Meet minimum in both" if minimum else "Available in both"
        count = self._paired[minimum]
        self.inspect.emit(
            f"{self.first.currentText()} and {self.second.currentText()} · {title}"
            f" · any repeat · {self._id_count(count)}",
            count.rows,
        )
