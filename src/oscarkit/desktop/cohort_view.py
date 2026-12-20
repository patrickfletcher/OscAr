"""Read-only recording and condition tables for the current draft."""

from functools import partial
from typing import override

from PySide6 import QtWidgets as W
from PySide6.QtCore import QSignalBlocker, Qt, Signal
from PySide6.QtGui import QResizeEvent

from oscarkit import Draft

from .cohort import Cohort, RecordingRow, summarize

_COLUMNS = (
    "Recording",
    "Conditions in time order",
    "Windows",
    "Marks",
    "Top-level ROIs",
    "Child ROIs",
)


class _Recordings(W.QTableWidget):
    """Give the sequence spare width, with room to read it in a wide project."""

    def fit_sequence(self) -> None:
        if self.columnCount() > 1:
            remaining = self.viewport().width() - sum(
                self.columnWidth(j) for j in range(self.columnCount()) if j != 1
            )
            minimum = (
                self.fontMetrics().horizontalAdvance("Conditions in time order") + 25
            )
            self.setColumnWidth(1, max(minimum, remaining))

    @override
    def resizeEvent(self, event: QResizeEvent) -> None:
        super().resizeEvent(event)
        self.fit_sequence()
        if (current := self.currentItem()) is not None:
            self.scrollToItem(current)


def _configure(table: W.QTableWidget, name: str) -> None:
    table.setAccessibleName(name)
    table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
    table.setSelectionBehavior(W.QAbstractItemView.SelectionBehavior.SelectRows)
    table.setSelectionMode(W.QAbstractItemView.SelectionMode.SingleSelection)
    table.setHorizontalScrollMode(W.QAbstractItemView.ScrollMode.ScrollPerPixel)
    table.setAlternatingRowColors(True)
    table.setShowGrid(False)
    table.setWordWrap(False)
    table.verticalHeader().hide()
    table.verticalHeader().setDefaultSectionSize(table.fontMetrics().height() + 10)
    table.horizontalHeader().setDefaultAlignment(Qt.AlignmentFlag.AlignCenter)


def _cell(
    value: str | int, tip: str = "", *, missing: bool = False
) -> W.QTableWidgetItem:
    item = W.QTableWidgetItem(str(value))
    item.setToolTip(tip or str(value))
    if isinstance(value, int):
        item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
    if missing:
        font = item.font()
        font.setItalic(True)
        item.setFont(font)
    return item


def _recording(row: RecordingRow, fields: tuple[str, ...]) -> list[W.QTableWidgetItem]:
    name = row.name if row.include else f"{row.name} (excluded)"
    identity = _cell(name, "\n".join(filter(None, (name, row.reason, row.notes))))
    identity.setData(Qt.ItemDataRole.UserRole, row.name)
    labels = []
    details = []
    for window in row.windows:
        label = window.condition if window.condition.strip() else "Unlabelled"
        if not window.include:
            label += " (excluded)"
        labels.append(label)
        details.append(
            " · ".join(filter(None, (window.window_id, label, window.reason)))
        )
    return [
        identity,
        _cell(" → ".join(labels), "\n".join(details)),
        _cell(len(row.windows)),
        _cell(row.marks),
        _cell(row.top_level),
        _cell(row.children),
        *(
            _cell(value)
            if value is not None
            else _cell("—", f"Missing {key}", missing=True)
            for key, value in zip(fields, row.metadata, strict=True)
        ),
    ]


class CohortView(W.QWidget):
    """Share the explorer selection and keep the unit choice local to this view."""

    selected = Signal(str)
    inspect = Signal()

    def __init__(self) -> None:
        super().__init__()
        self._draft: Draft | None = None
        self._fields: tuple[str, ...] = ()
        self._hidden: set[str] = set()
        layout = W.QVBoxLayout(self)
        layout.setContentsMargins(2, 4, 2, 0)
        header = W.QHBoxLayout()
        layout.addLayout(header)
        self.total = W.QLabel()
        self.total.setWordWrap(True)
        font = self.total.font()
        font.setBold(True)
        self.total.setFont(font)
        header.addWidget(self.total, 1)
        self.column_button = W.QPushButton("Columns")
        self.columns = W.QMenu(self.column_button)
        self.column_button.setMenu(self.columns)
        self.column_button.setToolTip("Show or hide columns in this view only")
        header.addWidget(self.column_button)
        self.edit_metadata = W.QPushButton("Edit metadata…")
        header.addWidget(self.edit_metadata)
        self.show_traces = W.QPushButton("Show traces")
        self.show_traces.clicked.connect(self.inspect)
        header.addWidget(self.show_traces)
        split = W.QSplitter(Qt.Orientation.Vertical)
        split.setChildrenCollapsible(False)
        layout.addWidget(split, 1)
        self.recordings = _Recordings()
        _configure(self.recordings, "Recordings")
        self.recordings.currentCellChanged.connect(self._select)
        self.recordings.setWordWrap(True)
        self.recordings.verticalHeader().setSectionResizeMode(
            W.QHeaderView.ResizeMode.ResizeToContents
        )
        self.recordings.verticalHeader().setMinimumSectionSize(
            self.fontMetrics().height() + 9
        )
        self.recordings.verticalHeader().setMaximumSectionSize(
            4 * self.fontMetrics().height() + 9
        )
        self.recordings.cellActivated.connect(self.inspect)
        self.recordings.itemSelectionChanged.connect(self._keep_selection)
        split.addWidget(self.recordings)
        lower = W.QWidget()
        group = W.QVBoxLayout(lower)
        group.setContentsMargins(0, 4, 0, 0)
        controls = W.QHBoxLayout()
        group.addLayout(controls)
        title = W.QLabel("By condition")
        title.setFont(font)
        controls.addWidget(title)
        self.units = W.QLabel()
        self.units.setWordWrap(True)
        controls.addWidget(self.units, 1)
        self.unit_label = W.QLabel("Biological unit")
        controls.addWidget(self.unit_label)
        self.unit_field = W.QComboBox()
        self.unit_field.setAccessibleName("Biological unit")
        self.unit_field.setToolTip(
            "Choose the metadata field that identifies one donor or culture."
        )
        self.unit_field.setMaximumWidth(200)
        self.unit_field.currentIndexChanged.connect(self._count)
        controls.addWidget(self.unit_field)
        self.conditions = W.QTableWidget()
        _configure(self.conditions, "Counts by condition")
        group.addWidget(self.conditions)
        split.addWidget(lower)
        split.setSizes([380, 210])
        self.note = W.QLabel()
        self.note.setWordWrap(True)
        layout.addWidget(self.note)

    def reset(self, draft: Draft) -> None:
        """Start a new project without carrying over a biological unit choice."""
        self._draft = None
        self._hidden.clear()
        self._set_fields(draft.metadata_fields)

    def _set_fields(self, fields: tuple[str, ...], selected: str | None = None) -> None:
        self._fields = fields
        with QSignalBlocker(self.unit_field):
            self.unit_field.clear()
            self.unit_field.addItem("Choose field…")
            for key in fields:
                self.unit_field.addItem(key, key)
            if selected in fields:
                self.unit_field.setCurrentIndex(self.unit_field.findData(selected))
            self.unit_field.setVisible(bool(fields))
            self.unit_label.setVisible(bool(fields))

    def _show_columns(self, headers: tuple[str, ...]) -> None:
        # Store visibility by label so removing one field cannot hide its neighbor.
        self.columns.clear()
        for j, label in enumerate(headers):
            if j < 2:
                continue
            if j == len(_COLUMNS):
                self.columns.addSeparator()
            action = self.columns.addAction(label)
            action.setCheckable(True)
            action.setChecked(label not in self._hidden)
            self.recordings.setColumnHidden(j, not action.isChecked())
            action.toggled.connect(partial(self._toggle_column, j, label))

    def _toggle_column(self, j: int, label: str, visible: bool) -> None:
        if visible:
            self._hidden.discard(label)
        else:
            self._hidden.add(label)
        self.recordings.setColumnHidden(j, not visible)
        self.recordings.fit_sequence()

    def display(self, draft: Draft) -> None:
        """Refresh changed decisions and follow navigation without rebuilding rows."""
        table = self.recordings
        with QSignalBlocker(table):
            if draft.metadata_fields != self._fields:
                self._set_fields(draft.metadata_fields, self.unit_field.currentData())
                self._draft = None
            if self._draft is None or self._draft.recordings is not draft.recordings:
                fresh = self._draft is None
                summary = summarize(draft, self.unit_field.currentData())
                self._show_counts(summary)
                headers = _COLUMNS + tuple(
                    f"metadata.{key}" if key in _COLUMNS else key
                    for key in draft.metadata_fields
                )
                table.setColumnCount(len(headers))
                table.setHorizontalHeaderLabels(headers)
                table.setRowCount(len(summary.rows))
                for i, row in enumerate(summary.rows):
                    for j, item in enumerate(_recording(row, draft.metadata_fields)):
                        table.setItem(i, j, item)
                if fresh:
                    for j in range(table.columnCount()):
                        table.showColumn(j)
                    table.resizeColumnsToContents()
                    for j in range(table.columnCount()):
                        table.setColumnWidth(j, min(200, table.columnWidth(j) + 12))
                    self._show_columns(headers)
                    table.fit_sequence()
                    table.horizontalScrollBar().setValue(0)
            self._draft = draft
            selected = draft.recording.recording_id
            for i in range(table.rowCount()):
                identity = table.item(i, 0)
                assert identity is not None
                if identity.data(Qt.ItemDataRole.UserRole) == selected:
                    if table.currentRow() != i or not table.selectedItems():
                        table.setCurrentCell(i, max(table.currentColumn(), 0))
                        table.selectRow(i)
                    break

    def _keep_selection(self) -> None:
        # Ctrl-click must not clear the shared selection.
        table = self.recordings
        if table.currentRow() >= 0 and not table.selectedItems():
            table.selectRow(table.currentRow())

    def _select(self, row: int, column: int) -> None:
        if row >= 0:
            item = self.recordings.item(row, 0)
            assert item is not None
            self.selected.emit(item.data(Qt.ItemDataRole.UserRole))

    def _count(self) -> None:
        if self._draft is not None:
            self._show_counts(summarize(self._draft, self.unit_field.currentData()))

    def _show_counts(self, cohort: Cohort) -> None:
        total = cohort.total
        top = sum(row.top_level for row in cohort.rows)
        children = sum(row.children for row in cohort.rows)
        self.total.setText(
            f"Recordings  {total.recordings}  ·  Windows  {total.windows}"
            f"  ·  Top-level ROIs  {top}  ·  Child ROIs  {children}"
        )
        note = "Counts include excluded recordings and windows."
        missing = sum(row.metadata.count(None) for row in cohort.rows)
        if missing:
            note += f"    Missing metadata (—)  {missing}"
        self.note.setText(note)
        table = self.conditions
        headers = ["Condition", "Recordings", "Windows"]
        self.units.setText(
            "" if self.unit_field.count() > 1 else "  No recording metadata"
        )
        if total.units is not None:
            headers.extend(["Biological units", "Missing IDs"])
            self.units.setText(
                f"   {total.units} known units overall"
                f"  ·  Missing IDs  {total.missing_ids}"
            )
        table.setColumnCount(len(headers))
        table.setHorizontalHeaderLabels(headers)
        table.horizontalHeader().setSectionResizeMode(W.QHeaderView.ResizeMode.Stretch)
        table.setRowCount(len(cohort.conditions))
        for i, (label, group) in enumerate(cohort.conditions):
            table.setItem(i, 0, _cell(label or "Unlabelled", missing=label is None))
            table.setItem(i, 1, _cell(group.recordings))
            table.setItem(i, 2, _cell(group.windows))
            if group.units is not None and group.missing_ids is not None:
                table.setItem(i, 3, _cell(group.units))
                table.setItem(
                    i,
                    4,
                    _cell(group.missing_ids, "Recordings without a biological unit ID"),
                )
