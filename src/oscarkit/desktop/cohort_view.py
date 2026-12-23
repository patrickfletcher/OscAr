"""Read-only recording and condition tables for the current draft."""

import json
from functools import partial
from typing import override

from PySide6 import QtWidgets as W
from PySide6.QtCore import QSignalBlocker, Qt, Signal
from PySide6.QtGui import QResizeEvent

from oscarkit import Draft

from .cohort import (
    BY_PROTOCOL,
    Cell,
    Cohort,
    Counts,
    Group,
    RecordingRow,
    condition_label,
    protocol_text,
    summarize,
)
from .metadata import PROTOCOL_HELP

_COLUMNS = (
    "Recording",
    "Protocol",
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
            minimum = 22 * self.fontMetrics().averageCharWidth() + 48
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
    sequence, details = protocol_text(row.windows)
    return [
        identity,
        _cell(sequence, details),
        _cell(len(row.windows)),
        _cell(row.marks),
        _cell(
            row.top_level,
            f"Pending parent review · {', '.join(row.pending)}" if row.pending else "",
        ),
        _cell(row.children),
        *(
            _cell(value)
            if value is not None
            else _cell("—", f"Missing {key}", missing=True)
            for key, value in zip(fields, row.metadata, strict=True)
        ),
    ]


def _group_label(key: Group) -> str:
    if key is None:
        return "Missing"
    if isinstance(key, tuple):
        sequence = " → ".join(condition_label(value) for value in key)
        return json.dumps(sequence) if sequence == "All groups" else sequence
    if key in {"Missing", "All groups"} or '"' in key:
        return json.dumps(key, ensure_ascii=False)
    return key


def _description(counts: Counts) -> str:
    if not counts.recordings:
        return "No window for this combination"
    text = f"Recordings  {counts.recordings}  ·  Windows  {counts.windows}"
    if counts.units is not None:
        text += (
            f"  ·  Known units  {counts.units}  ·  Missing IDs  {counts.missing_ids}"
        )
    return text


class _Conditions(W.QTableWidget):
    """Inspect a count without changing the current recording or requesting results."""

    def __init__(self) -> None:
        super().__init__()
        _configure(self, "Counts by condition")
        self.verticalHeader().setMaximumWidth(160)
        self.verticalHeader().setDefaultAlignment(Qt.AlignmentFlag.AlignCenter)
        self.verticalHeader().setTextElideMode(Qt.TextElideMode.ElideRight)
        self.horizontalHeader().setTextElideMode(Qt.TextElideMode.ElideRight)
        self._cohort: Cohort | None = None
        self._group_field: str | None = None
        self._widths: list[int] = []

    @override
    def resizeEvent(self, event: QResizeEvent) -> None:
        super().resizeEvent(event)
        self._fit_columns()

    def _fit_columns(self) -> None:
        # Reserve space for the longer sequences before sharing the remainder.
        if not self._widths:
            return
        spare = max(0, self.viewport().width() - sum(self._widths))
        extra, last = divmod(spare, len(self._widths))
        for j, width in enumerate(self._widths):
            self.setColumnWidth(j, width + extra + (j < last))

    def display(self, cohort: Cohort, group_field: str | None, count: str) -> None:
        """Preserve a selected combination by label and field, never by position."""
        i, j = self.currentRow(), self.currentColumn()
        selected = None
        previous = self._cohort
        if previous and self._group_field == group_field and i >= 0 and j >= 0:
            label = previous.conditions[i].label
            if previous.groups and j < len(previous.groups):
                key = previous.groups[j]
                j = cohort.groups.index(key) if key in cohort.groups else -1
            elif previous.groups:
                j = len(cohort.groups)
            for index, row in enumerate(cohort.conditions):
                if row.label == label:
                    selected = index, j
                    break
        self._cohort = cohort
        self._group_field = group_field
        grouped = bool(cohort.groups)
        headers = ["Condition", "Recordings", "Windows"]
        if cohort.total.units is not None:
            headers.extend(["Known units", "Missing IDs"])
        if grouped:
            headers = [_group_label(key) for key in cohort.groups] + ["All groups"]
        with QSignalBlocker(self):
            self.setCurrentCell(-1, -1)
            self._widths = []
            self.clear()
            behavior = W.QAbstractItemView.SelectionBehavior
            self.setSelectionBehavior(
                behavior.SelectItems if grouped else behavior.SelectRows
            )
            self.setColumnCount(len(headers))
            self.setRowCount(len(cohort.conditions))
            # Keep the condition visible while scrolling across many groups.
            self.verticalHeader().setVisible(grouped)
            for j, header in enumerate(headers):
                item = _cell(header)
                if grouped and j == len(headers) - 1:
                    item.setToolTip(
                        "Count each recording and known unit once across groups."
                    )
                elif not grouped and header == "Missing IDs":
                    item.setToolTip("Recordings without a biological unit ID")
                self.setHorizontalHeaderItem(j, item)
            for i, row in enumerate(cohort.conditions):
                label = condition_label(row.label)
                name = _cell(label, missing=row.label is None)
                if not grouped:
                    self.setItem(i, 0, name)
                    totals = row.total.counts
                    values = [
                        totals.recordings,
                        totals.windows,
                        totals.units,
                        totals.missing_ids,
                    ]
                    for j, value in enumerate(values, start=1):
                        if value is not None:
                            self.setItem(i, j, _cell(value, _description(totals)))
                    continue
                self.setVerticalHeaderItem(i, name)
                for j, cell in enumerate((*row.groups, row.total)):
                    counts = cell.counts
                    value = {
                        "units": counts.units,
                        "windows": counts.windows,
                        "recordings": counts.recordings,
                    }[count]
                    assert value is not None
                    text = value if counts.windows else "—"
                    item = _cell(
                        text, f"{label} · {headers[j]}\n{_description(counts)}"
                    )
                    item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                    if j == len(row.groups):
                        font = item.font()
                        font.setBold(True)
                        item.setFont(font)
                    self.setItem(i, j, item)
            self.resizeColumnsToContents()
            self._widths = [
                min(400, max(80, self.columnWidth(j) + 14))
                for j in range(self.columnCount())
            ]
            self._fit_columns()
            if selected and 0 <= selected[1] < self.columnCount():
                self.setCurrentCell(*selected)
            else:
                self.horizontalScrollBar().setValue(0)
                self.verticalScrollBar().setValue(0)

    def selected_cell(self) -> tuple[str, Cell] | None:
        """Read the same group behind the number, including zero known units."""
        i, j = self.currentRow(), self.currentColumn()
        if self._cohort is None or i < 0 or j < 0 or not self.selectedItems():
            return None
        row = self._cohort.conditions[i]
        title = condition_label(row.label)
        if not row.groups:
            return title, row.total
        header = self.horizontalHeaderItem(j)
        assert header is not None
        title += " · " + header.text()
        return title, row.groups[j] if j < len(row.groups) else row.total


def _show_count(label: W.QLabel, title: str, cell: Cell, separator: str) -> None:
    # A single long identifier must not impose its width on the whole inspector.
    short = label.fontMetrics().elidedText(title, Qt.TextElideMode.ElideMiddle, 400)
    label.setToolTip(title if short != title else "")
    label.setText(short + separator + _description(cell.counts))


def _windows(
    parent: W.QWidget, title: str, cell: Cell, unit: str | None, group: str | None
) -> None:
    dialog = W.QDialog(parent)
    dialog.setWindowTitle("Windows by recording")
    dialog.resize(660, 400)
    layout = W.QVBoxLayout(dialog)
    summary = W.QLabel()
    summary.setWordWrap(True)
    summary.setTextFormat(Qt.TextFormat.PlainText)
    _show_count(summary, title, cell, "\n")
    layout.addWidget(summary)
    headers = ["Recording", "Window IDs in time order"]
    if unit:
        headers.append(f"Unit · {unit}")
    if group and group != unit:
        headers.append("Protocol" if group == BY_PROTOCOL else f"Group · {group}")
    table = W.QTableWidget(len(cell.contributions), len(headers))
    _configure(table, "Windows by recording")
    table.setHorizontalHeaderLabels(headers)
    for i, entry in enumerate(cell.contributions):
        row = entry.row
        identity = row.name if row.include else f"{row.name} (excluded)"
        windows = ", ".join(
            w.window_id if w.include else f"{w.window_id} (excluded)"
            for w in entry.windows
        )
        _, details = protocol_text(entry.windows)
        items = [_cell(identity, row.reason), _cell(windows, details)]
        if unit:
            items.append(_cell(row.unit or "—", missing=row.unit is None))
        if group and group != unit:
            items.append(_cell(_group_label(row.group), missing=row.group is None))
        for j, item in enumerate(items):
            table.setItem(i, j, item)
    table.resizeColumnsToContents()
    table.horizontalHeader().setStretchLastSection(True)
    layout.addWidget(table)
    if cell.shares_units:
        layout.addWidget(
            W.QLabel(
                "Some units appear in several groups. The total counts each ID once."
            )
        )
    close = W.QDialogButtonBox(W.QDialogButtonBox.StandardButton.Close)
    close.rejected.connect(dialog.reject)
    layout.addWidget(close)
    dialog.exec()
    dialog.deleteLater()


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
        totals = W.QVBoxLayout()
        totals.setSpacing(2)
        totals.addWidget(self.total)
        self.units = W.QLabel()
        self.units.setWordWrap(True)
        totals.addWidget(self.units)
        header.addLayout(totals, 1)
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
        # Wrap between related choices so grouping cannot widen the Traces tab.
        controls = W.QFormLayout()
        controls.setRowWrapPolicy(W.QFormLayout.RowWrapPolicy.WrapLongRows)
        controls.setVerticalSpacing(3)
        controls.setHorizontalSpacing(12)
        group.addLayout(controls)
        totals_by_unit = W.QWidget()
        unit_controls = W.QHBoxLayout(totals_by_unit)
        unit_controls.setContentsMargins(0, 0, 0, 0)
        title = W.QLabel("By condition")
        title.setFont(font)
        unit_controls.addWidget(title)
        unit_controls.addSpacing(8)
        self.unit_label = W.QLabel("Biological unit")
        unit_controls.addWidget(self.unit_label)
        self.unit_field = W.QComboBox()
        self.unit_field.setAccessibleName("Biological unit")
        self.unit_field.setToolTip(
            "Choose the metadata field that identifies one donor or culture."
        )
        unit_controls.addWidget(self.unit_field)
        comparison = W.QHBoxLayout()
        comparison.setSpacing(6)
        comparison.addWidget(W.QLabel("Group by"))
        self.group_field = W.QComboBox()
        self.group_field.setAccessibleName("Group by")
        self.group_field.setToolTip(
            "Compare conditions across recording groups or protocols."
        )
        comparison.addWidget(self.group_field)
        self.count_label = W.QLabel("Count")
        comparison.addWidget(self.count_label)
        self.count = W.QComboBox()
        self.count.setAccessibleName("Count")
        self.count.addItem("Recordings", "recordings")
        self.count.addItem("Windows", "windows")
        comparison.addWidget(self.count)
        for box in (self.unit_field, self.group_field, self.count):
            box.setSizeAdjustPolicy(
                W.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon
            )
            box.setMinimumContentsLength(8)
            box.setMaximumWidth(165)
            box.currentIndexChanged.connect(self._count)
        about = W.QToolButton()
        about.setText("?")
        about.setAccessibleName("About cohort counts")
        about.setToolTip("How protocols and counts work")
        about.clicked.connect(self._about_counts)
        comparison.addWidget(about)
        comparison.addStretch()
        controls.addRow(totals_by_unit, comparison)
        self.conditions = _Conditions()
        self.conditions.itemSelectionChanged.connect(self._describe)
        self.conditions.cellActivated.connect(self._show_windows)
        group.addWidget(self.conditions)
        detail = W.QHBoxLayout()
        self.selection = W.QLabel()
        self.selection.setTextFormat(Qt.TextFormat.PlainText)
        self.selection.setWordWrap(True)
        detail.addWidget(self.selection, 1)
        self.show_windows = W.QPushButton("Show windows…")
        self.show_windows.clicked.connect(self._show_windows)
        detail.addWidget(self.show_windows)
        group.addLayout(detail)
        split.addWidget(lower)
        split.setSizes([300, 290])
        self.note = W.QLabel()
        self.note.setWordWrap(True)
        layout.addWidget(self.note)

    def _about_counts(self) -> None:
        W.QMessageBox.information(
            self,
            "About cohort counts",
            PROTOCOL_HELP + "\n\n"
            "Compare recordings, windows or known biological units. "
            "A repeated condition adds a window. Each recording and each known unit "
            "counts once per condition in each group. "
            "The total across groups counts shared IDs once.\n\n"
            "A dash in the matrix means no window in this group. "
            "Zero known units means the recordings lack IDs. "
            "Missing IDs counts those recordings.\n\n"
            "Counts describe the design, including excluded recordings and windows. "
            "Check the exported feature table for available measurements.",
        )

    def reset(self, draft: Draft) -> None:
        """Start a new project without carrying over any design view choices."""
        self._draft = None
        self._hidden.clear()
        self.conditions.clearSelection()
        self.conditions.setCurrentCell(-1, -1)
        with QSignalBlocker(self.count):
            self.count.setCurrentIndex(0)
        self._set_fields(draft.metadata_fields)

    def _set_fields(self, fields: tuple[str, ...]) -> None:
        self._fields = fields
        for box in (self.unit_field, self.group_field):
            selected = box.currentData() if self._draft is not None else None
            with QSignalBlocker(box):
                box.clear()
                if box is self.group_field:
                    box.addItem("No grouping")
                    box.addItem("Protocol", BY_PROTOCOL)
                else:
                    box.addItem("Choose field…")
                for key in fields:
                    label = f"metadata.{key}" if key in _COLUMNS else key
                    box.addItem(label, key)
                if selected is not None:
                    box.setCurrentIndex(max(0, box.findData(selected)))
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
                self._set_fields(draft.metadata_fields)
                self._draft = None
            if self._draft is None or self._draft.recordings is not draft.recordings:
                fresh = self._draft is None
                summary = summarize(
                    draft, self.unit_field.currentData(), self.group_field.currentData()
                )
                self._show_counts(summary)
                headers = _COLUMNS + tuple(
                    f"metadata.{key}" if key in _COLUMNS else key
                    for key in draft.metadata_fields
                )
                table.setColumnCount(len(headers))
                table.setHorizontalHeaderLabels(headers)
                protocol = table.horizontalHeaderItem(1)
                assert protocol is not None
                protocol.setToolTip(PROTOCOL_HELP)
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
            self._show_counts(
                summarize(
                    self._draft,
                    self.unit_field.currentData(),
                    self.group_field.currentData(),
                )
            )

    def _show_counts(self, cohort: Cohort) -> None:
        total = cohort.total
        top = sum(row.top_level for row in cohort.rows)
        children = sum(row.children for row in cohort.rows)
        self.total.setText(
            f"Recordings  {total.recordings}  ·  Windows  {total.windows}"
            f"  ·  Top-level ROIs  {top}  ·  Child ROIs  {children}"
        )
        note = "Counts include excluded recordings and windows."
        pending = sum(len(row.pending) for row in cohort.rows)
        if pending:
            note += f"    Pending parent review among top-level ROIs  {pending}"
        missing = sum(row.metadata.count(None) for row in cohort.rows)
        if missing:
            note += f"    Missing metadata values  {missing}"
        self.note.setText(note)
        with QSignalBlocker(self.count):
            if total.units is None:
                if self.count.currentData() == "units":
                    self.count.setCurrentIndex(0)
                if self.count.count() > 2:
                    self.count.removeItem(2)
            elif self.count.count() == 2:
                self.count.addItem("Known units", "units")
        self.units.setVisible(total.units is not None)
        self.units.setText(
            f"{total.units} known units overall  ·  Missing IDs  {total.missing_ids}"
            if total.units is not None
            else ""
        )
        self.count.setVisible(bool(cohort.groups))
        self.count_label.setVisible(bool(cohort.groups))
        self.conditions.display(
            cohort, self.group_field.currentData(), self.count.currentData()
        )
        self._describe()

    def _describe(self) -> None:
        selected = self.conditions.selected_cell()
        self.show_windows.setEnabled(bool(selected and selected[1].counts.windows))
        if selected:
            _show_count(self.selection, *selected, "  ·  ")
        else:
            self.selection.setToolTip("")
            self.selection.setText(
                "Select a count to inspect its recordings and windows."
            )

    def _show_windows(self) -> None:
        selected = self.conditions.selected_cell()
        if selected and selected[1].counts.windows:
            _windows(
                self,
                *selected,
                self.unit_field.currentData(),
                self.group_field.currentData(),
            )
