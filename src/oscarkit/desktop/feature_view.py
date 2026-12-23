"""Follow one saved observation between a compact table, a plot and its trace."""

from dataclasses import replace
from functools import partial
from typing import override

from PySide6 import QtWidgets as W
from PySide6.QtCore import QModelIndex, QSignalBlocker, Qt, Signal
from PySide6.QtGui import QAction, QMouseEvent

from oscarkit.model import ObservationKey
from oscarkit.results import Status

from .availability import sample_details
from .feature_table import (
    LABELS,
    FeatureTable,
    ValueBars,
    ValueSort,
    explanation,
)
from .results_model import (
    Detector,
    Feature,
    ResultRow,
    Rows,
    SampleFeature,
    window_order,
)
from .window_order import WindowGrid, WindowPoints


def _status(value: Status) -> str:
    if value == Status.NOT_REQUESTED:
        return "Not requested"
    return "OK" if value == Status.OK else value.description


def _details(row: ResultRow, feature: Feature, field: str | None) -> str:
    key = row.key
    target = f"{key.recording_id} · {key.window_id} · ROI {key.roi_id}"
    if row.parent is not None:
        target += f" · Parent {row.parent}"
    if field:
        target += f" · {field} {row.unit(field) or '—'}"
    text = f"{target} · {key.readout} · {LABELS[feature]} · {explanation(row, feature)}"
    m = row.measurement
    if m is None:
        return text
    selected = f"{m.selected} of {m.usable} usable samples selected"
    if isinstance(feature, SampleFeature):
        text += "\n" + sample_details(m.samples, m.raw_unit, m.unit)
        segments = "segment" if m.segments == 1 else "segments"
        text += (
            f"\n{m.samples.n_observed} observed · {m.segments} {segments} · "
            f"{selected} for timing    "
            f"Baseline fit · {_status(m.samples.baseline_status)}"
        )
        if m.baseline != m.samples.corrected_status:
            text += f"    Processing · {_status(m.baseline)}"
    else:
        interval = row.interval(feature)
        assert interval is not None
        duration = (
            f"{m.observed_s:.6g} s observed"
            if m.observed_s is not None
            else "Observed duration unavailable"
        )
        cycles, intervals, longest = (
            "—" if n is None else str(n)
            for n in (interval.cycles, interval.intervals, interval.longest)
        )
        text += (
            f"\nComplete cycles · {cycles}    Intervals · {intervals}"
            f"    Longest run · {longest}"
            f"\n{selected} · {m.excluded} excluded · {duration}"
            f"\nBaseline · {_status(m.baseline)}"
            f"    Reference spectrum · {_status(m.spectrum)}"
        )
    return text


class _Header(W.QHeaderView):
    """Leave sorting on the name. Clicking the availability line opens its counts."""

    counts = Signal(int)

    @override
    def mousePressEvent(self, event: QMouseEvent) -> None:
        pos = event.position().toPoint()
        column = self.logicalIndexAt(pos)
        model = self.model()
        if (
            event.button() == Qt.MouseButton.LeftButton
            and pos.y() >= self.height() / 2
            and column >= 0
            and "\n" in str(model.headerData(column, Qt.Orientation.Horizontal))
        ):
            self.counts.emit(column)
            event.accept()
            return
        super().mousePressEvent(event)


class FeatureView(W.QWidget):
    """Share one observation key and one focused feature between both views."""

    inspect = Signal(object)
    focus_feature = Signal(object)
    show_counts = Signal(object)

    def __init__(self) -> None:
        super().__init__()
        self._planned: Rows = ()
        self._series: dict[str, tuple[Rows, ...]] = {}
        self._feature: Feature = Detector.PEAK
        self._last_key: ObservationKey | None = None
        layout = W.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        actions = W.QHBoxLayout()
        self.views = W.QTabBar()
        self.views.setExpanding(False)
        self.views.addTab("Values")
        self.views.addTab("Window order")
        self.views.setAccessibleName("Feature view")
        actions.addWidget(self.views)
        self.caption = W.QLabel()
        self.caption.setTextFormat(Qt.TextFormat.PlainText)
        self.caption.setWordWrap(True)
        actions.addWidget(self.caption, 1)
        self.bars = W.QCheckBox("Show value bars")
        self.bars.setChecked(True)
        self.bars.setToolTip(
            "Compare values within one column. Each bar runs from zero to the "
            "cell's value. Each column keeps its own scale when you filter rows."
        )
        actions.addWidget(self.bars)
        self.columns = W.QPushButton("Columns")
        menu = W.QMenu(self.columns)
        self.columns.setMenu(menu)
        self.choices: dict[Feature, QAction] = {}
        for feature, label in LABELS.items():
            action = menu.addAction(label)
            action.setCheckable(True)
            action.setChecked(True)
            action.toggled.connect(partial(self._toggle, feature))
            self.choices[feature] = action
        actions.addWidget(self.columns)
        self.all_rows = W.QPushButton("All rows")
        self.all_rows.clicked.connect(self._restore)
        actions.addWidget(self.all_rows)
        self.show_trace = W.QPushButton("Show trace")
        self.show_trace.clicked.connect(self._inspect)
        actions.addWidget(self.show_trace)
        layout.addLayout(actions)
        self.table = W.QTableView()
        self.table.setAccessibleName("Feature values")
        self.model = FeatureTable(self.table)
        self.sort = ValueSort(self.table)
        self.sort.setSourceModel(self.model)
        self.table.setModel(self.sort)
        self._bars = ValueBars(self.model, self.table)
        self.table.setItemDelegate(self._bars)
        self.bars.toggled.connect(self._show_bars)
        header = _Header(Qt.Orientation.Horizontal, self.table)
        self.table.setHorizontalHeader(header)
        header.setSectionsClickable(True)
        header.setSortIndicator(-1, Qt.SortOrder.AscendingOrder)
        header.setSortIndicatorClearable(True)
        header.setMinimumSectionSize(48)
        header.counts.connect(self._open_counts)
        self.table.setSortingEnabled(True)
        self.table.setSelectionBehavior(
            W.QAbstractItemView.SelectionBehavior.SelectRows
        )
        self.table.verticalHeader().hide()
        self.table.verticalHeader().setDefaultSectionSize(
            max(25, self.table.fontMetrics().height() + 9)
        )
        self.table.selectionModel().currentChanged.connect(self._cell)
        self.table.selectionModel().selectionChanged.connect(self._keep_selection)
        layout.addWidget(self.table, 1)

        self.plot_options = W.QWidget()
        options = W.QHBoxLayout(self.plot_options)
        options.setContentsMargins(0, 0, 0, 0)
        self.recording = W.QComboBox()
        self.recording.setAccessibleName("Recording in window order")
        self.recording.setSizeAdjustPolicy(
            W.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon
        )
        self.recording.setMinimumContentsLength(10)
        self.recording.currentIndexChanged.connect(self._change_recording)
        options.addWidget(W.QLabel("Recording"))
        options.addWidget(self.recording, 1)
        self.scale = W.QLabel()
        self.scale.setTextFormat(Qt.TextFormat.PlainText)
        self.scale.setWordWrap(True)
        options.addWidget(self.scale, 3)
        layout.addWidget(self.plot_options)
        self.plot = W.QTableView()
        self.plot.setAccessibleName("Values in window order by ROI")
        self.grid = WindowGrid(self.plot)
        self.plot.setModel(self.grid)
        self.plot.setItemDelegate(WindowPoints(self.plot))
        self.plot.horizontalHeader().setMinimumSectionSize(
            max(112, self.plot.fontMetrics().horizontalAdvance("Outside count") + 20)
        )
        self.plot.horizontalHeader().setSectionResizeMode(
            W.QHeaderView.ResizeMode.Stretch
        )
        self.plot.verticalHeader().setDefaultSectionSize(
            max(72, self.plot.fontMetrics().height() * 4 + 8)
        )
        self.plot.verticalHeader().setMinimumWidth(52)
        self.plot.selectionModel().currentChanged.connect(self._point)
        self.plot.selectionModel().selectionChanged.connect(self._keep_selection)
        layout.addWidget(self.plot, 1)
        for table in (self.table, self.plot):
            table.setSelectionMode(W.QAbstractItemView.SelectionMode.SingleSelection)
            table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
            table.setAlternatingRowColors(True)
            table.setWordWrap(False)
            table.setShowGrid(False)
            table.activated.connect(self._inspect)
        self.detail = W.QPlainTextEdit()
        self.detail.setAccessibleName("Observation details")
        self.detail.setReadOnly(True)
        self.detail.setFrameShape(W.QFrame.Shape.NoFrame)
        self.detail.setFixedHeight(self.detail.fontMetrics().lineSpacing() * 4 + 12)
        layout.addWidget(self.detail)
        self.views.currentChanged.connect(self._switch)
        self._switch()

    def clear(self) -> None:
        """Release the previous results, keeping only the key to find after a save."""
        self._planned = ()
        self._series.clear()
        self.model.display((), None, {})
        self.grid.display((), set(), self._feature, None)
        self.recording.clear()
        self.caption.clear()
        self.detail.clear()
        self.detail.setToolTip("")
        self.show_trace.setEnabled(False)

    def reset(self) -> None:
        """Use the full table on the next project."""
        self._last_key = None
        self.views.setCurrentIndex(0)
        self.bars.setChecked(True)
        self.table.horizontalHeader().setSortIndicator(-1, Qt.SortOrder.AscendingOrder)
        for action in self.choices.values():
            action.setChecked(True)

    def display(
        self,
        rows: Rows,
        feature: Feature,
        field: str | None,
        definitions: dict[Feature, str],
    ) -> None:
        """Start a new scope with all observations and one shared set of units."""
        self._planned = rows
        self._feature = feature
        self.table.horizontalHeader().setSortIndicator(-1, Qt.SortOrder.AscendingOrder)
        self.model.display(rows, field, definitions)
        self.grid.display((), set(), feature, None)
        self.choices[feature].setChecked(True)
        single = all(r.key.recording_id == rows[0].key.recording_id for r in rows)
        self.table.setColumnHidden(0, single)
        header = self.table.horizontalHeader()
        fm = header.fontMetrics()
        if field:
            self.table.setColumnHidden(
                4, all(r.unit(field) == rows[0].unit(field) for r in rows)
            )
        for j, name in enumerate(self.model.headers):
            f = self.model.feature_at(j)
            if f is not None:
                self.table.setColumnHidden(j, not self.choices[f].isChecked())
                header.setSectionResizeMode(j, W.QHeaderView.ResizeMode.Stretch)
            elif not self.table.isColumnHidden(j):
                header.setSectionResizeMode(j, W.QHeaderView.ResizeMode.Interactive)
                width = max(
                    fm.horizontalAdvance(name) + 28, 100 if j in (0, 2, 4) else 66
                )
                self.table.setColumnWidth(j, min(150, width))
        self._populate("")

    def filter_rows(self, title: str, rows: Rows) -> None:
        """Show the exact rows behind a count, keeping the source of that count."""
        self.model.show_rows(rows)
        self._populate(title)

    def _restore(self) -> None:
        self.filter_rows("", self._planned)

    def _populate(self, title: str) -> None:
        rows = self.model.rows
        self._series = window_order(self._planned, rows)
        with QSignalBlocker(self.recording):
            self.recording.clear()
            self.recording.addItems(list(self._series))
        self.recording.setEnabled(len(self._series) > 1)
        count = "1 row" if len(rows) == 1 else f"{len(rows)} rows"
        self.all_rows.setEnabled(bool(title))
        if not title:
            title = (
                next(iter(self._series)) if len(self._series) == 1 else "All recordings"
            )
            self.all_rows.hide()
            field = self.model.field
            if field and self.table.isColumnHidden(4):
                title += f" · {field} {rows[0].unit(field) or '—'}"
        else:
            self.all_rows.show()
        self.caption.setText(f"{title} · {count}")
        # A readout switch changes the observation at the same location.
        # Only a row in the new selection can supply values or open a trace.
        target = self._last_key
        if target is not None:
            target = replace(target, readout=rows[0].key.readout)
        row = next((r for r in rows if r.key == target), rows[0])
        self._select(row)
        self._draw()

    def _toggle(self, feature: Feature, checked: bool) -> None:
        active = [f for f, a in self.choices.items() if a.isChecked()]
        for f, choice in self.choices.items():
            choice.setEnabled(len(active) > 1 or f not in active)
        if not self._planned:
            return
        column = self.model.column(feature)
        if not checked and self.sort.sortColumn() == column:
            self.table.horizontalHeader().setSortIndicator(
                -1, Qt.SortOrder.AscendingOrder
            )
        if not checked and feature == self._feature:
            self.focus_feature.emit(active[0])
        self.table.setColumnHidden(column, not checked)

    def focus(self, feature: Feature) -> None:
        """Inspect another quantity without losing the selected count or row."""
        self._feature = feature
        self.choices[feature].setChecked(True)
        if row := self.current():
            self._select(row)
        self._draw()

    def _open_counts(self, column: int) -> None:
        if feature := self.model.feature_at(column):
            self.show_counts.emit(feature)

    def _show_bars(self, enabled: bool) -> None:
        self._bars.enabled = enabled
        self.table.viewport().update()

    def _switch(self) -> None:
        plotting = self.views.currentIndex() == 1
        self.plot.setVisible(plotting)
        self.plot_options.setVisible(plotting)
        self.table.setVisible(not plotting)
        self.columns.setVisible(not plotting)
        self.bars.setVisible(not plotting)
        if plotting:
            self._draw()
        else:
            self.table.scrollTo(self.table.currentIndex())

    def _draw(self) -> None:
        row = self.current()
        if self.views.currentIndex() != 1 or row is None:
            return
        name = row.key.recording_id
        with QSignalBlocker(self.recording):
            self.recording.setCurrentText(name)
        self.recording.setToolTip(name)
        feature = self._feature
        limits = self.model.limits[feature]
        heading = self.model.headers[self.model.column(feature)]
        bounds = "No values"
        if limits is not None:
            low, high = limits
            bounds = f"{low:.6g} to {high:.6g}" if low != high else f"{low:.6g} only"
        self.scale.setText(f"{heading} · {bounds} · Same scale for every ROI")
        series = self._series[name]
        self.grid.display(series, {r.key for r in self.model.rows}, feature, limits)
        for i, items in enumerate(series):
            if items[0].key.roi_id == row.key.roi_id:
                self.plot.setCurrentIndex(self.grid.index(i, items.index(row)))
                break

    def _change_recording(self) -> None:
        if name := self.recording.currentText():
            self._select(next(r for r in self.model.rows if r.key.recording_id == name))
            self._draw()

    def _point(self, index: QModelIndex) -> None:
        if row := self.grid.observation(index):
            self._select(row)

    def _select(self, row: ResultRow) -> None:
        index = self.model.index(
            self.model.rows.index(row), self.model.column(self._feature)
        )
        self.table.setCurrentIndex(self.sort.mapFromSource(index))
        self._describe(row)

    def _cell(self, index: QModelIndex) -> None:
        if not index.isValid():
            return
        feature = self.model.feature_at(index.column())
        if feature is not None and feature != self._feature:
            self.focus_feature.emit(feature)
        elif row := self.current():
            self._describe(row)

    def _keep_selection(self) -> None:
        # Ctrl-click must not leave a hidden action target.
        for view in (self.table, self.plot):
            index = view.currentIndex()
            if index.isValid() and not view.selectionModel().hasSelection():
                if view is self.table:
                    view.selectRow(index.row())
                else:
                    view.setCurrentIndex(index)

    def current(self) -> ResultRow | None:
        """Resolve the selected observation through the table sort."""
        index = self.sort.mapToSource(self.table.currentIndex())
        return self.model.rows[index.row()] if index.isValid() else None

    def _inspect(self) -> None:
        if row := self.current():
            self.inspect.emit(row.key)

    def _describe(self, row: ResultRow) -> None:
        self._last_key = row.key
        self.show_trace.setEnabled(True)
        self.detail.setPlainText(_details(row, self._feature, self.model.field))
        self.detail.setToolTip(f"Settings ID · {row.settings_id}")
