"""Show the saved values together and sort on the original numbers."""

from typing import override

from PySide6 import QtWidgets as W
from PySide6.QtCore import (
    QAbstractTableModel,
    QModelIndex,
    QPersistentModelIndex,
    QRectF,
    QSortFilterProxyModel,
    Qt,
)
from PySide6.QtGui import QPainter

from .cohort import condition_label
from .feature_sets import REFERENCE_INTERVALS, Feature, Heading
from .inclusion import exclusion_text
from .results_model import Outcome, ResultRow, Rows

type Index = QModelIndex | QPersistentModelIndex
DISPLAY = Qt.ItemDataRole.DisplayRole
_SORT = Qt.ItemDataRole.UserRole
_ROOT = QModelIndex()

FEATURES = tuple(Feature)


def explanation(row: ResultRow, feature: Feature) -> str:
    """Explain the selected cell, including a mean below the run minimum."""
    if row.scopes:
        return exclusion_text(row.scopes)
    if row.measurement is None:
        return f"{Outcome.FAILED} · {row.failure}"
    value, reason = row.measurement.reading(feature)
    if value is None:
        return f"{Outcome.UNAVAILABLE} · {reason}"
    interval = row.interval(feature)
    if interval is None or interval.enough is None:
        return Outcome.AVAILABLE
    return "Meets minimum" if interval.enough else "Below minimum"


def value_text(row: ResultRow, feature: Feature, *, harmonic: bool = True) -> str:
    """Keep measured zeros distinct from all three ways a value can be absent."""
    value = row.value(feature)
    if value is None:
        outcome = row.outcome(feature)
        return "—" if outcome == Outcome.UNAVAILABLE else outcome.value
    if harmonic and row.measurement and feature in REFERENCE_INTERVALS:
        agreement = row.measurement.reference.agreement(feature)
        if agreement.matched_harmonic is not None:
            return f"{value:.6g} · H{agreement.matched_harmonic}"
        if agreement.agrees is False:
            return f"{value:.6g} · No match"
    if (
        row.measurement
        and feature is Feature.PERIOD
        and row.measurement.reference.peak.near_edge
    ):
        return f"{value:.6g} · Edge"
    interval = row.interval(feature)
    mark = " *" if interval and interval.enough is False else ""
    return f"{value:.6g}{mark}"


class FeatureTable(QAbstractTableModel):
    """Keep the planned denominators independent of a diagnostic filter."""

    def __init__(self, parent: W.QWidget) -> None:
        super().__init__(parent)
        self.rows: Rows = ()
        self.field: str | None = None
        self.headers: tuple[str, ...] = ()
        self.definitions: dict[Feature, Heading] = {}
        self.counts: dict[Feature, int] = {}
        self.limits: dict[Feature, tuple[float, float] | None] = {}
        self.planned = 0
        self._windows: dict[tuple[str, str], int] = {}

    def display(
        self, rows: Rows, field: str | None, definitions: dict[Feature, Heading]
    ) -> None:
        """Resolve units and window positions before applying any row filter."""
        self.beginResetModel()
        self.rows = rows
        self.field = field
        self.definitions = definitions
        self.planned = len(rows)
        for feature in FEATURES:
            values = [v for row in rows if (v := row.value(feature)) is not None]
            self.counts[feature] = len(values)
            self.limits[feature] = (min(values), max(values)) if values else None
        self._windows = {}
        for row in rows:
            key = row.key
            self._windows.setdefault(
                (key.recording_id, key.window_id), len(self._windows)
            )
        self.headers = (
            "Recording",
            "Window",
            "Condition",
            "ROI",
            *((f"ID · {field}",) if field else ()),
            *(definitions[f].name if definitions else f.label for f in FEATURES),
        )
        self.endResetModel()

    def show_rows(self, rows: Rows) -> None:
        """Narrow the table without changing columns or counts."""
        self.beginResetModel()
        self.rows = rows
        self.endResetModel()

    def plot_limits(self, *features: Feature) -> tuple[float, float] | None:
        """Keep the full scale across filters without magnifying roundoff."""
        limits = [v for f in features if (v := self.limits[f]) is not None]
        if not limits:
            return None
        low, high = min(v[0] for v in limits), max(v[1] for v in limits)
        if low != high and f"{low:.6g}" == f"{high:.6g}":
            margin = abs(low) * 1e-3
            return low - margin, high + margin
        return low, high

    def column(self, feature: Feature) -> int:
        """Locate a value column even with a biological unit selected."""
        return len(self.headers) - len(FEATURES) + FEATURES.index(feature)

    def feature_at(self, section: int) -> Feature | None:
        """Return the quantity selected in a value column."""
        position = section - (len(self.headers) - len(FEATURES))
        return FEATURES[position] if 0 <= position < len(FEATURES) else None

    @override
    def rowCount(self, parent: Index = _ROOT) -> int:
        return 0 if parent.isValid() else len(self.rows)

    @override
    def columnCount(self, parent: Index = _ROOT) -> int:
        return 0 if parent.isValid() else len(self.headers)

    @override
    def headerData(
        self, section: int, orientation: Qt.Orientation, role: int = DISPLAY
    ) -> object:
        if orientation != Qt.Orientation.Horizontal or not 0 <= section < len(
            self.headers
        ):
            return None
        name = self.headers[section]
        feature = self.feature_at(section)
        if role == DISPLAY:
            if feature is not None:
                return f"{name}\n{self.counts[feature]}/{self.planned} available"
            return name
        if role == Qt.ItemDataRole.ToolTipRole:
            if feature is not None:
                return (
                    f"{self.definitions[feature].tooltip}\n"
                    "Select the name to sort or the count to open Diagnostics. "
                    "Counts use all planned observations."
                )
            return name
        return None

    @override
    def data(self, index: Index, role: int = DISPLAY) -> object:
        if not index.isValid():
            return None
        j = index.column()
        feature = self.feature_at(j)
        if role == Qt.ItemDataRole.TextAlignmentRole and feature is not None:
            return Qt.AlignmentFlag.AlignCenter
        if role not in (DISPLAY, _SORT, Qt.ItemDataRole.ToolTipRole):
            return None
        row = self.rows[index.row()]
        key = row.key
        if feature is not None:
            if role == _SORT:
                return row.value(feature)
            if role == Qt.ItemDataRole.ToolTipRole:
                return f"{self.headers[j]} · {explanation(row, feature)}"
            return value_text(row, feature)
        if role == _SORT and j == 1:
            return self._windows[key.recording_id, key.window_id]
        if j == 4:
            return str(row.unit(self.field) or "—")
        return (
            key.recording_id,
            key.window_id,
            condition_label(row.condition),
            key.roi_id,
        )[j]


class ValueSort(QSortFilterProxyModel):
    """Leave missing values at the bottom in either direction."""

    @override
    def lessThan(self, left: Index, right: Index) -> bool:
        a, b = left.data(_SORT), right.data(_SORT)
        if a is None or b is None:
            if self.sortOrder() == Qt.SortOrder.AscendingOrder:
                return a is not None and b is None
            return a is None and b is not None
        return bool(a < b)


class ValueBars(W.QStyledItemDelegate):
    """Draw a bar from zero on each column's scale, including negative values."""

    def __init__(self, model: FeatureTable, table: W.QTableView) -> None:
        super().__init__(table)
        self.model = model
        self.enabled = True

    @override
    def paint(
        self, painter: QPainter, option: W.QStyleOptionViewItem, index: Index
    ) -> None:
        feature = self.model.feature_at(index.column())
        if self.enabled and feature is not None:
            value = index.data(_SORT)
            bounds = self.model.limits[feature]
            if bounds and value is not None and value != 0:
                low, high = min(0.0, bounds[0]), max(0.0, bounds[1])
                rect = QRectF(option.rect).adjusted(6, 5, -6, -5)
                scale = rect.width() / (high - low)
                rect.setLeft(rect.left() + (min(value, 0) - low) * scale)
                rect.setWidth(abs(value) * scale)
                color = option.palette.highlight().color()
                color.setAlpha(38)
                painter.fillRect(rect, color)
        super().paint(painter, option, index)
