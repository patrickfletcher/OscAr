"""Coordinate the two read-only tabs and their common saved-result selection."""

from PySide6 import QtWidgets as W
from PySide6.QtCore import QObject, QSignalBlocker, Qt, Signal

from oscarkit import Draft, column_catalog
from oscarkit.settings import ReadoutSettings

from .diagnostics_view import DiagnosticsView
from .feature_sets import (
    CROSSINGS,
    INSPECT,
    RAW,
    REFERENCE_INTERVALS,
    SAMPLES,
    SPECTRUM,
    Feature,
    Heading,
)
from .feature_view import FeatureView
from .preferences import readout_names
from .results_jobs import SavedResults
from .results_model import Rows, Scope


def _headings(settings: ReadoutSettings, rows: Rows) -> dict[Feature, Heading]:
    catalog = column_catalog((settings,), (), project=True, spectra=False)
    fields = {c.name: c for c in catalog["features"]}
    m = next((r.measurement for r in rows if r.measurement), None)
    units = {
        "raw_unit": m.raw_unit if m else "",
        "unit": m.unit if m else "",
        "unit^2": ("1" if m.unit == "1" else f"{m.unit}²") if m else "",
    }
    result = {}
    for feature in Feature:
        column = fields[feature.column]
        unit = units.get(column.unit, column.unit)
        tip = f"{feature.title}\n{column.name}\n{column.definition}"
        if feature in REFERENCE_INTERVALS:
            tip += (
                "\nH1 matches the crossing frequency, H2 twice that frequency. "
                "Counts and plots use the interval in seconds."
            )
        result[feature] = Heading(feature, unit, tip)
    return result


def _support(feature: Feature, minimum: int) -> str:
    if feature in CROSSINGS:
        intervals = "interval" if minimum == 1 else "intervals"
        return f"Minimum {minimum} consecutive {intervals}"
    if feature in RAW:
        return "All observed samples in the window"
    if feature in SAMPLES:
        return "All usable samples before segment selection"
    if feature in REFERENCE_INTERVALS:
        return (
            "Reference crossing intervals · includes intervals without a harmonic match"
        )
    if feature in SPECTRUM:
        return "Reference segment before detector smoothing"
    if feature is Feature.OCCUPANCY:
        return "Time high divided by known high and low time"
    if feature is Feature.FRACTION:
        return "Mean up-to-down fraction of complete plateau cycles"
    return "Complete peak cycles"


class ResultsBrowser(QObject):
    """Use one set of filters and one background request for both questions."""

    review_requested = Signal(str, str)

    def __init__(self, tabs: W.QTabWidget) -> None:
        super().__init__(tabs)
        self.tabs = tabs
        self.worker = SavedResults(self)
        self.worker.progress.connect(self._progress)
        self.worker.ready.connect(self._display)
        self.worker.failed.connect(self._failed)
        self.diagnostics = DiagnosticsView()
        self.features = FeatureView()
        self.diagnostics.inspect.connect(self._filter)
        self.features.focus_feature.connect(self._focus)
        self.features.show_counts.connect(self._counts)
        self._pages: dict[W.QWidget, W.QVBoxLayout] = {}
        self.diagnostics_page = W.QWidget()
        self.features_page = W.QWidget()
        for page, widget, title in (
            (self.features_page, self.features, "Features"),
            (self.diagnostics_page, self.diagnostics, "Diagnostics"),
        ):
            layout = W.QVBoxLayout(page)
            layout.setContentsMargins(6, 6, 6, 4)
            layout.addWidget(widget, 1)
            self._pages[page] = layout
            tabs.addTab(page, title)

        # Move this same header between tabs. There is only one filter state.
        self.header = W.QWidget(self.diagnostics_page)
        self._pages[self.diagnostics_page].insertWidget(0, self.header)
        header = W.QVBoxLayout(self.header)
        header.setContentsMargins(0, 0, 0, 0)
        options = W.QHBoxLayout()
        header.addLayout(options)
        self.readout = W.QComboBox()
        self.feature = W.QComboBox()
        self.feature_label = W.QLabel("Feature")
        for feature in INSPECT:
            self.feature.addItem(feature.title, feature.column)
        self.level = W.QComboBox()
        self.level.addItems(["Top-level ROIs", "Child ROIs"])
        for label, box in (
            ("Readout", self.readout),
            ("Feature", self.feature),
            ("ROI level", self.level),
        ):
            box.setAccessibleName(label)
            box.setSizeAdjustPolicy(
                W.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon
            )
            box.setMinimumContentsLength(6)
            if box is self.feature:
                options.addWidget(self.feature_label)
            elif box is not self.level:
                options.addWidget(W.QLabel(label))
            options.addWidget(box, 2 if box is self.feature else 1)
            box.currentIndexChanged.connect(self._display)
        self.counts = W.QPushButton("Show counts")
        self.counts.clicked.connect(self._inspect_focus)
        options.addWidget(self.counts)
        options.addWidget(self.features.relationship.controls, 4)
        self._selectors()
        self.features.views.currentChanged.connect(self._selectors)
        self.roi_warning = W.QLabel()
        self.roi_warning.setTextFormat(Qt.TextFormat.PlainText)
        self.roi_warning.setWordWrap(True)
        font = self.roi_warning.font()
        font.setBold(True)
        self.roi_warning.setFont(font)
        self.roi_warning.hide()
        review = W.QHBoxLayout()
        review.addWidget(self.roi_warning, 1)
        self.review_target = W.QComboBox()
        self.review_target.setAccessibleName("Pending ROI parent decisions")
        self.review_target.setSizeAdjustPolicy(
            W.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon
        )
        self.review_target.setMinimumContentsLength(18)
        self.review_target.hide()
        review.addWidget(self.review_target, 1)
        self.review_roi = W.QPushButton("Review ROI")
        self.review_roi.setToolTip("Show the pending ROI on Traces")
        self.review_roi.clicked.connect(self._review_roi)
        self.review_roi.hide()
        review.addWidget(self.review_roi)
        header.addLayout(review)
        self.message = W.QLabel()
        self.message.setTextFormat(Qt.TextFormat.PlainText)
        self.message.setWordWrap(True)
        header.addWidget(self.message)
        self._draft: Draft | None = None
        self._field: str | None = None
        self._preview = False
        self._shown: tuple[Scope, Feature, str | None] | None = None
        self._definitions: dict[Feature, Heading] = {}
        self._pending: tuple[tuple[str, str, str], ...] | None = None

    @property
    def active(self) -> bool:
        """Whether the current tab shows project results."""
        return self.tabs.currentWidget() in self._pages

    def set_available(self, available: bool) -> None:
        """Show these tabs only once a project has a saved revision."""
        for page in self._pages:
            self.tabs.setTabVisible(self.tabs.indexOf(page), available)

    def reset(self) -> None:
        """Forget the previous project's rows, selections and background work."""
        self._clear_revision()
        self.features.reset()
        self._draft = None
        self._field = None
        with QSignalBlocker(self.feature):
            self.feature.setCurrentIndex(0)
        for box in (self.diagnostics.first, self.diagnostics.second, self.readout):
            with QSignalBlocker(box):
                box.clear()
        with QSignalBlocker(self.level):
            self.level.setCurrentIndex(0)
        self._notice("")

    def _clear_revision(self, revision: str | None = None) -> None:
        self.worker.reset(revision)
        self._shown = None
        self._pending = None
        self.roi_warning.hide()
        self.review_target.hide()
        self.review_roi.hide()
        self._definitions.clear()
        self.diagnostics.clear()
        self.features.clear()

    def display(self, draft: Draft, field: str | None, *, preview: bool) -> None:
        """Respond to a revision or tab change without disturbing trace navigation."""
        if not draft.base_revision:
            return
        if self._draft is None or self._draft.base_revision != draft.base_revision:
            self._clear_revision(draft.base_revision)
            names = readout_names(draft.readouts)
            with QSignalBlocker(self.readout):
                previous = self.readout.currentData()
                self.readout.clear()
                for key, name in names.items():
                    self.readout.addItem(name, key)
                self.readout.setCurrentIndex(max(0, self.readout.findData(previous)))
            children = any(
                roi.parent_id is not None for r in draft.recordings for roi in r.rois
            )
            with QSignalBlocker(self.level):
                self.level.setVisible(children)
                if not children:
                    self.level.setCurrentIndex(0)
        self._draft = draft
        self._field = field if field in draft.metadata_fields else None
        self._preview = preview
        if self.active:
            page = self.tabs.currentWidget()
            if self.header.parentWidget() is not page:
                self._pages[page].insertWidget(0, self.header)
                self.header.show()
            self._selectors()
            self._display()

    def _selectors(self) -> None:
        values = self.tabs.currentWidget() is self.features_page
        comparing = values and self.features.comparing
        self.feature_label.setText("Inspect" if values else "Feature")
        self.feature_label.setVisible(not comparing)
        self.feature.setVisible(not comparing)
        self.counts.setVisible(values and not comparing)
        self.features.relationship.controls.setVisible(comparing)

    def _notice(self, text: str) -> None:
        self.message.setText(text)
        self.message.setToolTip("")
        self.feature.setToolTip("")
        self.counts.setEnabled(False)
        self.features.relationship.controls.setEnabled(False)
        self.features.hide()
        self.diagnostics.hide()
        self.header.setSizePolicy(
            W.QSizePolicy.Policy.Preferred, W.QSizePolicy.Policy.Expanding
        )

    def _progress(self, count: int) -> None:
        if self.active and self._draft and not self._draft.dirty and not self._preview:
            self._notice(f"Measuring saved observations… {count} processed.")

    def _failed(self, text: str) -> None:
        if self.active and self._draft and not self._draft.dirty and not self._preview:
            self._notice(
                f"Results could not be loaded. {text} Reopen the tab to retry."
            )

    def _review_roi(self) -> None:
        if self._pending and self.review_target.currentIndex() >= 0:
            name, key, _ = self._pending[self.review_target.currentIndex()]
            self.review_requested.emit(name, key)

    def _show_review(self, draft: Draft) -> None:
        # Include recordings the researcher has not visited in Traces.
        if self._pending is None:
            self._pending = tuple(
                (entry.recording.recording_id, key, reason)
                for entry in draft.recordings
                for key, reason in entry.pending_roi_parents.items()
            )
            self.review_target.clear()
            for i, (name, key, reason) in enumerate(self._pending):
                self.review_target.addItem(f"{key} · {name}")
                self.review_target.setItemData(i, reason, Qt.ItemDataRole.ToolTipRole)
        if self._pending:
            name, key, reason = self._pending[0]
            n = len(self._pending)
            subject = f"{key} in {name}" if n == 1 else f"{n} ROIs"
            self.roi_warning.setText(
                f"{subject} omitted from features and counts pending parent review."
            )
            self.roi_warning.setToolTip(
                reason if n == 1 else "Choose an ROI to review from the list."
            )
            self.roi_warning.show()
            self.review_target.setVisible(n > 1)
            self.review_roi.show()

    def _display(self) -> None:
        draft = self._draft
        if draft is None or not self.active:
            return
        self.roi_warning.hide()
        self.review_target.hide()
        self.review_roi.hide()
        scope = Scope(
            readout=self.readout.currentData(), children=self.level.currentIndex() == 1
        )
        # Invalidate the count even if the user switches back before the
        # other readout finishes loading. A feature change keeps the rows.
        if self._shown and (self._shown[0] != scope or self._shown[2] != self._field):
            self._shown = None
        if draft.dirty:
            self._notice(
                "Unsaved changes · Save the project or undo the edits to see results."
            )
            return
        if self._preview:
            self._notice(
                "Settings preview · Cancel the preview or apply and save it "
                "to see results."
            )
            return
        self._show_review(draft)
        feature = INSPECT[self.feature.currentIndex()]
        rows = self.worker.request(draft, scope)
        if rows is None:
            self._notice("Measuring saved observations…")
            return
        if not rows:
            self._notice("No planned observations for this selection.")
            return
        choice = (scope, feature, self._field)
        settings = draft.settings_for(scope.readout)
        if choice != self._shown:
            same_rows = self._shown is not None
            self._shown = choice
            self.diagnostics.display(rows, feature, self._field)
            if same_rows:
                self.features.focus(feature)
            else:
                self._definitions = _headings(settings, rows)
                self.features.display(rows, feature, self._field, self._definitions)
        self.feature.setToolTip(self._definitions[feature].tooltip)
        self.counts.setEnabled(True)
        self.features.relationship.controls.setEnabled(True)
        self.counts.setToolTip(f"Check availability and support for {feature.label}")
        message = (
            f"Saved revision {str(draft.base_revision)[:10]} · "
            f"{len(rows)} planned observation{'s' if len(rows) != 1 else ''}"
        )
        if self.tabs.currentWidget() is self.features_page:
            minimum = settings.support.minimum_intervals
            message += f" · — Unavailable · * Below minimum run of {minimum}"
        else:
            message += " · " + _support(feature, settings.support.minimum_intervals)
        self.message.setText(message)
        self.message.setToolTip(f"Settings ID · {rows[0].settings_id}")
        self.header.setSizePolicy(
            W.QSizePolicy.Policy.Preferred, W.QSizePolicy.Policy.Preferred
        )
        self.diagnostics.show()
        self.features.show()

    def _filter(self, title: str, rows: Rows) -> None:
        if self._shown is not None:
            self.features.filter_rows(f"{self._shown[1].label} · {title}", rows)
            self.tabs.setCurrentWidget(self.features_page)

    def _focus(self, feature: Feature) -> None:
        self.feature.setCurrentIndex(INSPECT.index(feature))

    def _counts(self, feature: Feature) -> None:
        self._focus(feature)
        self._inspect_focus()

    def _inspect_focus(self) -> None:
        self.tabs.setCurrentWidget(self.diagnostics_page)
