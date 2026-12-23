"""Coordinate the two read-only tabs and their common saved-result selection."""

from PySide6 import QtWidgets as W
from PySide6.QtCore import QObject, QSignalBlocker, Qt

from oscarkit import Draft, column_catalog, resolve_roi_bounds

from .diagnostics_view import DiagnosticsView
from .feature_table import LABELS
from .feature_view import FeatureView
from .preferences import readout_names
from .results_jobs import SavedResults
from .results_model import Detector, Feature, Rows, SampleFeature, Scope
from .roi_review import size_warning

_FEATURES: tuple[tuple[Feature, str, str], ...] = (
    (
        Detector.PEAK,
        "Peak · mean crossing interval",
        "peak_crossing_to_crossing_mean_s",
    ),
    (
        Detector.PLATEAU,
        "Plateau · mean crossing interval",
        "plateau_crossing_to_crossing_mean_s",
    ),
    (SampleFeature.RAW_MEAN, "Raw mean", SampleFeature.RAW_MEAN.value),
    (SampleFeature.SPREAD, "Corrected spread · P95 - P5", SampleFeature.SPREAD.value),
)


class ResultsBrowser(QObject):
    """Use one set of filters and one background request for both questions."""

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
        for _, title, column in _FEATURES:
            self.feature.addItem(title, column)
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
        self.roi_warning = W.QLabel()
        self.roi_warning.setTextFormat(Qt.TextFormat.PlainText)
        self.roi_warning.setWordWrap(True)
        self.roi_warning.hide()
        header.addWidget(self.roi_warning)
        self.message = W.QLabel()
        self.message.setTextFormat(Qt.TextFormat.PlainText)
        self.message.setWordWrap(True)
        header.addWidget(self.message)
        self._draft: Draft | None = None
        self._field: str | None = None
        self._preview = False
        self._shown: tuple[Scope, Feature, str | None] | None = None
        self._definitions: dict[Feature, str] = {}
        self._size_checks: tuple[str, ...] | None = None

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
        self._size_checks = None
        self.roi_warning.hide()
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
            values = page is self.features_page
            self.feature_label.setText("Inspect" if values else "Feature")
            self.counts.setVisible(values)
            self._display()

    def _notice(self, text: str) -> None:
        self.message.setText(text)
        self.message.setToolTip("")
        self.feature.setToolTip("")
        self.counts.setEnabled(False)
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

    def _display(self) -> None:
        draft = self._draft
        if draft is None or not self.active:
            return
        self.roi_warning.setVisible(False)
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
        scope = Scope(
            readout=self.readout.currentData(), children=self.level.currentIndex() == 1
        )
        # Review all recordings once per saved revision, including recordings
        # the researcher has not yet visited in Traces.
        if self._size_checks is None:
            self._size_checks = tuple(
                f"{entry.recording.recording_id} · {warning}"
                for entry in draft.recordings
                if (
                    warning := size_warning(
                        entry.rois, resolve_roi_bounds(entry.recording)
                    )
                )
            )
        if self._size_checks and not scope.children:
            n = len(self._size_checks)
            self.roi_warning.setText(
                f"Top-level ROI sizes vary in {n} recording{'s' if n != 1 else ''}. "
                "Check for subregions in Traces → ROI parent…"
            )
            self.roi_warning.setToolTip("\n".join(self._size_checks))
            self.roi_warning.show()
        feature = _FEATURES[self.feature.currentIndex()][0]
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
            previous = self._shown
            self._shown = choice
            self.diagnostics.display(rows, feature, self._field)
            if previous and previous[0] == scope and previous[2] == self._field:
                self.features.focus(feature)
            else:
                columns = column_catalog(
                    (settings,), draft.metadata_fields, project=True, spectra=False
                )
                definitions = {c.name: c.definition for c in columns["features"]}
                self._definitions = {
                    f: f"{name}\n{definitions[name]}" for f, _, name in _FEATURES
                }
                self.features.display(rows, feature, self._field, self._definitions)
        self.feature.setToolTip(self._definitions[feature])
        self.counts.setEnabled(True)
        self.counts.setToolTip(f"Check availability and support for {LABELS[feature]}")
        message = (
            f"Saved revision {str(draft.base_revision)[:10]} · "
            f"{len(rows)} planned observation{'s' if len(rows) != 1 else ''}"
        )
        if self.tabs.currentWidget() is self.features_page:
            minimum = settings.support.minimum_intervals
            message += f" · — Unavailable · * Below minimum run of {minimum}"
        elif isinstance(feature, Detector):
            minimum = settings.support.minimum_intervals
            intervals = "interval" if minimum == 1 else "intervals"
            message += f" · Minimum {minimum} consecutive {intervals}"
        elif feature is SampleFeature.RAW_MEAN:
            message += " · All observed samples in the window"
        else:
            message += " · All usable samples before segment selection"
        self.message.setText(message)
        self.message.setToolTip(f"Settings ID · {rows[0].settings_id}")
        self.header.setSizePolicy(
            W.QSizePolicy.Policy.Preferred, W.QSizePolicy.Policy.Preferred
        )
        self.diagnostics.show()
        self.features.show()

    def _filter(self, title: str, rows: Rows) -> None:
        if self._shown is not None:
            self.features.filter_rows(f"{LABELS[self._shown[1]]} · {title}", rows)
            self.tabs.setCurrentWidget(self.features_page)

    def _focus(self, feature: Feature) -> None:
        self.feature.setCurrentIndex(
            next(i for i, (f, _, _) in enumerate(_FEATURES) if f == feature)
        )

    def _counts(self, feature: Feature) -> None:
        self._focus(feature)
        self._inspect_focus()

    def _inspect_focus(self) -> None:
        self.tabs.setCurrentWidget(self.diagnostics_page)
