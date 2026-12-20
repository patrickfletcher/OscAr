"""Select a span on the recording clock without moving window boundaries."""

from dataclasses import replace
from typing import Any, override

import numpy as np
import pyqtgraph as pg  # type: ignore[import-untyped]
from numpy.typing import NDArray
from PySide6 import QtWidgets as W
from PySide6.QtCore import Qt
from PySide6.QtGui import QColor

from oscarkit import AfterGap, Draft, ExcludedTimeSpan
from oscarkit.model import window_slice

from .dialogs import dialog_buttons
from .model import InspectorModel
from .plots import display_trace, panel
from .preferences import TIME_UNITS, time_text
from .style import PlotStyle, pen

type Rule = ExcludedTimeSpan | AfterGap


def _plain() -> W.QLabel:
    label = W.QLabel()
    label.setTextFormat(Qt.TextFormat.PlainText)
    label.setWordWrap(True)
    return label


class SampleExclusionsDialog(W.QDialog):
    """Apply one addition, revision or removal to the recording's rules."""

    def __init__(
        self, parent: W.QWidget, model: InspectorModel, style: PlotStyle
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle("Sample exclusions")
        self.resize(770, 490)
        self.draft = model.draft
        self.rules = self.draft.current.sample_exclusions
        self.unit = model.time_unit
        self.roi = model.selection.roi_id
        self.clock = self.draft.recording.timebase.time_s
        self.selected_window = model.window
        self._updating = True
        self._edited = False
        self._present = False
        self.changed: Draft | None = None

        layout = W.QVBoxLayout(self)
        self.choice = W.QComboBox()
        self.choice.addItem("New exclusion")
        for rule in self.rules:
            scope = "All ROIs" if rule.roi_id is None else f"ROI {rule.roi_id}"
            self.choice.addItem(
                f"{rule.readout} · {scope} · {self._description(rule)} · {rule.reason}"
            )
        self.choice.setSizeAdjustPolicy(
            W.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon
        )
        layout.addWidget(self.choice)
        row = W.QHBoxLayout()
        self.readout = W.QComboBox()
        for key, name in model.readout_names.items():
            self.readout.addItem(name, key)
        self.target = _plain()
        self.all_rois = W.QCheckBox("All ROIs")
        row.addWidget(self.readout)
        row.addWidget(self.target, 1)
        row.addWidget(self.all_rois)
        layout.addLayout(row)

        self._color = style.foreground
        self.plot = panel(style)
        self.plot.getAxis("bottom").setScale(1 / TIME_UNITS[self.unit])
        self.plot.setLabel(
            "bottom", f"Source time ({self.unit})", color=style.foreground
        )
        self.plot.setMouseEnabled(x=True, y=False)
        self.trace = self.plot.plot(pen=style.raw(0), connect="finite")
        self.points = self.plot.plot(
            pen=None, symbol="x", symbolPen=pen(style.excluded, 2), symbolSize=10
        )
        fill = QColor(style.excluded)
        fill.setAlpha(38)
        self.region = pg.LinearRegionItem(
            bounds=(self.clock[0], self.clock[-1]),
            brush=fill,
            pen=pen(style.excluded, 2),
            swapMode="sort",
        )
        self.plot.addItem(self.region, ignoreBounds=True)
        layout.addWidget(self.plot, 1)
        row = W.QHBoxLayout()
        self.hint = _plain()
        row.addWidget(self.hint, 1)
        for title, fit in (
            ("Fit window", self._fit_window),
            ("Fit all", self._fit_all),
        ):
            button = W.QPushButton(title)
            button.setAutoDefault(False)
            button.clicked.connect(fit)
            row.addWidget(button)
        layout.addLayout(row)
        self.edges = W.QWidget()
        row = W.QHBoxLayout(self.edges)
        row.setContentsMargins(0, 0, 0, 0)
        self.first, self.last = W.QSpinBox(), W.QSpinBox()
        for label, spin in (("First sample", self.first), ("Last sample", self.last)):
            row.addWidget(W.QLabel(label))
            spin.setRange(0, len(self.clock) - 1)
            spin.setKeyboardTracking(False)
            spin.setAccessibleName(label)
            row.addWidget(spin)
        row.addStretch()
        layout.addWidget(self.edges)
        self.summary = _plain()
        self.overlap = _plain()
        layout.addWidget(self.summary)
        layout.addWidget(self.overlap)
        self.reason = W.QLineEdit()
        self.reason.setPlaceholderText("Reason for excluding samples (required)")
        self.reason.setAccessibleName("Exclusion reason")
        layout.addWidget(self.reason)
        buttons = dialog_buttons(self)
        self.ok = buttons.button(W.QDialogButtonBox.StandardButton.Ok)
        self.remove = buttons.addButton(
            "Remove exclusion", W.QDialogButtonBox.ButtonRole.ActionRole
        )
        self.remove.setAutoDefault(False)
        self.remove.clicked.connect(self._remove)
        layout.addWidget(buttons)
        self.choice.currentIndexChanged.connect(self._load)
        self.readout.currentIndexChanged.connect(self._draw)
        self.all_rois.toggled.connect(self._draw)
        self.reason.textChanged.connect(self._validate)
        self.first.valueChanged.connect(self._spin)
        self.last.valueChanged.connect(self._spin)
        self.region.sigRegionChangeFinished.connect(self._snap)
        self.plot.scene().sigMouseClicked.connect(self._click)
        self._load()

    def _description(self, rule: Rule) -> str:
        if isinstance(rule, AfterGap):
            return (
                f"{rule.n_samples} after each gap longer than "
                f"{rule.gap_intervals:g} sampling intervals"
            )
        start = time_text(rule.start_s, self.unit)
        return f"{start} to {time_text(rule.end_s, self.unit)}"

    @property
    def original(self) -> Rule | None:
        """Return the rule chosen for editing, or None for a new span."""
        i = self.choice.currentIndex() - 1
        return self.rules[i] if i >= 0 else None

    def _load(self) -> None:
        self._updating = True
        self._edited = False
        rule = self.original
        gap = isinstance(rule, AfterGap)
        self.edges.setVisible(not gap)
        self.region.setVisible(not gap)
        self.readout.setEnabled(rule is None)
        self.all_rois.setEnabled(rule is None)
        self.all_rois.setChecked(rule is not None and rule.roi_id is None)
        self.remove.setVisible(rule is not None)
        self.ok.setText("Update exclusion" if rule else "Exclude samples")
        self.reason.setText(rule.reason if rule else "")
        if rule:
            self.readout.setCurrentIndex(self.readout.findData(rule.readout))
        self._roi = rule.roi_id if rule and rule.roi_id is not None else self.roi
        self.hint.setText(
            "This rule applies to every matching gap in the recording."
            if isinstance(rule, AfterGap)
            else "Click a sample, then drag either edge. Sample numbers start at 0."
        )
        if isinstance(rule, ExcludedTimeSpan):
            # Keep exact between-sample boundaries until the user moves them.
            first = int(self.clock.searchsorted(rule.start_s))
            last = int(self.clock.searchsorted(rule.end_s, side="right")) - 1
            if first > last:
                first = last = self._nearest(rule.start_s)
            self._set_indices(first, last)
            self.region.setRegion((rule.start_s, rule.end_s))
            self._fit_all()
        else:
            centre = self._nearest(
                (self.selected_window.start_s + self.selected_window.end_s) / 2
            )
            self._set_indices(centre, centre)
            if gap:
                self._fit_all()
            else:
                self._fit_window()
        self._updating = False
        self._draw()

    def _fit_window(self) -> None:
        self.plot.setXRange(
            self.selected_window.start_s, self.selected_window.end_s, padding=0.02
        )

    def _fit_all(self) -> None:
        self.plot.setXRange(self.clock[0], self.clock[-1], padding=0.02)

    def _draw(self) -> None:
        if self._updating:
            return
        rec = self.draft.recording
        key = self.readout.currentData()
        spec = next(s for s in self.draft.readouts if s.key == key)
        columns = {c.roi_id: c for c in rec.columns if c.channel == spec.expr.channel}
        col = columns.get(self._roi)
        # Only a recording-wide rule can use a different ROI for its preview.
        if col is None and self.all_rois.isChecked():
            col = next(iter(columns.values()), None)
        self._present = col is not None
        self.plot.setLabel("left", f"Raw ({spec.unit})", color=self._color)
        if col is None:
            self.trace.clear()
            self.target.setText(f"No {key} channel for ROI {self._roi}")
            self._values: NDArray[np.float64] = np.full_like(self.clock, np.nan)
        else:
            self.target.setText(f"{rec.recording_id} · Showing ROI {col.roi_id}")
            self._values = col.values
            gap = self.draft.settings_for(key).sampling.max_gap_intervals
            self.trace.setData(
                *display_trace(
                    self.clock,
                    col.values,
                    min(1.5, gap) * rec.timebase.sampling_interval_s,
                )
            )
        self._preview()

    def _nearest(self, t: float) -> int:
        i = int(self.clock.searchsorted(t))
        if i == len(self.clock) or (i and t - self.clock[i - 1] < self.clock[i] - t):
            return i - 1
        return i

    def _set_indices(self, first: int, last: int) -> None:
        was_updating, self._updating = self._updating, True
        self.first.setValue(first)
        self.last.setValue(last)
        self.region.setRegion((self.clock[first], self.clock[last]))
        self._updating = was_updating
        if not self._updating:
            self._edited = True
            self._preview()

    def _snap(self) -> None:
        if not self._updating:
            start, end = self.region.getRegion()
            self._set_indices(self._nearest(start), self._nearest(end))

    def _click(self, event: Any) -> None:
        if (
            event.button() != Qt.MouseButton.LeftButton
            or event.isAccepted()
            or isinstance(self.original, AfterGap)
        ):
            return
        box = self.plot.getViewBox()
        if box.sceneBoundingRect().contains(event.scenePos()):
            i = self._nearest(box.mapSceneToView(event.scenePos()).x())
            self._set_indices(i, i)

    def _spin(self) -> None:
        if self._updating:
            return
        first, last = self.first.value(), self.last.value()
        if first > last:
            first = last = first if self.sender() is self.first else last
        self._set_indices(first, last)

    def _rule(self) -> Rule:
        reason = self.reason.text().strip()
        rule = self.original
        if rule is not None and not self._edited:
            return replace(rule, reason=reason)
        return ExcludedTimeSpan(
            readout=self.readout.currentData(),
            roi_id=None if self.all_rois.isChecked() else self._roi,
            start_s=self.clock[self.first.value()],
            end_s=self.clock[self.last.value()],
            reason=reason,
        )

    def _rule_mask(self, rule: Rule) -> NDArray[np.bool_]:
        entry = replace(self.draft.current, sample_exclusions=(rule,))
        return entry.sample_mask(rule.readout, rule.roi_id or self._roi)

    def _preview(self) -> None:
        if self._updating:
            return
        rule = self._rule()
        mask = self._rule_mask(rule)
        visible = mask & np.isfinite(self._values)
        self.points.setData(self.clock[visible], self._values[visible])
        windows = [
            w.window_id
            for w in self.draft.windows
            if mask[window_slice(self.clock, w.start_s, w.end_s)].any()
        ]
        scope = "All ROIs" if rule.roi_id is None else f"ROI {rule.roi_id}"
        count = int(mask.sum())
        self.summary.setText(
            f"{scope} · {self._description(rule)}"
            f" · {count} sample{'s' if count != 1 else ''}"
            f" · Windows {', '.join(windows) or 'none'}"
        )
        # A second rule can keep samples excluded after this one is removed.
        original = self.original
        affected = mask if original is None else mask | self._rule_mask(original)
        others = []
        for i, other in enumerate(self.rules):
            if (
                i != self.choice.currentIndex() - 1
                and other.readout == rule.readout
                and (rule.roi_id is None or other.roi_id in (None, rule.roi_id))
                and np.any(affected & self._rule_mask(other))
            ):
                where = "All ROIs" if other.roi_id is None else f"ROI {other.roi_id}"
                others.append(f"{where} · {other.reason}")
        self.overlap.setText(
            "Still excluded where rules overlap — " + " / ".join(others)
        )
        self.overlap.setVisible(bool(others))
        self._validate()

    def _validate(self) -> None:
        self.ok.setEnabled(
            self._present
            and bool(self.reason.text().strip())
            and self._rule() != self.original
        )

    def _remove(self) -> None:
        i = self.choice.currentIndex() - 1
        if i >= 0:
            self.changed = self.draft.set_sample_exclusions(
                self.rules[:i] + self.rules[i + 1 :]
            )
            super().accept()

    @override
    def accept(self) -> None:
        """Leave other rules in their original order for undo and saved projects."""
        if self.ok.isEnabled():
            rules = list(self.rules)
            i = self.choice.currentIndex() - 1
            if i == -1:
                rules.append(self._rule())
            else:
                rules[i] = self._rule()
            self.changed = self.draft.set_sample_exclusions(tuple(rules))
            super().accept()
