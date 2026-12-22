"""Edit one project settings file using the library's field catalog."""

from collections.abc import Callable
from dataclasses import MISSING, fields, replace
from typing import Any

from PySide6 import QtWidgets as W
from PySide6.QtCore import QSignalBlocker, Qt, QTimer, Signal

from oscarkit import Draft
from oscarkit.settings import (
    SETTING_FIELDS,
    AnchoredButterworthFit,
    FrequencyBand,
    PolynomialFit,
    ProjectSettings,
    SectionNote,
    check_settings,
)

from .preferences import TIME_UNITS, frequency_scale, readout_names

type Control = W.QLineEdit | W.QComboBox | W.QCheckBox | W.QLabel


def _numbers(values: tuple[float, ...]) -> str:
    return ", ".join(str(x) for x in values)


def _display(value: Any, factor: float) -> str:
    if value is None or value is MISSING:
        return ""
    if isinstance(value, tuple):
        return _numbers(value)
    if isinstance(value, (int, float)) and factor != 1:
        return str(value * factor)
    return str(value)


class _Bands(W.QWidget):
    """Edit each fixed band by its name and two frequency limits."""

    changed = Signal()

    def __init__(
        self, bands: tuple[FrequencyBand, ...], factor: float, unit: str
    ) -> None:
        super().__init__()
        self.factor = factor
        layout = W.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        self.table = W.QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(
            [
                SETTING_FIELDS[f"spectrum.bands.{f.name}"].label.removesuffix(
                    " band edge"
                )
                + (f" ({unit})" if f.name != "name" else "")
                for f in fields(FrequencyBand)
            ]
        )
        self.table.horizontalHeader().setSectionResizeMode(
            W.QHeaderView.ResizeMode.Stretch
        )
        self.table.setMaximumHeight(132)
        self.table.setSelectionBehavior(
            W.QAbstractItemView.SelectionBehavior.SelectRows
        )
        self.table.setSelectionMode(W.QAbstractItemView.SelectionMode.SingleSelection)
        self.table.setEditTriggers(
            W.QAbstractItemView.EditTrigger.DoubleClicked
            | W.QAbstractItemView.EditTrigger.EditKeyPressed
            | W.QAbstractItemView.EditTrigger.AnyKeyPressed
        )
        layout.addWidget(self.table)
        row = W.QHBoxLayout()
        layout.addLayout(row)
        for label, callback in (
            ("Add band", self._add),
            ("Remove selected band", self._remove),
        ):
            button = W.QPushButton(label)
            button.setAutoDefault(False)
            button.clicked.connect(callback)
            row.addWidget(button)
        for band in bands:
            self._add_row(band)
        self.table.itemChanged.connect(lambda: self.changed.emit())

    def _add_row(self, band: FrequencyBand | None) -> None:
        i = self.table.rowCount()
        self.table.insertRow(i)
        for j, f in enumerate(fields(FrequencyBand)):
            value = getattr(band, f.name) if band else None
            cell = W.QTableWidgetItem(_display(value, self.factor))
            cell.setData(Qt.ItemDataRole.UserRole, value)
            self.table.setItem(i, j, cell)

    def _add(self) -> None:
        self.table.blockSignals(True)
        self._add_row(None)
        self.table.blockSignals(False)
        self.changed.emit()
        self.table.setCurrentCell(self.table.rowCount() - 1, 0)

    def _remove(self) -> None:
        if self.table.currentRow() >= 0:
            self.table.removeRow(self.table.currentRow())
            self.changed.emit()

    def value(self) -> tuple[FrequencyBand, ...]:
        """Keep exact frequency limits for every unedited cell."""

        def item(i: int, j: int) -> W.QTableWidgetItem:
            cell = self.table.item(i, j)
            assert cell is not None  # _add_row populates even blank cells.
            return cell

        def edge(i: int, j: int) -> float:
            cell = item(i, j)
            original = cell.data(Qt.ItemDataRole.UserRole)
            if original is not None and cell.text() == _display(original, self.factor):
                return float(original)
            return float(cell.text()) / self.factor

        return tuple(
            FrequencyBand(
                name=item(i, 0).text().strip(),
                low_hz=edge(i, 1),
                high_hz=edge(i, 2),
            )
            for i in range(self.table.rowCount())
        )


class _Section(W.QGroupBox):
    """Generate one set of inputs for a shared or readout section."""

    changed = Signal()

    def __init__(self, name: str, original: Any, note: str, unit: str) -> None:
        super().__init__(name.replace("_", " ").capitalize())
        self.name = name
        self.original = original
        self.form = W.QFormLayout(self)
        self.controls: dict[str, Control] = {}
        self._read: dict[str, Callable[[], Any]] = {}
        self._advanced: set[str] = set()
        self._unit = unit
        self._hz, self._frequency = frequency_scale(unit)
        defaults: dict[str, Any] = {
            f.name: f.default
            for fit in (PolynomialFit, AnchoredButterworthFit)
            for f in fields(fit)
            if f.init
        }
        for key in SETTING_FIELDS:
            if not key.startswith(name + "."):
                continue
            field = key.removeprefix(name + ".")
            if field.startswith("bands."):
                continue
            if field == "bands":
                self.bands = _Bands(original.bands, self._hz, self._frequency)
                self.form.addRow(self.bands)
                self.bands.changed.connect(self._bands_changed)
                continue
            initial: Any
            if field == "note":
                initial = note
            elif field == "estimator":
                initial = SETTING_FIELDS[key].domain
            elif field == "smoothing":
                initial = (
                    "spectrum_guided"
                    if original.spectrum_guided
                    else "fixed"
                    if original.lowpass_cutoff_hz is not None
                    else "off"
                )
            elif field.startswith("fit."):
                attr = field.split(".")[1]
                initial = getattr(original.fit, attr, defaults.get(attr, "none"))
            else:
                initial = getattr(original, field)
            self._add(field, initial)

    def _add(self, field: str, original: Any) -> None:
        info = SETTING_FIELDS[f"{self.name}.{field}"]
        label, unit = info.label, info.unit
        factor = 1.0
        if field == "target_hz":
            label, unit = "Target period range", self._unit
            if original:
                original = tuple(
                    1 / (v * TIME_UNITS[self._unit]) for v in reversed(original)
                )
        elif unit == "s":
            factor, unit = 1 / TIME_UNITS[self._unit], self._unit
        elif unit == "Hz":
            factor, unit = self._hz, self._frequency
        if unit not in ("1", "text"):
            label += f" ({unit})"
        widget: Control
        if field in ("estimator", "fit.anchor_degree", "fit.edge"):
            # A single supported method should never look like a text entry.
            widget = W.QLabel(f"{str(original).capitalize()} (fixed)")
            self._read[field] = lambda: original
        elif field == "primary_band":
            self.primary = W.QComboBox()
            self.primary.addItem(original, original)
            self._bands_changed()
            self.primary.currentIndexChanged.connect(lambda: self.changed.emit())
            self._read[field] = self.primary.currentData
            widget = self.primary
        elif " | " in info.domain:
            combo = W.QComboBox()
            choices = info.domain.split(" | ")
            if field == "fit.method":
                choices.insert(0, "none")
            for choice in choices:
                combo.addItem(choice.replace("_", " ").capitalize(), choice)
            combo.setCurrentIndex(combo.findData(str(original)))
            combo.currentIndexChanged.connect(lambda: self.changed.emit())
            widget = combo
            self._read[field] = combo.currentData
        elif info.domain == "boolean":
            check = W.QCheckBox()
            check.setChecked(original)
            check.toggled.connect(lambda: self.changed.emit())
            widget = check
            self._read[field] = check.isChecked
        else:
            text = _display(original, factor)
            entry = W.QLineEdit(text)
            if field == "target_hz":
                entry.setPlaceholderText("Shortest, longest · blank for no target")
            elif field == "fit.grid_interval_s":
                entry.setPlaceholderText("Recording interval")
            entry.textChanged.connect(lambda: self.changed.emit())
            widget = entry

            def read() -> Any:
                value = entry.text()
                if value == text:
                    if original is MISSING:
                        raise ValueError(f"Enter {label.lower()}.")
                    return (
                        getattr(self.original, field)
                        if field == "target_hz"
                        else original
                    )
                if field == "note":
                    return value
                if not value.strip() and field in ("fit.grid_interval_s", "target_hz"):
                    return None
                if field in ("target_hz", "range_percentiles", "harmonics"):
                    parts = value.split(",")
                    if field == "harmonics":
                        return tuple(int(p) for p in parts)
                    if len(parts) != 2:
                        raise ValueError(
                            f"Enter two values for {label}, separated by a comma."
                        )
                    low, high = map(float, parts)
                    if field == "range_percentiles":
                        return low, high
                    if not 0 < low < high:
                        raise ValueError(
                            "Enter the shortest period first and the longest second."
                        )
                    scale = TIME_UNITS[self._unit]
                    return 1 / (high * scale), 1 / (low * scale)
                if info.domain.startswith("integer"):
                    return int(value)
                return float(value) / factor

            self._read[field] = read
        widget.setAccessibleName(label)
        widget.setToolTip(info.help)
        self.form.addRow(label, widget)
        self.controls[field] = widget
        if info.advanced or (field == "note" and not original):
            self._advanced.add(field)

    def _bands_changed(self) -> None:
        """Keep the primary band visible when its definition is missing."""
        current = self.primary.currentData()
        table = self.bands.table
        names = dict.fromkeys(
            item.text().strip()
            for i in range(table.rowCount())
            if (item := table.item(i, 0)) and item.text().strip()
        )
        with QSignalBlocker(self.primary):
            self.primary.clear()
            if current not in names:
                self.primary.addItem(f"{current} (no matching band)", current)
            for name in names:
                self.primary.addItem(name, name)
            self.primary.setCurrentIndex(self.primary.findData(current))
            self.primary.setEnabled(bool(names))
        self.changed.emit()

    def update_rows(self, advanced: bool) -> None:
        """Keep only parameters for the chosen method in the form."""
        hidden: set[str] = set()
        if self.name == "baseline":
            method = self._read["fit.method"]()
            if method == "none":
                hidden.update(("split", "correction"))
            if method != "polynomial":
                hidden.add("fit.degree")
            if method != "anchored_butterworth":
                hidden.update(
                    k
                    for k in self.controls
                    if k.startswith("fit.") and k not in ("fit.method", "fit.degree")
                )
        if self.name == "detector_input":
            mode = self._read["smoothing"]()
            if mode != "fixed":
                hidden.add("lowpass_cutoff_hz")
            if mode != "spectrum_guided":
                hidden.update(("guide_multiplier", "guide_nyquist_fraction"))
        for key, widget in self.controls.items():
            visible = key not in hidden and (advanced or key not in self._advanced)
            if self.form.isRowVisible(widget) != visible:
                self.form.setRowVisible(widget, visible)

    def note(self) -> str:
        """Read a free-text explanation without interpreting it as a setting."""
        return str(self._read["note"]())

    def value(self) -> Any:
        """Delegate domain and cross-field validation to the settings records."""
        read = self._read
        # Inactive inputs may hold unfinished text from another method.
        updates = {}
        for f in fields(self.original):
            if f.name.startswith("guide_") and read["smoothing"]() != "spectrum_guided":
                continue
            if f.name == "split" and read["fit.method"]() == "none":
                continue
            if f.name in read and f.name not in ("correction", "lowpass_cutoff_hz"):
                updates[f.name] = read[f.name]()
        if self.name == "baseline":
            method = read["fit.method"]()
            fit: PolynomialFit | AnchoredButterworthFit | None = None
            if method == "polynomial":
                fit = PolynomialFit(degree=int(read["fit.degree"]()))
            elif method == "anchored_butterworth":
                fit = AnchoredButterworthFit(
                    **{
                        f.name: read[f"fit.{f.name}"]()
                        for f in fields(AnchoredButterworthFit)
                        if f.init
                    }
                )
            updates["fit"] = fit
            updates["correction"] = read["correction"]() if fit else "none"
        elif self.name == "detector_input":
            mode = read["smoothing"]()
            updates["spectrum_guided"] = mode == "spectrum_guided"
            if mode == "fixed":
                if (cutoff := read["lowpass_cutoff_hz"]()) is None:
                    raise ValueError("Enter a fixed cutoff.")
                updates["lowpass_cutoff_hz"] = cutoff
            else:
                updates["lowpass_cutoff_hz"] = None
        elif self.name == "spectrum":
            updates["bands"] = self.bands.value()
        return replace(self.original, **updates)


class SettingsDialog(W.QDialog):
    """Collect one validated edit for the entire project or open recording."""

    preview = Signal(object)

    def __init__(
        self, parent: W.QWidget, draft: Draft, readout: str, unit: str
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle("Measurement settings")
        self.resize(540, 610)
        self.original = draft.settings_file
        self._names = readout_names(draft.readouts)
        self.unit = unit
        self.candidate: ProjectSettings | None = None
        self._delay = QTimer(self)
        self._delay.setSingleShot(True)
        self._delay.timeout.connect(lambda: self.preview.emit(self.candidate))
        self.finished.connect(lambda: self._delay.stop())
        self.recordings = {
            spec.key: {
                row.recording.recording_id: row.recording.timebase.sampling_interval_s
                for row in draft.recordings
                if any(c.channel == spec.expr.channel for c in row.recording.columns)
            }
            for spec in draft.readouts
        }
        self.sections: dict[tuple[str | None, str], _Section] = {}
        layout = W.QVBoxLayout(self)
        self.tabs = W.QTabWidget()
        self.advanced = W.QCheckBox("Advanced")
        self.advanced.toggled.connect(self._validate)
        self.message = W.QLabel()
        self.message.setTextFormat(Qt.TextFormat.PlainText)
        self.message.setWordWrap(True)
        self.buttons = W.QDialogButtonBox(W.QDialogButtonBox.StandardButton.Cancel)
        self.apply_button = self.buttons.addButton(
            "Apply to draft", W.QDialogButtonBox.ButtonRole.AcceptRole
        )
        self.revert = self.buttons.addButton(
            "Revert", W.QDialogButtonBox.ButtonRole.ResetRole
        )
        self.revert.clicked.connect(self.reset)
        self.buttons.accepted.connect(self.accept)
        self.buttons.rejected.connect(self.reject)
        for widget in (self.tabs, self.advanced, self.message, self.buttons):
            layout.addWidget(widget)
        self.reset()
        self.tabs.setCurrentIndex(
            next(i for i, r in enumerate(self.original.readouts) if r.key == readout)
        )

    def reset(self) -> None:
        """Restore all controls from the opening draft, including earlier edits."""
        idx = self.tabs.currentIndex()
        while self.tabs.count():
            page = self.tabs.widget(0)
            assert page is not None
            self.tabs.removeTab(0)
            page.deleteLater()
        self.sections.clear()
        for r in self.original.readouts:
            self._page(r.key, r, ("baseline", "detector_input", "peak", "plateau"))
        self._page(
            None, self.original, ("sampling", "support", "spectrum", "agreement")
        )
        self.tabs.setCurrentIndex(max(0, idx))
        self._validate()

    def _page(self, key: str | None, source: Any, names: tuple[str, ...]) -> None:
        scroll = W.QScrollArea()
        scroll.setWidgetResizable(True)
        page = W.QWidget()
        column = W.QVBoxLayout(page)
        if key is None:
            scope = "These settings apply to every readout in the project."
        else:
            count = len(self.recordings[key])
            noun = "recording" if count == 1 else "recordings"
            scope = f"These settings apply to this readout across {count} {noun}."
        heading = W.QLabel(scope)
        heading.setWordWrap(True)
        column.addWidget(heading)
        for name in names:
            note = next(
                (
                    n.text
                    for n in self.original.notes
                    if n.readout == key and n.section == name
                ),
                "",
            )
            section = _Section(name, getattr(source, name), note, self.unit)
            self.sections[key, name] = section
            column.addWidget(section)
            section.changed.connect(self._validate)
        column.addStretch()
        scroll.setWidget(page)
        name = self._names[key] if key else "Shared"
        self.tabs.addTab(scroll, name.replace("&", "&&"))

    def _value(self) -> ProjectSettings:
        values: dict[str | None, dict[str, Any]] = {}
        notes = []
        for (key, name), section in self.sections.items():
            try:
                values.setdefault(key, {})[name] = section.value()
            except (ValueError, OverflowError) as exc:
                raise ValueError(
                    f"{key or 'Shared'} · {section.title()} · {exc}"
                ) from exc
            note = SectionNote(section=name, text=section.note(), readout=key)
            if note.text or note in self.original.notes:
                notes.append(note)
        readouts = tuple(replace(r, **values[r.key]) for r in self.original.readouts)
        return replace(
            self.original, readouts=readouts, notes=tuple(notes), **values[None]
        )

    def _validate(self) -> None:
        self._delay.stop()
        for section in self.sections.values():
            section.update_rows(self.advanced.isChecked())
        try:
            settings = self._value()
        except ValueError as exc:
            self.candidate = None
            self.preview.emit(None)
            self.apply_button.setEnabled(False)
            self.message.setText(str(exc))
            return
        self.candidate = settings
        if settings == self.original:
            self.preview.emit(None)
        else:
            self._delay.start(160)
        changed = [
            r.key
            for r in settings.readouts
            if self.original.for_readout(r.key) != settings.for_readout(r.key)
        ]
        self.apply_button.setEnabled(self.original != settings)
        text = "Apply changes to the draft. Save project writes them to disk."
        if changed:
            count = len({name for key in changed for name in self.recordings[key]})
            noun = "recording" if count == 1 else "recordings"
            text = f"Preview · Changes {', '.join(changed)} in {count} {noun}."
        limits = [
            f"{name} · {key} · {issue}"
            for key in changed
            for name, interval in self.recordings[key].items()
            for issue in check_settings(settings.for_readout(key), interval)
        ]
        self.message.setToolTip("\n".join(limits))
        if limits:
            text += "\n" + limits[0]
            if len(limits) > 1:
                text += f" (+{len(limits) - 1} more, hover for details)"
        self.message.setText(text)
