"""Keep measurement shortcuts and the live settings editor in sync."""

from dataclasses import replace
from functools import partial

from PySide6 import QtWidgets as W
from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QAction, QActionGroup, QPalette

from oscarkit.settings import BaselineSettings, PolynomialFit

from .model import BaselineShortcuts, InspectorModel
from .settings import SettingsDialog


def _apply_baseline(model: InspectorModel, key: str, action: QAction) -> None:
    choice = action.data()
    model.apply(
        lambda d: d.set_settings(
            replace(d.settings_for(key), baseline=choice), readout=key
        )
    )


def _show_baseline(
    group: QActionGroup, choices: BaselineShortcuts, active: BaselineSettings
) -> None:
    off, constant, custom = group.actions()
    off.setData(choices.off)
    constant.setData(choices.constant)
    custom.setVisible(choices.custom is not None)
    custom.setData(choices.custom)
    if fit := choices.custom:
        label = (
            f"Degree {fit.fit.degree}"
            if isinstance(fit.fit, PolynomialFit)
            else "Anchored filter"
        )
        custom.setText(f"{label}, {fit.correction}")
    for action in group.actions():
        action.setChecked(action.data() == active)


class SettingsMenu(W.QMenu):
    """Bind one set of shortcuts and one nonmodal dialog to the open session."""

    editing_changed = Signal()
    edit_baseline = Signal(str)

    def __init__(
        self, parent: W.QWidget, show_points: QAction, show_fit: QAction
    ) -> None:
        super().__init__("Settings", parent)
        self.dialog: SettingsDialog | None = None
        self.addSection("Project measurements")
        self.measurements = self.addAction("Measurement settings…")
        self.measurements.setIconText("Settings…")
        self.measurements.setToolTip("Preview measurement settings for the project")
        self.baselines: dict[str, QActionGroup] = {}
        self.baseline_menu = W.QMenu("Baseline", self)
        self._show_fit = show_fit
        self.measurements.enabledChanged.connect(self.baseline_menu.setEnabled)
        self._display_section = self.addSection("Display only")
        self.addAction(show_points)

    def _heading(self, text: str) -> None:
        # Some native menu styles omit the label on addSection. The target
        # must be visible before a shortcut changes the whole project.
        heading = W.QWidgetAction(self.baseline_menu)
        heading.setText(text)
        label = W.QLabel()
        label.setTextFormat(Qt.TextFormat.PlainText)
        label.setText(text)
        label.setContentsMargins(8, 6, 8, 2)
        font = label.font()
        font.setBold(True)
        label.setFont(font)
        # Skip headings during keyboard navigation, but keep their contrast.
        palette = label.palette()
        palette.setBrush(
            QPalette.ColorGroup.Disabled, label.foregroundRole(), palette.windowText()
        )
        label.setPalette(palette)
        heading.setDefaultWidget(label)
        heading.setEnabled(False)
        self.baseline_menu.addAction(heading)

    def reset(self, model: InspectorModel) -> None:
        """Build one group of baseline shortcuts per readout in the new session."""
        # QMenu.clear can invalidate PySide's wrapper for the shared View
        # action. Only the section headers belong to this menu.
        for action in self.baseline_menu.actions():
            self.baseline_menu.removeAction(action)
            if isinstance(action, W.QWidgetAction):
                action.deleteLater()
        for group in self.baselines.values():
            menu = group.parent()
            assert isinstance(menu, W.QMenu)
            self.removeAction(menu.menuAction())
            menu.deleteLater()
        self.baselines.clear()
        for spec in model.draft.readouts:
            label = model.readout_names[spec.key].replace("&", "&&")
            menu = W.QMenu(f"Baseline for {label} · all recordings", self)
            self.insertMenu(self._display_section, menu)
            group = QActionGroup(menu)
            self.baselines[spec.key] = group
            for name in ("None", "Subtract constant", "Custom fit"):
                action = menu.addAction(name)
                action.setCheckable(True)
                group.addAction(action)
            edit = menu.addAction("Edit baseline…")
            edit.triggered.connect(
                lambda checked=False, key=spec.key: self.edit_baseline.emit(key)
            )
            # The toolbar and Settings share the check marks and edit targets.
            self._heading(f"{model.readout_names[spec.key]} · all recordings")
            self.baseline_menu.addActions(menu.actions())
            group.triggered.connect(partial(_apply_baseline, model, spec.key))
            self.measurements.enabledChanged.connect(menu.setEnabled)
            menu.setEnabled(self.measurements.isEnabled())
        self._heading("Display only")
        self.baseline_menu.addAction(self._show_fit)

    def display(self, model: InspectorModel) -> None:
        """Show the preview without changing the remembered baseline choices."""
        for key, group in self.baselines.items():
            _show_baseline(
                group,
                model.baseline_shortcuts(key),
                model.analysis.settings_for(key).baseline,
            )

    def edit(self, model: InspectorModel, readout: str | None = None) -> None:
        """Preview changes across selections and apply at most one draft edit."""
        parent = self.parentWidget()
        assert parent is not None
        dialog = SettingsDialog(
            parent, model.draft, readout or model.draft.readouts[0].key, model.time_unit
        )
        self.dialog = dialog
        self.editing_changed.emit()
        dialog.preview.connect(model.preview_settings)

        def finish(code: int) -> None:
            self.dialog = None
            model.finish_settings(
                dialog.candidate if code == W.QDialog.DialogCode.Accepted else None
            )
            self.editing_changed.emit()
            dialog.deleteLater()

        dialog.finished.connect(finish)
        dialog.show()
