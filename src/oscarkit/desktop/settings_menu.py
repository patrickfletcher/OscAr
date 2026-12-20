"""Keep measurement shortcuts and the live settings editor in sync."""

from dataclasses import replace
from functools import partial

from PySide6 import QtWidgets as W
from PySide6.QtCore import Signal
from PySide6.QtGui import QAction, QActionGroup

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

    def __init__(self, parent: W.QWidget, show_points: QAction) -> None:
        super().__init__("Settings", parent)
        self.dialog: SettingsDialog | None = None
        self.addSection("Project measurements")
        self.measurements = self.addAction("Measurement settings…")
        self.measurements.setIconText("Settings…")
        self.measurements.setToolTip("Preview measurement settings for the project")
        self.baselines: dict[str, QActionGroup] = {}
        self._display_section = self.addSection("Display only")
        self.addAction(show_points)

    def reset(self, model: InspectorModel) -> None:
        """Build one group of baseline shortcuts per readout in the new session."""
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
            group.triggered.connect(partial(_apply_baseline, model, spec.key))
            self.measurements.enabledChanged.connect(menu.setEnabled)
            menu.setEnabled(self.measurements.isEnabled())

    def display(self, model: InspectorModel) -> None:
        """Show the preview without changing the remembered baseline choices."""
        for key, group in self.baselines.items():
            _show_baseline(
                group,
                model.baseline_shortcuts(key),
                model.analysis.settings_for(key).baseline,
            )

    def edit(self, model: InspectorModel) -> None:
        """Preview changes across selections and apply at most one draft edit."""
        parent = self.parentWidget()
        assert parent is not None
        dialog = SettingsDialog(
            parent, model.draft, model.draft.readouts[0].key, model.time_unit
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
