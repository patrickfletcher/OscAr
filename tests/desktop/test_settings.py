"""Read the candidate from real controls and check the saved settings and export."""

import gc
import os
import weakref
from dataclasses import replace
from pathlib import Path
from typing import TYPE_CHECKING

import pytest
from tests.desktop.traces import create_trace_project

from oscarkit import Draft, Project, Recording, load_settings
from oscarkit.settings import AnchoredButterworthFit, PolynomialFit, SectionNote

if TYPE_CHECKING:
    from oscarkit.desktop.settings import SettingsDialog


def _enter(
    dialog: "SettingsDialog", scope: str | None, section: str, name: str, value: str
) -> None:
    from PySide6 import QtWidgets as W

    control = dialog.sections[scope, section].controls[name]
    if isinstance(control, W.QComboBox):
        index = control.findData(value)
        assert index >= 0
        control.setCurrentIndex(index)
    else:
        assert isinstance(control, W.QLineEdit)
        control.setText(value)


def test_shared_and_local_settings_follow_the_draft(tmp_path: Path) -> None:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.model import SynchronousCompute

    app = W.QApplication.instance() or W.QApplication([])
    project = create_trace_project(tmp_path / "source")
    view = Inspector(SynchronousCompute())
    try:
        assert view.open_project(project.path)
        view.show()
        model = view.model
        assert model is not None
        for action in view.view_menu._units.actions():
            if action.data() == "min":
                action.trigger()
        before = model.draft.settings_file
        view.settings_action.trigger()
        dialog = view.settings_dialog
        assert dialog is not None
        app.processEvents()
        # Opening and reverting keep all values, including the non-decimal
        # cutoff and grid interval in the original project.
        assert dialog.candidate == before
        _enter(dialog, "ratio", "baseline", "fit.method", "polynomial")
        _enter(dialog, "ratio", "baseline", "fit.degree", "2")
        _enter(dialog, "ratio", "peak", "reversal_fraction", "1.1")
        assert not dialog.apply_button.isEnabled()
        dialog.revert.click()
        assert dialog.candidate == before
        assert not dialog.apply_button.isEnabled()
        _enter(dialog, "ratio", "baseline", "fit.method", "polynomial")
        _enter(dialog, "ratio", "baseline", "fit.degree", "2")
        _enter(dialog, "ratio", "detector_input", "lowpass_cutoff_hz", "0.75")
        _enter(dialog, "ratio", "peak", "reversal_fraction", "0.25")
        _enter(dialog, "ratio", "plateau", "up_threshold", "0.6")
        # Two minutes allow a bridge of 120 s across an explicit exclusion.
        _enter(dialog, None, "sampling", "bridge_max_s", "2")
        _enter(dialog, None, "spectrum", "target_hz", "1, 10")
        dialog.advanced.setChecked(True)
        _enter(dialog, None, "sampling", "note", "Test both readouts")
        assert dialog.apply_button.isEnabled(), dialog.message.text()
        assert "intensity" in dialog.message.text()
        dialog.apply_button.click()
        app.processEvents()
        assert model.draft.dirty
        for readout in ("ratio", "intensity"):
            m = model.measurement("A", "R1", readout)
            assert m is not None
            assert m.result is not None
            assert m.result.settings.sampling.bridge_max_s == 120
            assert m.result.settings.spectrum.target_hz == (1 / 600, 1 / 60)
        updated = model.draft.settings_file
        first, second = updated.readouts
        assert first.baseline.fit == PolynomialFit(degree=2)
        assert first.detector_input.lowpass_cutoff_hz == 0.75 / 60
        assert first.peak.reversal_fraction == 0.25
        assert first.plateau.up_threshold == 0.6
        assert isinstance(second.baseline.fit, AnchoredButterworthFit)
        assert second == before.readouts[1]
        model.undo()
        assert model.draft.settings_file == before
        model.redo()
        from tests.desktop.saving import confirm_save

        confirm_save()
        assert view.save_project()
        assert Project.open(project.path).draft.settings_file == updated
        exported = model.export(tmp_path / "export")
        assert load_settings(exported / "project" / "settings.toml") == updated
    finally:
        if view.settings_dialog:
            view.settings_dialog.reject()
        if view.model and view.model.draft.dirty:
            view.model.undo()
        view.close()


def test_live_preview_is_temporary_and_uses_saved_project_for_export(
    tmp_path: Path,
) -> None:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W
    from PySide6.QtTest import QTest

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.model import SynchronousCompute

    W.QApplication.instance() or W.QApplication([])
    project = create_trace_project(tmp_path / "source")
    local = project.draft.settings_for("ratio")
    # A saved split survives turning the fit off. None must still read None.
    project.save(
        project.draft.set_settings(
            replace(local, baseline=replace(local.baseline, split="at_breaks")),
            readout="ratio",
        )
    )
    view = Inspector(SynchronousCompute())
    try:
        assert view.open_project(project.path)
        view.show()
        model = view.model
        assert model is not None
        model.select(roi_id="R3")
        before = model.current
        assert before is not None
        assert before.result is not None
        saved = model.draft.settings_file
        second = model.measurement("A", "R3", "intensity")
        view.settings_action.trigger()
        dialog = view.settings_dialog
        assert dialog is not None
        # Adapt the prototype's detector-only preview. A cutoff change must
        # update markers, leaving the spectrum of the corrected signal intact.
        cutoff = 0.75 / 60
        value = "0.75" if model.time_unit == "min" else str(cutoff)
        _enter(dialog, "ratio", "detector_input", "lowpass_cutoff_hz", value)
        _enter(dialog, "ratio", "peak", "reversal_fraction", "0.25")
        QTest.qWait(300)
        assert "Preview" in view.summary.text()
        assert not model.draft.dirty
        assert not view.save_action.isEnabled()
        assert view.save_button.text() == "Settings preview"
        assert not view.save_button.isEnabled()
        assert not view.bounds.isEnabled()
        submenu = view.baselines["ratio"].parent()
        assert isinstance(submenu, W.QMenu)
        assert not submenu.isEnabled()
        current = model.current
        assert current is not None
        assert current.result is not None
        assert current.result.settings.peak.reversal_fraction == 0.25
        assert current.result.settings.detector_input.lowpass_cutoff_hz == cutoff
        assert (
            current.result.spectrum.psd.tolist() == before.result.spectrum.psd.tolist()
        )
        assert model.measurement("A", "R3", "intensity") is second
        # The preview follows the readout across recordings.
        view.explorer.recordings.setCurrentRow(1)
        assert view.result is not None
        assert view.result.settings.detector_input.lowpass_cutoff_hz == cutoff
        assert view.result.settings.peak.reversal_fraction == 0.25
        view.explorer.recordings.setCurrentRow(0)
        assert model.current is current
        assert not model.draft.dirty
        markers = [p.event for p in view.plots["ratio"].points if p.window == "A"]
        assert markers
        assert all(e in current.result.peak.events for e in markers)
        # A display change must preserve the open preview and the edit lock.
        view.point_toggle.click()
        assert not view.plots["ratio"].points
        view.point_toggle.click()
        assert [
            p.event for p in view.plots["ratio"].points if p.window == "A"
        ] == markers
        assert model.current is current
        assert not view.bounds.isEnabled()
        assert view.export_action.text() == "Export saved project…"
        assert view.export_action.isEnabled()
        exported = model.export(tmp_path / "saved")
        assert load_settings(exported / "project" / "settings.toml") == saved
        model.select(window_id="B")
        assert view.result is not None
        assert view.result.settings.peak.reversal_fraction == 0.25
        model.select(window_id="A")
        dialog.revert.click()
        assert model.current is before
        _enter(dialog, "ratio", "baseline", "fit.method", "none")
        QTest.qWait(300)
        assert model.analysis.settings_for("ratio").baseline.split == "at_breaks"
        assert view.baselines["ratio"].checkedAction().text() == "None"
        _enter(dialog, "ratio", "peak", "reversal_fraction", "0.5")
        dialog.reject()
        QTest.qWait(200)
        assert model.current is before
        assert view.bounds.isEnabled()
        assert submenu.isEnabled()
        assert "Preview" not in view.summary.text()
    finally:
        if view.settings_dialog is not None:
            view.settings_dialog.reject()
        view.close()


def test_reopening_releases_old_settings_and_measurements(tmp_path: Path) -> None:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W
    from PySide6.QtCore import QEvent

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.model import SynchronousCompute

    app = W.QApplication.instance() or W.QApplication([])
    project = create_trace_project(tmp_path / "source")
    view = Inspector(SynchronousCompute())
    try:
        assert view.open_project(project.path)
        assert view.model is not None
        previous = weakref.ref(view.model)
        view.settings_action.trigger()
        dialog = view.settings_dialog
        assert dialog is not None
        _enter(dialog, "ratio", "peak", "reversal_fraction", "0.25")
        dialog.reject()
        del dialog
        # Reuse both readout names. Old dialog and shortcut connections
        # must release the previous session once Qt deletes their owners.
        assert view.open_project(project.path)
        app.sendPostedEvents(None, QEvent.Type.DeferredDelete)
        gc.collect()
        assert previous() is None
        assert view.settings_dialog is None
        view.baselines["ratio"].actions()[0].trigger()
        assert view.model.draft.settings_for("ratio").baseline.fit is None
        view.model.undo()
        assert view.model.draft.settings_file == project.draft.settings_file
        assert not view.model.draft.dirty
    finally:
        if view.settings_dialog is not None:
            view.settings_dialog.reject()
        if view.model is not None and view.model.draft.dirty:
            view.model.undo()
        view.close()


def test_start_from_one_readout_without_settings() -> None:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W

    from oscarkit.desktop.settings import SettingsDialog

    W.QApplication.instance() or W.QApplication([])
    parent = W.QWidget()
    # A declared 2 s interval limits a fixed cutoff to less than 0.25 Hz.
    draft = Draft.start(
        Recording.from_arrays(
            [0, 2, 4],
            {"x": {"R1": [3, 4, 3]}},
            recording_id="trial",
            sampling_interval_s=2,
        )
    )
    # A slower file lacks the x channel. It cannot limit this readout.
    draft = draft.add_recording(
        Recording.from_arrays(
            [0, 10, 20],
            {"y": {"R1": [2, 3, 2]}},
            recording_id="other",
            sampling_interval_s=10,
        )
    )
    draft = draft.set_settings(
        replace(
            draft.settings_file,
            notes=(SectionNote(section="peak", readout="x", text=""),),
        )
    )
    dialog = SettingsDialog(parent, draft, "x", "s")
    assert dialog.candidate == draft.settings_file
    _enter(dialog, "x", "baseline", "fit.method", "anchored_butterworth")
    assert not dialog.apply_button.isEnabled()
    _enter(dialog, "x", "baseline", "fit.transition_hz", "0.01")
    _enter(dialog, "x", "baseline", "fit.max_interpolation_gap_s", "6")
    _enter(dialog, "x", "baseline", "correction", "fractional")
    _enter(dialog, "x", "detector_input", "smoothing", "spectrum_guided")
    _enter(dialog, "x", "detector_input", "guide_multiplier", "-")
    assert not dialog.apply_button.isEnabled()
    _enter(dialog, "x", "detector_input", "smoothing", "fixed")
    _enter(dialog, "x", "detector_input", "lowpass_cutoff_hz", "0.25")
    assert "sampling limit" in dialog.message.text()
    _enter(dialog, "x", "detector_input", "lowpass_cutoff_hz", "0.1")
    assert "1 recording." in dialog.message.text()
    assert "sampling limit" not in dialog.message.text()
    spectrum = dialog.sections[None, "spectrum"]
    fixed = spectrum.controls["estimator"]
    assert isinstance(fixed, W.QLabel)
    assert fixed.text() == "Hann (fixed)"
    assert not spectrum.primary.isEnabled()
    bands = spectrum.bands
    bands.findChildren(W.QPushButton)[0].click()
    for j, text in enumerate(("slow", "0.02", "0.1")):
        item = bands.table.item(0, j)
        assert item is not None
        item.setText(text)
    # Defining a band must not silently make it the primary band.
    assert spectrum.primary.currentData() == "primary"
    assert "no matching band" in spectrum.primary.currentText()
    _enter(dialog, None, "spectrum", "primary_band", "slow")
    candidate = dialog.candidate
    assert candidate is not None, dialog.message.text()
    local = candidate.for_readout("x")
    assert local.baseline.fit == AnchoredButterworthFit(
        transition_hz=0.01, max_interpolation_gap_s=6
    )
    assert local.baseline.correction == "fractional"
    assert local.detector_input.lowpass_cutoff_hz == 0.1
    assert not local.detector_input.spectrum_guided
    assert local.spectrum.bands[0].high_hz == 0.1
    assert local.spectrum.primary_band == "slow"
    bands.findChildren(W.QPushButton)[1].click()
    assert spectrum.primary.currentData() == "slow"
    assert not spectrum.primary.isEnabled()
    dialog.reject()
    parent.close()
