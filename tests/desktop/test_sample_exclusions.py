"""Full-clock exclusions made on a selected trace and restored independently."""

import csv
import os
from pathlib import Path

import numpy as np
import pytest
from tests.desktop.traces import create_segment_project

from oscarkit import AfterGap, Draft, ExcludedTimeSpan, Project, Recording
from oscarkit.desktop.model import InspectorModel, SynchronousCompute


def test_select_samples_and_restore_overlaps(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.sample_exclusions import SampleExclusionsDialog

    app = W.QApplication.instance() or W.QApplication([])
    project = create_segment_project(tmp_path / "interruptions")
    view = Inspector(SynchronousCompute())
    monkeypatch.setattr(
        W.QMessageBox, "question", lambda *_: W.QMessageBox.StandardButton.Discard
    )
    try:
        assert view.open_project(project.path)
        view.show()
        model = view.model
        assert model is not None
        before = model.draft
        initial = before.current.sample_exclusions
        assert isinstance(initial[1], AfterGap)
        clock = before.recording.timebase.time_s
        view.view_menu.options["exclusions"].setChecked(True)
        view.view_menu.options["overlay"].setChecked(True)
        app.processEvents()

        def select(dialog: SampleExclusionsDialog) -> int:
            # Both ends round to the nearest recorded samples, even when a
            # selection touches the ends of two disjoint analysis windows.
            dialog.readout.setCurrentIndex(dialog.readout.findData("intensity"))
            dialog.region.setRegion((658, 721))
            assert dialog.region.getRegion() == (660, 720)
            assert "11 samples" in dialog.summary.text()
            assert "W1, W2" in dialog.summary.text()
            assert not dialog.all_rois.isChecked()
            dialog.reason.setText("  ")
            assert not dialog.ok.isEnabled()
            dialog.reason.setText("Flash")
            dialog.ok.click()
            return dialog.result()

        monkeypatch.setattr(SampleExclusionsDialog, "exec", select)
        view.inclusion_menu.samples.trigger()
        app.processEvents()
        item = ExcludedTimeSpan(
            readout="intensity", roi_id="R1", start_s=660, end_s=720, reason="Flash"
        )
        assert model.draft.current.sample_exclusions == (*initial, item)
        assert model.draft.windows == before.windows
        assert [p.time_s for p in view.plots["intensity"].support.samples] == [660, 720]
        assert not model.draft.current.sample_mask("intensity", "R2").any()
        assert "overlay" in model.preferences.layers
        model.undo()
        assert model.draft.current.sample_exclusions == initial
        assert not view.plots["intensity"].support.samples
        model.redo()
        model.save()
        saved = Project.open(project.path)
        assert saved.draft.current.sample_exclusions == (*initial, item)
        output = saved.export(tmp_path / "exports")
        with (output / "features.csv").open(encoding="utf-8-sig") as stream:
            rows = list(csv.DictReader(stream))
        assert {
            (r["window_id"], r["roi_id"]): int(r["support_n_excluded"])
            for r in rows
            if r["readout_key"] == "intensity"
        } == {("W1", "R1"): 1, ("W2", "R1"): 1, ("W1", "R2"): 0, ("W2", "R2"): 0}

        def overlap(dialog: SampleExclusionsDialog) -> int:
            dialog.readout.setCurrentIndex(dialog.readout.findData("ratio"))
            dialog.all_rois.setChecked(True)
            dialog.region.setRegion((150, 150))
            assert "Brief flare" in dialog.overlap.text()
            dialog.reason.setText("Debris")
            dialog.ok.click()
            return dialog.result()

        monkeypatch.setattr(SampleExclusionsDialog, "exec", overlap)
        view.inclusion_menu.samples.trigger()
        np.testing.assert_array_equal(
            model.draft.current.sample_mask("ratio", "R2"), clock == 150
        )

        def restore(dialog: SampleExclusionsDialog) -> int:
            dialog.choice.setCurrentIndex(1)
            assert "Debris" in dialog.overlap.text()
            assert dialog.reason.text() == "Brief flare"
            dialog.remove.click()
            return dialog.result()

        monkeypatch.setattr(SampleExclusionsDialog, "exec", restore)
        view.inclusion_menu.samples.trigger()
        expected = (clock == 150) | (clock == 354) | ((clock >= 450) & (clock <= 504))
        np.testing.assert_array_equal(
            model.draft.current.sample_mask("ratio", "R1"), expected
        )
        assert model.draft.current.sample_exclusions[0] == initial[1]
        final = model.draft
        dialog = SampleExclusionsDialog(view, model, view.plot_style)
        dialog.choice.setCurrentIndex(1)
        assert not dialog.region.isVisible()
        dialog.reason.setText("Settling")
        dialog.reject()
        assert model.draft is final

        # An imported rule can start and end between samples. Editing its
        # reason must preserve both exact bounds and the ROI it came from.
        span = ExcludedTimeSpan(
            readout="ratio", roi_id="R2", start_s=151, end_s=161, reason="Flare"
        )
        model.apply(lambda d: d.set_sample_exclusions((span,)))
        dialog = SampleExclusionsDialog(view, model, view.plot_style)
        dialog.choice.setCurrentIndex(1)
        assert "1 sample" in dialog.summary.text()
        assert "ROI R2" in dialog.summary.text()
        assert dialog.first.value() == dialog.last.value() == 26
        dialog.reason.setText("Brief glare")
        dialog.ok.click()
        assert dialog.changed is not None
        (updated,) = dialog.changed.current.sample_exclusions
        assert isinstance(updated, ExcludedTimeSpan)
        assert (updated.roi_id, updated.start_s, updated.end_s) == ("R2", 151, 161)
        assert updated.reason == "Brief glare"
        dialog = SampleExclusionsDialog(view, model, view.plot_style)
        dialog.choice.setCurrentIndex(1)
        dialog.first.setValue(27)
        assert dialog.last.value() == 27
        dialog.last.setValue(28)
        assert dialog.region.getRegion() == (162, 168)
        dialog.ok.click()
        assert dialog.changed is not None
        np.testing.assert_array_equal(
            dialog.changed.current.sample_mask("ratio", "R2"),
            (clock == 162) | (clock == 168),
        )
    finally:
        view.close()
        app.processEvents()


def test_all_roi_exclusion_uses_a_present_channel() -> None:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W

    from oscarkit.desktop.sample_exclusions import SampleExclusionsDialog
    from oscarkit.desktop.style import PlotStyle

    app = W.QApplication.instance() or W.QApplication([])
    rec = Recording.from_arrays(
        [0, 1, 2],
        {"a": {"R1": [1, 2, 3]}, "b": {"R2": [4, np.nan, 6]}},
        recording_id="sparse",
    )
    rule = ExcludedTimeSpan(readout="b", start_s=0, end_s=1, reason="Flash")
    model = InspectorModel(Draft.start(rec).set_sample_exclusions((rule,)))
    parent = W.QWidget()
    dialog = SampleExclusionsDialog(parent, model, PlotStyle())
    dialog.readout.setCurrentIndex(dialog.readout.findData("b"))
    dialog.reason.setText("Movement")
    assert not dialog.ok.isEnabled()
    dialog.choice.setCurrentIndex(1)
    assert "Showing ROI R2" in dialog.target.text()
    assert model.selection.roi_id == "R1"
    # Both samples belong to the rule. Only the first has a finite value.
    assert "2 samples" in dialog.summary.text()
    assert list(dialog.points.getData()[0]) == [0]
    dialog.reason.setText("First two frames")
    dialog.ok.click()
    assert dialog.changed is not None
    (edited,) = dialog.changed.current.sample_exclusions
    assert edited.roi_id is None
    assert edited.reason == "First two frames"
    parent.close()
    app.processEvents()
