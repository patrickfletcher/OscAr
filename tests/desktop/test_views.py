"""Cross-check the running Qt inspector against scripted project measurements."""

import csv
import os
import threading
import time
from pathlib import Path

import numpy as np
import pytest
from tests.desktop.traces import create_trace_project

from oscarkit import Draft, Project, ProjectMeasurement, Recording
from oscarkit.desktop.model import Request, SynchronousCompute


def test_worker_drops_queued_recording_and_draws_only_current_readouts(
    manufactured_project: Project,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # Hold the first job while switching recordings. Once it returns, only
    # the new recording may be measured or drawn. Compare with a fresh draft.
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6.QtWidgets import QApplication

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.jobs import BackgroundCompute

    app = QApplication.instance() or QApplication([])
    started = threading.Event()
    release = threading.Event()
    workers = []
    delivered = []
    measure = Request.measure

    def controlled(request: Request) -> ProjectMeasurement:
        workers.append((request.key.observation.recording_id, threading.get_ident()))
        started.set()
        assert release.wait(10)
        return measure(request)

    monkeypatch.setattr(Request, "measure", controlled)
    view = Inspector()
    try:
        assert view.open_project(manufactured_project.path)
        view.show()
        assert started.wait(5)
        assert view.model is not None
        view.model.subscribe(
            lambda event: (
                delivered.append(threading.get_ident()) if event.completed else None
            )
        )
        view.explorer.recordings.setCurrentRow(2)
        tree = view.explorer.rois
        tree.setCurrentItem(view.explorer.roi_items["R3"])
        assert view.result is None
        assert "Pending" in view.summary.text()
        assert view.plots["ratio"].corrected_line.getData()[0] is None
        assert view.plots["ratio"].markers.points().size == 0
        release.set()
        assert isinstance(view.compute, BackgroundCompute)

        def drain(worker: BackgroundCompute) -> None:
            deadline = time.monotonic() + 10
            while worker.busy or view._redraw.isActive():
                assert time.monotonic() < deadline
                app.processEvents()
                time.sleep(0.002)
            app.processEvents()

        drain(view.compute)
        assert workers[0][0] == "north"
        assert {name for name, _ in workers[1:]} == {"east"}
        assert {thread for _, thread in workers}.isdisjoint({threading.get_ident()})
        assert set(delivered) == {threading.get_ident()}

        draft = manufactured_project.draft.select_recording("east")
        view.view_menu.options["separate"].setChecked(True)
        for key, plots in view.plots.items():
            times, values = plots.raw_line.getData()
            np.testing.assert_array_equal(times, draft.recording.timebase.time_s)
            np.testing.assert_array_equal(
                values, draft.recording.channel_values(key, "R3")
            )
            # Each fixture window is one complete run. A gap separates windows.
            expected = [
                draft.measure(w.window_id, "R3", key).result for w in draft.windows
            ]
            for curve, layer in (
                (plots.corrected_line, "corrected"),
                (plots.input_line, "detector"),
            ):
                x, y = curve.getData()
                breaks = np.flatnonzero(np.isnan(x))
                assert breaks.size == 1
                for part, result in zip(
                    (slice(None, breaks[0]), slice(breaks[0] + 1, None)),
                    expected,
                    strict=True,
                ):
                    assert result is not None
                    np.testing.assert_array_equal(x[part], result.observation.time_s)
                    signal = (
                        result.baseline.corrected
                        if layer == "corrected"
                        else result.prepared.values
                    )
                    np.testing.assert_array_equal(y[part], signal)
            assert {p.window for p in plots.points} == {"w1", "w2"}
        view.time_axis.setXRange(500, 900, padding=0)
        app.processEvents()
        for plots in view.plots.values():
            for panel in plots.panels:
                np.testing.assert_allclose(panel.viewRange()[0], [500, 900], atol=2)
        # A new measurement can finish before or after close. Even a
        # delivery already in Qt's queue must not restart the redraw timer.
        view.explorer.recordings.setCurrentRow(3)
        waiting = view.compute.busy
        assert waiting
    finally:
        release.set()
        view.close()
        app.processEvents()
        assert not view._redraw.isActive()
    assert not view.compute.busy


def test_missing_channel_never_displays_another_roi(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # The only samples for channel b belong to R2, not the selected R1.
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6.QtWidgets import QApplication

    from oscarkit.desktop import Inspector

    QApplication.instance() or QApplication([])
    recording = Recording.from_arrays(
        [0, 1, 2],
        {"a": {"R1": [1, 2, 3]}, "b": {"R2": [4, 5, 6]}},
        recording_id="sparse",
    )
    from oscarkit.model import FromChannel, ReadoutSpec

    # Swapped labels must never point an action at the other signal.
    specs = tuple(
        ReadoutSpec(key=k, label=label, expr=FromChannel(k), unit="unknown")
        for k, label in (("a", "b"), ("b", "a"))
    )
    view = Inspector(SynchronousCompute())
    try:
        view._open(Draft.start(recording, readouts=specs), None)
        assert view.summary.text().splitlines()[1].startswith("a (b) ")
        assert view.plots["b"].title.text().startswith("a (b)")
        view.settings_action.trigger()
        assert view.settings_dialog is not None
        assert view.settings_dialog.tabs.tabText(1) == "a (b)"
        view.settings_dialog.reject()
        assert "Missing channel" in view.summary.text()
        # The file has two readouts. Only a exists here, and only b on R2.
        assert view.model is not None
        with pytest.raises(ValueError, match="Choose a readout"):
            view.model.export(tmp_path)
        plots = view.plots["b"]
        for panel in plots.panels:
            assert all(
                item.getData()[0] is None or not len(item.getData()[0])
                for item in panel.listDataItems()
            )
        view.model.select(roi_id="R2")
        choices = []

        def choose(
            parent: object, title: str, label: str, keys: list[str], *_: object
        ) -> tuple[str, bool]:
            choices.extend(keys)
            return keys[0], True

        monkeypatch.setattr("PySide6.QtWidgets.QInputDialog.getItem", choose)
        monkeypatch.setattr(
            "PySide6.QtWidgets.QFileDialog.getExistingDirectory",
            lambda *_: str(tmp_path),
        )
        view.choose_export()
        assert choices == ["a (b)"]

        with next(tmp_path.glob("*/features.csv")).open(encoding="utf-8-sig") as stream:
            (feature,) = csv.DictReader(stream)
        assert feature["readout_key"] == "b"
        assert feature["roi_id"] == "R2"
    finally:
        view.close()


def test_skipped_time_and_missing_values_on_traces(tmp_path: Path) -> None:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6.QtWidgets import QApplication

    from oscarkit.desktop import Inspector

    app = QApplication.instance() or QApplication([])
    project = create_trace_project(tmp_path / "traces")
    view = Inspector(SynchronousCompute())
    try:
        assert view.open_project(project.path)
        view.show()
        view.explorer.recordings.setCurrentRow(1)
        app.processEvents()
        # The sine is sampled every 6 s except at 360 s. Both sides of the
        # skipped time belong to one measured run under the 60 s gap limit.
        result = view.result
        assert result is not None
        times = np.delete(np.arange(60.0, 1501, 6), 50)
        np.testing.assert_array_equal(result.observation.time_s, times)
        assert len(result.prepared.segments) == 1
        assert len(result.prepared.segments[0].runs) == 1
        plots = view.plots["ratio"]
        for curve, expected in (
            (plots.baseline, result.baseline.fitted),
            (plots.corrected_line, result.baseline.corrected),
            (plots.detector_line, result.prepared.values),
            (plots.input_line, result.prepared.values),
        ):
            assert expected is not None
            x, y = curve.getData()
            # The second window follows a break at the end of the first.
            np.testing.assert_equal(
                x[:242], np.r_[times[:50], np.nan, times[50:], np.nan]
            )
            np.testing.assert_equal(y[:241], np.insert(expected, 50, np.nan))
        raw_time, raw_values = plots.raw_line.getData()
        clock = np.arange(0.0, 1861, 6)
        clock[60] = np.nan
        np.testing.assert_equal(raw_time, clock)
        np.testing.assert_allclose(
            raw_values, 0.8 + 0.04 * np.sin(2 * np.pi * clock / 240)
        )
        assert view.overlay is not None
        # Generic plot transformations can silently invalidate units and markers.
        for group in view.plots.values():
            for panel in group.panels:
                assert not panel.plotItem.menuEnabled()
                assert not panel.getViewBox().menuEnabled()
        for axis in (view.overlay.raw, view.overlay.corrected):
            assert not axis.plot.plotItem.menuEnabled()
            assert not any(box.menuEnabled() for box in axis.views)

        tree = view.explorer.rois
        tree.setCurrentItem(view.explorer.roi_items["R2"])
        # R2 has 19 recorded times without values between 12 and 14 min.
        x, y = plots.raw_line.getData()
        missing = (x > 720) & (x < 840)
        assert missing.sum() == 19
        assert np.isnan(y[missing]).all()
        missing_result = view.result
        assert missing_result is not None
        assert missing_result.peak.n_events is None
        assert all(p.window == "short" for p in plots.points)
        tree.setCurrentItem(view.explorer.roi_items["R3"])
        flat = view.result
        assert flat is not None
        assert flat.peak.n_events == 0
    finally:
        view.close()
