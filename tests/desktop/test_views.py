"""Cross-check the running Qt inspector against scripted project measurements."""

import os
import threading
import time

import numpy as np
import pytest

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
        view.recordings.setCurrentText("east")
        view.rois.setCurrentIndex(view.rois.findData("R3"))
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
        view.recordings.setCurrentText("west")
        waiting = view.compute.busy
        assert waiting
    finally:
        release.set()
        view.close()
        app.processEvents()
        assert not view._redraw.isActive()
    assert not view.compute.busy


def test_missing_channel_never_displays_another_roi() -> None:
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
    view = Inspector(SynchronousCompute())
    try:
        view._open(Draft.start(recording), None)
        view.readouts.setCurrentText("b")
        assert "Missing channel" in view.summary.text()
        plots = view.plots["b"]
        for panel in plots.panels:
            assert all(
                item.getData()[0] is None or not len(item.getData()[0])
                for item in panel.listDataItems()
            )
    finally:
        view.close()
