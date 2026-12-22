"""Cross-check the running Qt inspector against scripted project measurements."""

import csv
import os
import threading
import time
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from tests.desktop.exporting import finish_export
from tests.desktop.traces import create_segment_project, create_trace_project

from oscarkit import Draft, ExcludedTimeSpan, Project, ProjectMeasurement, Recording
from oscarkit.desktop.model import Request, SynchronousCompute
from oscarkit.desktop.segments import segment_guide
from oscarkit.settings import PlateauSettings, ReadoutSettings


def test_plateau_states_follow_measured_edges_not_the_viewport(tmp_path: Path) -> None:
    # Samples at 1 and 2 s rise from 0.5 to 1. The first crossing at
    # 1.5 s starts from unknown. Later unit steps cross at 4.75 and 6.75 s.
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6.QtCore import QEvent, QPoint, QPointF, Qt
    from PySide6.QtGui import QHelpEvent
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication, QToolTip

    from oscarkit.desktop import Inspector

    rec = Recording.from_arrays(
        range(9),
        {"a": {"R1": [0.5, 0.5, 1, 1, 1, 0, 0, 1, 1], "R2": [1] * 9}},
        recording_id="steps",
    )
    settings = ReadoutSettings(
        plateau=PlateauSettings(
            threshold_method="absolute", up_threshold=0.75, down_threshold=0.25
        )
    )
    project = Project.create(tmp_path / "states", Draft.start(rec, settings))
    app = QApplication.instance() or QApplication([])
    view = Inspector(SynchronousCompute())
    try:
        assert view.open_project(project.path)
        model = view.model
        assert model is not None
        view.show()
        view.resize(960, 620)
        view.view_menu.follow.trigger()
        view.time_axis.setXRange(-0.5, 8.5, padding=0)
        app.processEvents()
        plot = view.plots["a"]
        strip = plot.plateau
        assert strip.isHidden()
        assert plot.strip.isHidden()
        result = view.result
        assert result is not None
        action = view.view_menu.options["states"]
        assert action in view.view_menu.actions()
        assert action not in view.view_bar.actions()
        action.trigger()
        app.processEvents()
        assert strip.isVisible()
        assert view.result is result
        np.testing.assert_allclose(view.time_axis.viewRange()[0], [-0.5, 8.5])
        ((window,),) = strip.guides
        assert [
            (s.state, s.start_s, s.end_s, s.left_censored, s.right_censored)
            for s in window.states
        ] == [
            ("unknown", 0, 1.5, True, True),
            ("high", 1.5, 4.75, True, False),
            ("low", 4.75, 6.75, False, False),
            ("high", 6.75, 8, False, True),
        ]

        def x(t: float) -> int:
            return round(
                float(plot.corrected.getViewBox().mapViewToScene(QPointF(t, 0)).x())
            )

        mid = strip.height() // 2
        assert "Unknown · 0 s to 1.5 s" in strip.tip_at(x(1), mid)
        assert "Start uncertain" in strip.tip_at(x(1.5), 1)
        assert "State width · 2 s" in strip.tip_at(x(5), mid)
        assert "End uncertain" in strip.tip_at(x(7), mid)
        # The censored first crossing has two open ends. Only a measured
        # high-to-low transition connects the two levels through the middle.
        image = strip.grab().toImage().scaled(strip.size())
        background = image.pixelColor(x(3), mid)
        assert image.pixelColor(x(1.5), mid) == background
        assert image.pixelColor(x(4.75), mid) != background
        view.time_axis.setXRange(5, 6, padding=0)
        app.processEvents()
        assert "Low · 4.75 s to 6.75 s" in strip.tip_at(x(5.5), mid)
        assert "State width · 2 s" in strip.tip_at(x(5.5), mid)
        # Fit all changes the time underneath a stationary pointer.
        pos = QPoint(x(5.5), mid)
        event = QHelpEvent(QEvent.Type.ToolTip, pos, strip.mapToGlobal(pos))
        QApplication.sendEvent(strip, event)
        assert "Low · 4.75 s to 6.75 s" in QToolTip.text()
        QTest.keyClick(view, Qt.Key.Key_0, Qt.KeyboardModifier.ControlModifier)
        QTest.qWait(500)
        assert "Low · 4.75 s to 6.75 s" not in QToolTip.text()
        assert "High" in strip.tip_at(pos.x(), mid)
        model.select(roi_id="R2")
        app.processEvents()
        assert "Both ends uncertain" in strip.tip_at(x(5.5), mid)
        # Relative thresholds leave the flat control without states. This
        # differs from an explicitly measured unknown interval.
        base = model.draft.settings_file
        model.preview_settings(base.with_readout("a", ReadoutSettings()))
        assert not strip.guides[0][0].states
        assert "No plateau states" in strip.tip_at(x(5.5), mid)
        model.preview_settings(None)
        assert "High · 0 s to 8 s" in strip.tip_at(x(5.5), mid)
        action.trigger()
        assert strip.isHidden()
        assert not model.draft.dirty
    finally:
        view.close()


def test_bridge_requires_selected_neighbors_and_reasons_follow_samples(
    tmp_path: Path,
) -> None:
    # One exclusion joins index 4 to 7, but only the longer segment
    # after the gap is selected. The last sample lacks a right neighbor.
    rec = Recording.from_arrays(
        [0, 1, 2, 3, 4, 5, 6, 7, 11, 12, 13, 14, 15, 16, 17, 18],
        {"a": {"R1": np.arange(16)}},
        recording_id="edge",
    )
    draft = Draft.start(rec)
    base = draft.settings_file
    draft = draft.set_sample_exclusions(
        tuple(
            ExcludedTimeSpan(readout="a", start_s=t, end_s=t, reason=why)
            for t, why in ((5, "Flare"), (6, "Motion"), (18, "Last frame"))
        )
    )
    draft = draft.set_settings(
        replace(base, sampling=replace(base.sampling, bridge_max_s=3))
    )
    draft = draft.set_window(replace(draft.windows[0], start_s=3))
    result = draft.measure("W1", "R1", "a").result
    assert result is not None
    assert result.support.excluded_spans[0].bridgeable
    guide = segment_guide(draft, [result], "s")
    assert [(b.kind, b.start_s, b.end_s) for b in guide.intervals] == [
        ("window", 3, 18),
        ("run", 11, 17),
        ("excluded", 4, 7),
        ("excluded", 17, 18),
    ]
    assert "Flare" in guide.intervals[2].tip
    assert "Motion" in guide.intervals[2].tip
    assert "Motion" not in guide.samples[0].tip
    assert "Flare" not in guide.samples[1].tip
    assert "Last frame" in guide.samples[2].tip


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
            assert plots.strip.isHidden()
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
        assert not view.include_workbook.isChecked()
        view.include_workbook.trigger()
        view.choose_export()
        assert not view.include_workbook.isEnabled()
        assert choices == ["a (b)"]
        assert "R2" in view.export_progress.text()
        view.model.select(roi_id="R1")
        finish_export(view)

        csv_path = next(tmp_path.glob("*/features.csv"))
        assert csv_path.with_suffix(".xlsx").is_file()
        with csv_path.open(encoding="utf-8-sig") as stream:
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
        assert plots.strip.isHidden()
        view.view_menu.options["segments"].trigger()
        assert plots.strip.isVisible()
        assert any(
            b.kind == "run" and (b.start_s, b.end_s) == (60, 1500)
            for b in plots.support.intervals
        )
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
        assert (
            "0 events · 0 complete cycles · 0 crossing intervals" in view.summary.text()
        )
        assert "signal range at or below minimum" in view.summary.text()
    finally:
        view.close()


def test_overlay_tracks_support_and_clears_old_exclusions(tmp_path: Path) -> None:
    # Only R1's ratio has exclusions. Only intensity is missing at 564 s.
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6.QtCore import QEvent, QPoint, QPointF, Qt
    from PySide6.QtGui import QHelpEvent
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication, QToolTip

    from oscarkit.desktop import Inspector

    app = QApplication.instance() or QApplication([])
    project = create_segment_project(tmp_path / "project")
    view = Inspector(SynchronousCompute())
    try:
        assert view.open_project(project.path)
        model, overlay = view.model, view.overlay
        assert model is not None
        assert overlay is not None
        view.show()
        view.resize(960, 620)
        view.view_menu.follow.trigger()
        view.overlay_button.click()
        app.processEvents()
        strip = overlay.strip
        ratio = view.plots["ratio"]
        assert strip.isHidden()
        assert not overlay.excluded_samples[0].points().size
        assert "14 excluded" in view.summary.text()
        assert "need two adjacent cycles" in view.summary.text()
        initial, bounds = view.result, list(view.time_axis.viewRange()[0])
        for key in ("segments", "exclusions"):
            assert view.view_menu.options[key] not in view.view_bar.actions()
        view.view_menu.options["segments"].trigger()
        assert strip.isVisible()
        assert not overlay.excluded_samples[0].points().size
        view.view_menu.options["exclusions"].trigger()
        view.view_menu.options["segments"].trigger()
        view.point_toggle.click()
        assert strip.isHidden()
        assert not ratio.points
        assert overlay.excluded_samples[0].points().size == 14
        assert view.result is initial
        np.testing.assert_allclose(view.time_axis.viewRange()[0], bounds)
        assert not model.draft.dirty
        view.view_menu.options["segments"].trigger()
        view.point_toggle.click()
        assert strip.guides == (ratio.support, view.plots["intensity"].support)
        first, second = overlay.excluded_samples
        assert first.getViewBox() is overlay.raw.views[0]
        assert second.getViewBox() is overlay.raw.views[1]
        assert first.points().size == 14
        assert not second.points().size
        assert "Brief flare" in first.points()[0].data().tip
        assert "First frame after pause" in first.points()[3].data().tip
        assert "Movement" in first.points()[4].data().tip

        def position(t: float) -> int:
            return round(float(overlay.raw.views[0].mapViewToScene(QPointF(t, 0)).x()))

        point = QPoint(position(150), strip.height() // 4)
        event = QHelpEvent(QEvent.Type.ToolTip, point, strip.mapToGlobal(point))
        QApplication.sendEvent(strip, event)
        assert "Bridge · 138 s to 162 s" in QToolTip.text()
        assert "3 excluded samples" in QToolTip.text()
        assert "240 s total - 24 s bridged = 216 s observed" in QToolTip.text()
        QToolTip.hideText()
        assert "Segment break" in strip.tip_at(position(564), strip.height() - 1)
        assert "Segment 2" in strip.tip_at(position(564), 1)
        # Raw crosses carry hover text but leave window selection to the plot.
        view.view_menu.fit.trigger()
        model.select(window_id="W2")
        app.processEvents()
        dot = first.points()[0]
        first.hoverEvent(SimpleNamespace(exit=False, pos=dot.pos))
        assert "Brief flare" in overlay.raw.views[0].toolTip()
        plot = overlay.raw.plot
        pos = plot.mapFromScene(first.mapToScene(dot.pos()))
        QTest.mouseClick(plot.viewport(), Qt.MouseButton.LeftButton, pos=pos)
        assert model.selection.window_id == "W1"
        view.time_axis.setXRange(90, 200, padding=0)
        next(a for a in view.view_menu._units.actions() if a.data() == "min").trigger()
        app.processEvents()
        assert "Bridge · 2.3 min to 2.7 min" in strip.tip_at(position(150), 1)
        assert "4 min total - 0.4 min bridged = 3.6 min observed" in strip.tip_at(
            position(150), 1
        )

        # Dropping the bridge limit below 24 s splits the first segment.
        settings = model.draft.settings_file
        model.preview_settings(
            replace(settings, sampling=replace(settings.sampling, bridge_max_s=23))
        )
        assert "Excluded span" in strip.tip_at(position(150), 1)
        assert "4 of 4 segments selected" in view.summary.text()
        model.preview_settings(None)
        assert "Bridge" in strip.tip_at(position(150), 1)
        view._preview_bounds(90, 600)
        assert not first.points().size
        assert strip.isVisible()
        assert [
            (b.start_s, b.end_s) for b in strip.guides[0].intervals if b.kind == "run"
        ] == [(720, 1320)]
        model.trim(60, 660)
        assert first.points().size == 14
        # Keyboard navigation leaves the pointer on the old marker. Clear the
        # visible tooltip as well as the text for the next hover.
        app.processEvents()
        dot = first.points()[0]
        first.hoverEvent(SimpleNamespace(exit=False, pos=dot.pos))
        pos = plot.mapFromScene(first.mapToScene(dot.pos()))
        viewport = plot.viewport()
        event = QHelpEvent(QEvent.Type.ToolTip, pos, viewport.mapToGlobal(pos))
        QApplication.sendEvent(viewport, event)
        assert "Brief flare" in QToolTip.text()
        QTest.keyClick(view, Qt.Key.Key_Down, Qt.KeyboardModifier.ControlModifier)
        assert model.selection.roi_id == "R2"
        QTest.qWait(500)  # Qt delays hiding the tooltip.
        assert "Brief flare" not in QToolTip.text()
        # A gap separates the peak cycles. The plateau detector still has
        # one usable interval on the 120 s wave, below the requested two.
        details = view.summary.toolTip()
        assert "ROI R1" not in details
        heading, raw, spread, peak, plateau = details.split("\n\n")[0].splitlines()
        assert "ROI R2" in heading
        # Subtraction preserves the readout's ratio units.
        assert "Raw mean (ratio)" in raw
        assert "Corrected spread (ratio)" in spread
        assert "Signal range (ratio)" in spread
        assert "Peak" in peak
        assert "2 complete cycles" in peak
        assert "0 crossing intervals" in peak
        assert "break" in peak
        assert "Plateau" in plateau
        assert "1 crossing interval" in plateau
        assert "mean 2 min" in plateau
        assert "1 consecutive, 2 required" in plateau
        assert not first.points().size
        assert not any(b.kind == "bridge" for b in strip.guides[0].intervals)
        assert not model.draft.dirty
        model.select(roi_id="R1")
        view.view_menu.options["separate"].setChecked(True)
        view.view_menu.options["spectrum"].setChecked(True)
        app.processEvents()
        # At laptop size a wrapped toolbar and spectrum captions used to
        # squeeze the detector's time label underneath the spectrum.
        assert (
            overlay.detector.plot.geometry().bottom() < overlay.spectra[0].caption.y()
        )
        assert (
            overlay.spectra[0].caption.geometry().bottom() < overlay.spectra[0].plot.y()
        )
        assert view.height() == 620
        assert view.plot_area.verticalScrollBar().maximum() > 0
        view.resize(1480, 1000)
        app.processEvents()
        assert view.plot_area.verticalScrollBar().maximum() == 0
    finally:
        view.close()
