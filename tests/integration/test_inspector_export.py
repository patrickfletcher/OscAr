"""Match the inspector's plotted samples and events to a script and its export."""

import csv
import json
import os
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from tests.desktop.exporting import finish_export
from tests.desktop.traces import create_segment_project

from oscarkit import (
    Draft,
    Project,
    Recording,
    analyze,
    create_example,
    export_results,
    load_settings,
    read_csv,
)
from oscarkit.io import ColumnMapping, load_column_mapping


def test_inspector_corrects_a_saved_interval_through_export(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # A unit cosine sampled at 1 Hz with four samples per cycle has mean square 1/2.
    # The old grid mixed adjacent values, reducing this power.
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets as W
    from tests.desktop.saving import confirm_save

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.model import SynchronousCompute
    from oscarkit.desktop.sources import SamplingIntervalDialog

    t = np.arange(600.0)
    y = np.tile([1, 0, -1, 0], 150)
    rec = Recording.from_arrays(t, {"light": {"R1": y}}, recording_id="clock")
    previous = replace(
        rec.timebase, sampling_interval_s=1.002, uses_rounded_interval=True
    )
    path = Project.create(
        tmp_path / "project", Draft.start(replace(rec, timebase=previous))
    ).path
    app = W.QApplication.instance() or W.QApplication([])
    view = Inspector(SynchronousCompute())
    accept = False

    def choose(dialog: SamplingIntervalDialog) -> int:
        assert "1.0 s" in dialog.estimated.text()
        assert dialog.estimated.isChecked()
        if accept:
            dialog.accept()
        else:
            dialog.reject()
        return dialog.result()

    monkeypatch.setattr(SamplingIntervalDialog, "exec", choose)
    monkeypatch.setattr(
        W.QMessageBox, "question", lambda *_: W.QMessageBox.StandardButton.Discard
    )
    try:
        assert view.open_project(path)
        view.show()
        view.view_menu.options["spectrum"].setChecked(True)
        app.processEvents()
        assert "Check sampling interval · 1.002 s" in view.interval_button.text()
        original = view.result
        assert original is not None
        assert original.spectrum.n_filled == 596
        view.interval_button.click()
        canceled = view.draft
        assert canceled is not None
        assert not canceled.dirty
        accept = True
        view.interval_action.trigger()
        app.processEvents()
        assert view.draft is not None
        assert view.draft.dirty
        assert not view.export_action.isEnabled()
        assert view.draft.recording == rec
        assert "Earlier sampling intervals" not in view.statusBar().currentMessage()
        assert view.result is not None
        spec = view.result.spectrum
        assert (spec.sampling_interval_s, spec.n_grid, spec.n_filled) == (1, 600, 0)
        assert spec.total_power == pytest.approx(0.5, abs=1e-12)
        spectrum = view.plots["light"].spectrum
        assert spectrum is not None
        for action in view.view_menu._units.actions():
            if action.data() == "s":
                action.trigger()
        np.testing.assert_array_equal(spectrum.curve.xData, spec.frequency_hz)
        np.testing.assert_array_equal(spectrum.curve.yData, spec.psd)
        view.undo_action.trigger()
        assert view.result == original
        view.redo_action.trigger()
        confirm_save()
        assert view.save_project()
        assert view.open_project(path)
        assert view.result is not None
        assert view.result.spectrum == spec
        assert "Check" not in view.interval_button.text()
        folder = Project.open(path).export(tmp_path / "output")
        with (folder / "features.csv").open(encoding="utf-8-sig") as stream:
            (row,) = csv.DictReader(stream)
        assert float(row["spectrum_sampling_interval_s"]) == 1
        assert int(row["spectrum_n_filled"]) == 0
        assert float(row["spectrum_total_power"]) == pytest.approx(0.5)
        manifest = json.loads((folder / "manifest.json").read_bytes())
        assert manifest["observations"][0]["sampling_interval_s"] == 1
    finally:
        view.close()


def test_plateau_display_matches_export_across_interruptions(tmp_path: Path) -> None:
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.model import SynchronousCompute

    # R1's ratio crosses up at 120 s and stays high on both sides of a
    # 24 s bridge. The intensity alone has a missing sample at 564 s.
    project = create_segment_project(tmp_path / "interrupted")
    folder = project.export(tmp_path / "results")
    with (folder / "states.csv").open(encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream))
    app = QApplication.instance() or QApplication([])
    view = Inspector(SynchronousCompute())
    try:
        assert view.open_project(project.path)
        view.show()
        view.view_menu.options["states"].setChecked(True)
        app.processEvents()
        for key, plots in view.plots.items():
            assert plots.plateau.isVisible()
            (windows,) = plots.plateau.guides
            expected = [
                (
                    r["window_id"],
                    int(r["segment"]),
                    r["state"],
                    float(r["start_s"]),
                    float(r["end_s"]),
                    r["left_censored"] == "true",
                    r["right_censored"] == "true",
                )
                for r in rows
                if r["roi_id"] == "R1" and r["readout_key"] == key
            ]
            assert [
                (
                    w.key.window_id,
                    s.segment,
                    s.state,
                    s.start_s,
                    s.end_s,
                    s.left_censored,
                    s.right_censored,
                )
                for w in windows
                for s in w.states
            ] == expected

        ratio, intensity = (view.plots[k].states for k in ("ratio", "intensity"))
        before, after = ratio[0].states[2:4]
        assert before.state == after.state == "high"
        assert before.right_censored
        assert after.left_censored
        assert (before.start_s, before.end_s, after.start_s) == (120, 138, 162)
        assert any(s.start_s < 564 < s.end_s for s in ratio[0].states)
        assert not any(s.start_s < 564 < s.end_s for s in intensity[0].states)

        view.view_menu.options["events"].setChecked(False)
        view.view_menu.options["separate"].setChecked(True)
        view.overlay_button.click()
        app.processEvents()
        overlay = view.overlay
        assert overlay is not None
        assert overlay.plateau.isVisible()
        assert overlay.plateau.guides == (ratio, intensity)
        assert overlay.detector.plot.height() >= 128
        assert "<br>" in overlay.corrected.plot.getAxis("right").labelText
        assert overlay.detector.plot.geometry().bottom() < overlay.plateau.y()
        assert all(not source.points for source in view.plots.values())
        assert view.draft is not None
        assert not view.draft.dirty
        view._preview_bounds(90, 600)
        assert overlay.plateau.guides == (ratio[1:], intensity[1:])
        assert view.model is not None
        view.model.trim(60, 660)
        assert overlay.plateau.guides == (ratio, intensity)
        view.model.select(roi_id="R2")
        assert all(w.key.roi_id == "R2" for g in overlay.plateau.guides for w in g)
    finally:
        view.close()


def test_segments_match_native_runs_and_exclusion_records(tmp_path: Path) -> None:
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.model import SynchronousCompute

    # W1 starts at index 10. Eight missing clock ticks after 300 s put
    # 354 s at index 51. A 24 s bridge joins the runs on either side
    # of samples 24 to 26. The exclusion at 450 to 504 s is too wide to join.
    project = create_segment_project(tmp_path / "project")
    out = project.export(tmp_path / "results")
    manifest = json.loads((out / "manifest.json").read_bytes())
    with (out / "segments.csv").open(encoding="utf-8-sig") as source:
        rows = list(csv.DictReader(source))
    QApplication.instance() or QApplication([])
    view = Inspector(SynchronousCompute())
    try:
        assert view.open_project(project.path)
        view.view_menu.options["exclusions"].trigger()
        view.view_menu.options["segments"].trigger()
        plots = view.plots["ratio"]
        assert "14 excluded" in view.summary.text()
        assert view.result is not None
        assert view.result.observation.sample_offset == 10
        for key, group in view.plots.items():
            intervals = group.support.intervals
            expected = []
            for row in rows:
                if (
                    row["readout_key"] != key
                    or row["roi_id"] != "R1"
                    or row["detector"] != "peak"
                ):
                    continue
                clock = project.draft.recording.timebase.time_s
                for start, stop in json.loads(row["runs"]):
                    expected.append((clock[start], clock[stop - 1]))
            assert [
                (b.start_s, b.end_s) for b in intervals if b.kind == "run"
            ] == expected
        assert [
            (b.start_s, b.end_s) for b in plots.support.intervals if b.kind == "run"
        ] == [(60, 138), (162, 300), (360, 444), (510, 660), (720, 1320)]
        assert [
            (b.start_s, b.end_s)
            for b in view.plots["intensity"].support.intervals
            if b.kind == "break"
        ] == [(300, 354), (558, 570)]
        observation = next(
            r
            for r in manifest["observations"]
            if r["observation"]
            == {
                "recording_id": "interruptions",
                "window_id": "W1",
                "roi_id": "R1",
                "readout_key": "ratio",
            }
        )
        assert observation["excluded_sample_ranges"] == [[24, 27], [51, 52], [67, 77]]
        spans = [
            (b.start_s, b.end_s, b.kind == "bridge")
            for b in plots.support.intervals
            if b.kind in ("bridge", "excluded")
        ]
        assert spans == [(138, 162, True), (300, 360, False), (444, 510, False)]
        assert spans == [
            (s["start_s"], s["end_s"], s["bridgeable"])
            for s in observation["excluded_spans"]
        ]
        # These are the recorded values. Neither the bridge nor the crosses
        # may create detector values in the excluded interval.
        times, values = plots.excluded_samples.getData()
        np.testing.assert_array_equal(times, [144, 150, 156, 354, *range(450, 505, 6)])
        np.testing.assert_allclose(values, 0.8 + 0.04 * np.sin(2 * np.pi * times / 120))
        x, y = plots.input_line.getData()
        assert not np.isin(x[np.isfinite(y)], times).any()
        assert "216 s observed" in plots.support.intervals[1].tip
    finally:
        view.close()


def test_loaded_fixed_cutoff_uses_the_returned_detector_line(tmp_path: Path) -> None:
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.model import SynchronousCompute

    folder = create_example(tmp_path / "starter")
    settings_file = tmp_path / "fixed.toml"
    settings_file.write_text(
        "[readouts.ratio.detector_input]\nlowpass_cutoff_hz = 0.01\n",
        encoding="utf-8",
    )
    settings = load_settings(settings_file)
    app = QApplication.instance() or QApplication([])
    view = Inspector(SynchronousCompute())
    try:
        assert view.open_path(
            folder / "recording.xlsx",
            load_column_mapping(folder / "mapping.toml"),
            settings_file,
        )
        app.processEvents()
        # The starter's clock is in minutes. The stored 0.01 Hz is 0.6 cycles/min.
        assert "0.6 cycles/min" in view.summary.text()
        for action in view.view_menu._units.actions():
            if action.data() == "s":
                action.trigger()
        assert "0.01 Hz" in view.summary.text()
        assert view.result is not None
        direct = analyze(view.result.observation, settings.for_readout("ratio"))
        assert direct == view.result
        plots = view.plots["ratio"]
        # The first result spans just the twelve samples before the mark.
        lines = [
            plots.corrected_line.getData()[1][:12],
            plots.detector_line.getData()[1][:12],
        ]
        np.testing.assert_array_equal(lines[0], direct.baseline.corrected)
        np.testing.assert_allclose(lines[1], direct.prepared.values)
        assert not np.allclose(lines[0], lines[1])
        output = export_results(direct, tmp_path / "export")
        row = json.loads((output / "manifest.json").read_bytes())["observations"][0]
        assert row["support_segments"][0]["filter_grid"]["status"] == "ok"
    finally:
        view.close()


@pytest.mark.parametrize("filename", ["recording.xlsx", "original.xls"])
def test_plotted_event_matches_export_and_failed_rerun_clears_view(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, filename: str
) -> None:
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.model import SynchronousCompute

    app = QApplication.instance() or QApplication([])
    folder = create_example(tmp_path / "starter")
    if filename == "original.xls":
        subprocess.run(
            [
                sys.executable,
                str(Path(__file__).parents[1] / "make_original_example.py"),
                str(folder),
            ],
            check=True,
        )
    measured = subprocess.run(
        [sys.executable, "-I", str(folder / "measure.py"), filename],
        cwd=tmp_path,
        check=True,
        capture_output=True,
        text=True,
    )
    script_export = Path(measured.stdout.strip())
    view = Inspector(SynchronousCompute())
    try:
        assert view.open_path(
            folder / filename,
            load_column_mapping(folder / "mapping.toml"),
            load_settings(folder / "settings.toml"),
        )
        view.show()
        app.processEvents()
        view.explorer.windows.setCurrentRow(1)
        initial = view.result
        assert initial is not None
        with (script_export / "events.csv").open(
            newline="", encoding="utf-8"
        ) as stream:
            rows = [r for r in csv.DictReader(stream) if r["roi_id"] == "R1"]
        gui_folder = tmp_path / "inspector-export"
        monkeypatch.setattr(
            "PySide6.QtWidgets.QFileDialog.getExistingDirectory",
            lambda *_: str(gui_folder),
        )
        view.choose_export()
        finish_export(view)
        (gui_run,) = gui_folder.iterdir()
        with (gui_run / "events.csv").open(newline="", encoding="utf-8") as stream:
            assert list(csv.DictReader(stream)) == [
                r for r in rows if r["window_id"] == "W2"
            ]
        rows = [row for row in rows if row["detector"] == "peak"]
        for kind in ("up", "down"):
            view.view_menu.options[kind].setChecked(True)
        xs, ys = view.plots["ratio"].markers.getData()
        np.testing.assert_allclose(
            xs, [float(row["time_s"]) for row in rows], atol=1e-9
        )
        np.testing.assert_allclose(
            ys, [float(row["value"]) for row in rows], atol=1e-12
        )
        assert [
            (p.window, p.event.kind, p.event.sample) for p in view.plots["ratio"].points
        ] == [(r["window_id"], r["kind"], int(r["sample_index"])) for r in rows]
        # The second pulse in the starter peaks at sample 12. Its fall
        # reaches the reversal threshold two 15 s samples later.
        row = next(
            r for r in rows if r["kind"] == "maximum" and float(r["time_s"]) == 195
        )
        assert row["window_id"] == "W2"
        assert int(row["sample_index"]) == 12
        assert float(row["value"]) == 7
        assert float(row["confirmed_s"]) == 225
        assert next(
            p.event
            for p in view.plots["ratio"].points
            if p.event.kind == "maximum" and p.event.time_s == 195
        ).censored
        intact = next(
            r for r in rows if r["kind"] == "maximum" and float(r["time_s"]) == 315
        )
        assert int(intact["sample_index"]) == 20
        assert float(intact["confirmed_s"]) == 345
        for action in view.view_menu._units.actions():
            if action.data() == "s":
                action.trigger()
        point = next(
            p
            for p in view.plots["ratio"].points
            if p.event.kind == "maximum" and p.event.time_s == 195
        )
        for label in ("Sample 12", "Time 195 s", "Value 7 ratio", "Confirmed at 225 s"):
            assert label in point.tooltip
        view.explorer.rois.setCurrentItem(view.explorer.roi_items["R2"])
        control = view.result
        assert control is not None
        assert control.peak.status == "below_minimum_range"
        assert len(view.plots["ratio"].markers.points()) == 0
        assert view.export_action.isEnabled()
        view.explorer.rois.setCurrentItem(view.explorer.roi_items["R1"])

        def fail(*args: object, **kwargs: object) -> None:
            raise ValueError("test rerun failed")

        monkeypatch.setattr("oscarkit.session.analyze", fail)
        view.baselines["ratio"].actions()[1].trigger()
        assert view.result is None
        assert len(view.plots["ratio"].markers.points()) == 0
        assert not view.export_action.isEnabled()
        assert "test rerun failed" in view.summary.text()
        plots = view.plots["ratio"]
        assert plots.corrected_line.getData()[0] is None
        assert plots.input_line.getData()[0] is None
        raw = plots.raw_line
        times, values = raw.getData()
        assert view.recording is not None
        np.testing.assert_array_equal(times, view.recording.timebase.time_s)
        np.testing.assert_array_equal(
            values, view.recording.channel_values("ratio", "R1")
        )
        # The W2 grip at 195 s cannot stand in for the protocol mark.
        assert [
            mark.value()
            for mark in plots.guides.marks
            if mark.isVisible() and mark in plots.raw.items()
        ] == [195.0]
    finally:
        view.baselines["ratio"].actions()[0].trigger()
        view.close()


@pytest.mark.parametrize("fractional", [False, True])
def test_reopened_project_draws_and_exports_the_two_segments(
    tmp_path: Path, *, fractional: bool
) -> None:
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.model import SynchronousCompute

    times = [0, 15, 30, 45, 60, 150, 165, 180, 195, 210]
    csv_path = tmp_path / "pulses.csv"
    with csv_path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["Time", "Ratio"])
        writer.writerows(zip(times, [4, 0, 4, 0, 4] * 2, strict=True))
    mapping = ColumnMapping(
        header=True,
        time_column="Time",
        time_unit="s",
        channels={"ratio": {"R1": "Ratio"}},
    )
    rec = read_csv(csv_path, mapping, recording_id="pulses").recording
    settings_file = tmp_path / "settings.toml"
    settings_text = '[project.support]\npolicy = "all_segments"\n'
    settings_text += "[readouts.ratio.baseline]\n" + (
        'fit = {method="polynomial", degree=0}\ncorrection="fractional"\n'
        if fractional
        else 'correction = "none"\n'
    )
    settings_file.write_text(settings_text, encoding="utf-8")
    project = Project.create(
        tmp_path / "saved",
        Draft.start(rec, load_settings(settings_file)),
    )
    app = QApplication.instance() or QApplication([])
    view = Inspector(SynchronousCompute())
    try:
        assert view.open_project(project.path)
        app.processEvents()
        result = view.result
        assert result is not None
        plots = view.plots["ratio"]
        lines = [plots.corrected_line.getData(), plots.input_line.getData()]
        # One explicit line break between the two five-sample segments.
        for clock, values in lines:
            np.testing.assert_equal(
                clock, np.insert(np.array(times, dtype=float), 5, np.nan)
            )
            assert np.isnan(values[5])
        if fractional:
            expected = (np.array([4, 0, 4, 0, 4]) - 2.4) / 2.4
            assert (
                view.baselines["ratio"].checkedAction().data()
                == load_settings(settings_file).for_readout("ratio").baseline
            )
            assert (
                view.plots["ratio"].corrected.getAxis("left").labelText.endswith("(1)")
            )
            np.testing.assert_allclose(
                lines[0][1], np.insert(np.tile(expected, 2), 5, np.nan)
            )
            np.testing.assert_allclose(lines[1][1][:5], expected)
        assert result.peak.n_cycles == 2
        assert result.peak.timing.crossing_to_crossing_mean_s is None
        output = export_results(result, tmp_path / "exports")
        manifest = json.loads((output / "manifest.json").read_text())["observations"][0]
        assert manifest["settings"]["support"]["policy"] == "all_segments"
        assert manifest["reference_segment"] == 0
        assert manifest["support_slice"] == [0, 5]
        assert [s["sample_slice"] for s in manifest["support_segments"]] == [
            [0, 5],
            [5, 10],
        ]
        with (output / "events.csv").open(newline="") as stream:
            peaks = [
                (int(r["segment"]), int(r["sample_index"]))
                for r in csv.DictReader(stream)
                if r["detector"] == "peak"
                and r["kind"] == "maximum"
                and r["censored"] == "false"
            ]
        assert peaks == [(0, 2), (1, 7)]
    finally:
        view.close()
