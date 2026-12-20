"""Measure inspector latency on disposable projects with known recording sizes.

Run from the checkout with uv run python -m tests.desktop.benchmark.
"""

import argparse
import gc
import json
import os
import platform
import sys
import tracemalloc
from collections.abc import Callable
from functools import partial
from importlib.metadata import version
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory
from time import perf_counter
from typing import override

import numpy as np
from PySide6.QtCore import QEvent, QEventLoop, QObject, Qt, QTimer
from PySide6.QtWidgets import QApplication, QDialogButtonBox, QWidget
from tests.manufactured import create_project

from oscarkit import Draft, Project, Recording, analyze
from oscarkit.desktop import Inspector
from oscarkit.desktop.jobs import BackgroundCompute, BackgroundExport
from oscarkit.desktop.model import InspectorModel, ModelEvent
from oscarkit.desktop.save import SaveDialog
from oscarkit.model import Window


def _time(operation: Callable[[], object]) -> float:
    start = perf_counter()
    operation()
    return 1000 * (perf_counter() - start)


def _recording(name: str, size: int, rois: int, readouts: int) -> Recording:
    time = np.arange(size, dtype=float)
    wave = np.sin(2 * np.pi * time / 60)
    return Recording.from_arrays(
        time,
        {
            f"signal{i}": {f"R{j}": 1 + j + i + wave for j in range(rois)}
            for i in range(readouts)
        },
        recording_id=name,
    )


def _large_project(root: Path) -> Project:
    # Fifty recordings, ten ROIs and two readouts give 1,000 observations.
    draft = Draft.start(_recording("trace0", 300, 10, 2))
    for i in range(1, 50):
        draft = draft.add_recording(_recording(f"trace{i}", 300, 10, 2))
    assert sum(1 for _ in draft.planned()) == 1000
    return Project.create(root / "large", draft)


class _Paint(QObject):
    """Observe actual viewport paints, including work queued after a result."""

    def __init__(self, view: Inspector) -> None:
        super().__init__(view)
        self.view = view
        self.first: float | None = None
        self.viewport = next(iter(view.plots.values())).corrected.viewport()
        self.viewport.installEventFilter(self)

    @override
    def eventFilter(self, watched: QObject, event: QEvent) -> bool:
        if event.type() == QEvent.Type.Paint and self.first is None:
            result = self.view.result
            if result is not None and not self.view._redraw.isActive():
                plots = self.view.plots[result.observation.key.readout]
                x, _ = plots.corrected_line.getData()
                if x is not None and np.isfinite(x).any():
                    # Stamp the end of the event, after Qt has painted the curve.
                    QTimer.singleShot(0, self._painted)
        return False

    def _painted(self) -> None:
        if self.first is None:
            self.first = perf_counter()


def _settle(view: Inspector, select: Callable[[], None]) -> tuple[float, float, float]:
    """Time selection through first paint, idle, and longest GUI heartbeat gap."""
    worker = view.compute
    assert isinstance(worker, BackgroundCompute)
    probe = _Paint(view)
    loop = QEventLoop()
    timer = QTimer()
    timer.setTimerType(Qt.TimerType.PreciseTimer)
    timer.setInterval(2)
    longest = 0.0
    previous: float

    def tick() -> None:
        nonlocal previous, longest
        now = perf_counter()
        longest = max(longest, now - previous)
        previous = now
        idle = not worker.busy and not view._redraw.isActive()
        if (idle and probe.first is not None) or now - start > 30:
            loop.quit()

    timer.timeout.connect(tick)
    start = previous = perf_counter()
    timer.start()
    select()
    loop.exec()
    timer.stop()
    probe.viewport.removeEventFilter(probe)
    probe.deleteLater()
    if worker.busy or view._redraw.isActive() or probe.first is None:
        raise RuntimeError("The selected measurement was not drawn within 30 s.")
    return (1000 * (probe.first - start), 1000 * (previous - start), 1000 * longest)


def _navigation(project: Project, count: int) -> dict[str, list[float]]:
    start = perf_counter()
    view = Inspector()
    view.show()
    view._open(project.draft, None)
    QApplication.processEvents()
    initial = 1000 * (perf_counter() - start)
    model = view.model
    assert model is not None
    try:
        # Start with an actual paint even when the first result is cached.
        _, _, initial_block = _settle(
            view, view.plots["ratio"].corrected.viewport().update
        )
        largest = max(project.draft.recordings, key=lambda r: len(r.rois))
        _, idle, largest_block = _settle(
            view, partial(model.select, recording_id=largest.recording.recording_id)
        )
        # Prime the other windows of both ROIs before alternating between them.
        _, _, prime_block = _settle(view, partial(model.select, roi_id="R2"))
        _settle(view, partial(model.select, roi_id="R1"))
        cached_events: list[ModelEvent] = []
        model.subscribe(cached_events.append)
        warm = []
        for i in range(count):
            roi = "R1" if i % 2 else "R2"
            first, _, _ = _settle(view, partial(model.select, roi_id=roi))
            warm.append(first)
        assert not any(e.completed is not None for e in cached_events)
    finally:
        view.close()

    # Only the diagonal pair is absent after the initial window and ROI finish.
    draft = Draft.start(
        _recording("single", 600, 2, 1),
        windows=(
            Window(window_id="first", start_s=0, end_s=299),
            Window(window_id="second", start_s=300, end_s=599),
        ),
    )
    single = Project.create(project.path.parent / "single", draft)
    cold = []
    blocks = [initial_block, largest_block, prime_block]
    for _ in range(count):
        view = Inspector()
        try:
            view._open(single.draft, None)
            view.show()
            model = view.model
            assert model is not None
            _, _, setup = _settle(
                view, view.plots["signal0"].corrected.viewport().update
            )
            blocks.append(setup)
            completions: list[ModelEvent] = []
            model.subscribe(completions.append)
            first, _, block = _settle(
                view, partial(model.select, window_id="second", roi_id="R1")
            )
            assert sum(e.completed is not None for e in completions) == 1
            cold.append(first)
            blocks.append(block)
        finally:
            view.close()
    return {
        "initial_raw": [initial],
        "largest_idle": [idle],
        "cached": warm,
        "one_new": cold,
        "longest_block": blocks,
    }


def _save_note(project: Project, note: str) -> tuple[float, float]:
    """Measure an accepted note save from button press to completion."""
    parent = QWidget()
    draft = project.draft.set_recording(include=True, notes=note)
    review = SaveDialog(parent, draft, project.path, project)
    review.setAttribute(Qt.WidgetAttribute.WA_DontShowOnScreen)
    timer = QTimer()
    timer.setTimerType(Qt.TimerType.PreciseTimer)
    timer.setInterval(2)
    ticks: list[float] = []

    def start() -> None:
        ticks.append(perf_counter())
        timer.start()
        review.buttons.button(QDialogButtonBox.StandardButton.Save).click()

    timer.timeout.connect(lambda: ticks.append(perf_counter()))
    QTimer.singleShot(0, start)
    saved = review.save()
    ticks.append(perf_counter())
    timer.stop()
    if saved is None or saved.draft.current.notes != note:
        raise RuntimeError("The recording note was not saved.")
    return 1000 * (ticks[-1] - ticks[0]), 1000 * max(np.diff(ticks))


def _export(project: Project, folder: Path) -> tuple[float, float]:
    """Measure one serial project export on the desktop worker."""
    model = InspectorModel(project.draft, project)
    loop = QEventLoop()
    worker = BackgroundExport(loop)
    timer = QTimer()
    timer.setTimerType(Qt.TimerType.PreciseTimer)
    timer.setInterval(2)
    ticks: list[float] = []
    errors: list[str] = []

    def done(label: str, path: Path | None, error: str) -> None:
        if error:
            errors.append(error)
        loop.quit()

    worker.finished.connect(done)
    timer.timeout.connect(lambda: ticks.append(perf_counter()))
    ticks.append(perf_counter())
    timer.start()
    worker.start(model.export_request(), folder)
    loop.exec()
    ticks.append(perf_counter())
    timer.stop()
    if errors:
        raise RuntimeError(errors[0])
    return 1000 * (ticks[-1] - ticks[0]), 1000 * max(np.diff(ticks))


def _retention(project: Project) -> dict[str, int]:
    """Count retained work after visiting every recording on the calling thread."""
    names = [entry.recording.recording_id for entry in project.draft.recordings]
    draft = project.draft.select_recording(names[0])
    # Start after input creation and run separately from latency trials.
    gc.collect()
    tracemalloc.start()
    try:
        model = InspectorModel(draft, project)
        requests = 0
        for name in names:
            model.select(recording_id=name)
            requests += len(model.wanted())
        gc.collect()
        retained, peak = tracemalloc.get_traced_memory()
        return {
            "requested": requests,
            "current": len(model.wanted()),
            "retained": model.cached_count,
            "traced_bytes": retained,
            "peak_traced_bytes": peak,
        }
    finally:
        tracemalloc.stop()


def main() -> None:
    """Print timings and versions without source paths or personal identifiers."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=int, default=3)
    parser.add_argument("--navigation-only", action="store_true")
    args = parser.parse_args()
    if args.samples < 1:
        parser.error("--samples must be positive")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    app = QApplication([])
    samples = args.samples
    retention = None
    with TemporaryDirectory() as directory:
        root = Path(directory)
        small = create_project(root)
        timings = _navigation(small, samples)
        if not args.navigation_only:
            for size in (300, 20_000):
                obs = _recording("one", size, 1, 1).observation("R0", "signal0")
                timings[f"analyze_{size}"] = [
                    _time(partial(analyze, obs)) for _ in range(samples)
                ]
            big = _large_project(root)
            timings["open_50"] = [
                _time(lambda: Project.open(big.path)) for _ in range(samples)
            ]
            saves = [_save_note(big, f"Trial {i}") for i in range(samples)]
            timings["save_50"] = [duration for duration, _ in saves]
            timings["save_longest_block"] = [gap for _, gap in saves]
            exports = [_export(big, root / "exports") for _ in range(samples)]
            timings["export_1000"] = [duration for duration, _ in exports]
            timings["export_longest_block"] = [gap for _, gap in exports]
            retention = _retention(big)
    report = {
        "platform": platform.platform(),
        "python": platform.python_version(),
        "qt_platform": app.platformName(),
        "versions": {
            k: version(k)
            for k in ("oscarkit", "numpy", "scipy", "PySide6", "pyqtgraph")
        },
        "milliseconds": {
            k: [round(v, 2) for v in values] for k, values in timings.items()
        },
        "median_ms": {k: round(median(values), 2) for k, values in timings.items()},
        "max_block_ms": round(
            max(
                timings["longest_block"]
                + timings.get("save_longest_block", [])
                + timings.get("export_longest_block", [])
            ),
            2,
        ),
    }
    if retention is not None:
        report["trace_cache"] = retention
    sys.stdout.write(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
