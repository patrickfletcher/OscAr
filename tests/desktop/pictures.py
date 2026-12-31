"""Redraw the pictures in the guides from manufactured recordings.

Run uv run python -m tests.desktop.pictures from the checkout. The script
opens the inspector out of sight, follows the steps in the guides and writes
to docs/images. On Windows set QT_QPA_PLATFORM to windows:darkmode=0 and
QT_SCALE_FACTOR to 1.25 first. Look at each picture before committing it.
"""

import argparse
from collections.abc import Callable
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
from types import SimpleNamespace

import numpy as np
from numpy.typing import NDArray

from oscarkit import Draft, Project, Recording, analyze, create_example, load_settings
from oscarkit.desktop.feature_sets import Feature
from oscarkit.desktop.style import PlotStyle
from oscarkit.io import load_column_mapping
from oscarkit.model import Observation, ProtocolMark
from oscarkit.settings import (
    DetectorInputSettings,
    PlateauSettings,
    ReadoutSettings,
)

type Floats = NDArray[np.float64]

IMAGES = Path(__file__).resolve().parents[2] / "docs" / "images"
STEP_S = 3.0
SAMPLES = 200  # In each window of the demo project.
CONDITIONS = ("Control", "Drug", "Washout")


def _pulses(t: Floats, period: float, start: float) -> Floats:
    """Rise quickly and decay slowly, with a peak of one."""
    phase = np.mod(t - start, period) / period
    shape = (1 - np.exp(-phase / 0.05)) * np.exp(-phase / 0.22)
    return np.asarray(shape / shape.max(), dtype=np.float64)


def create_demo_project(path: Path) -> Project:
    """Give each donor ROIs that pulse, one that only changes level and one quiet."""
    rng = np.random.default_rng(20261230)
    window = np.arange(SAMPLES, dtype=np.float64) * STEP_S
    recordings = []
    for donor in range(3):
        signals = {}
        for roi in range(6):
            parts = []
            for period, height, level in (
                (118, 0.30, 0.0),
                (64, 0.42, 0.10),
                (112, 0.29, 0.02),
            ):
                pulse = roi < 4
                period_s = period * (1 + 0.06 * roi - 0.05 * donor)
                wave = height * (1 - 0.08 * roi) * _pulses(window, period_s, 9.0 * roi)
                shift = level * (2.2 if roi == 4 else 0.4)
                parts.append(0.8 + 0.05 * roi + shift + wave * pulse)
            values = np.concatenate(parts)
            signals[f"R{roi + 1}"] = values + rng.normal(0, 0.008, values.size)
        recordings.append(
            Recording.from_arrays(
                np.arange(3 * SAMPLES) * STEP_S,
                {"ratio": signals},
                recording_id=f"Recording {donor + 1}",
                units={"ratio": "ratio"},
                sampling_interval_s=STEP_S,
                marks=tuple(
                    ProtocolMark(
                        source_row=2 + i * SAMPLES,
                        time_s=i * SAMPLES * STEP_S,
                        label=name,
                    )
                    for i, name in enumerate(CONDITIONS)
                    if i
                ),
            )
        )
    settings = ReadoutSettings(
        detector_input=DetectorInputSettings(minimum_range=0.1, lowpass_cutoff_hz=0.06)
    )
    draft = Draft.start(
        recordings[0],
        settings,
        additional_recordings=tuple(recordings[1:]),
        metadata_fields=("donor",),
    )
    for donor, rec in enumerate(recordings):
        draft = draft.select_recording(rec.recording_id)
        for item, name in zip(draft.current.windows, CONDITIONS, strict=True):
            draft = draft.set_window(replace(item, condition=name))
        draft = draft.set_recording(
            include=True, notes="", metadata={"donor": f"D{donor + 1}"}
        )
    return Project.create(path, draft.select_recording(recordings[0].recording_id))


def create_readout_project(path: Path) -> Project:
    """Pair fast calcium events with a slower ATP/ADP wave that lags behind them."""
    rng = np.random.default_rng(20261231)
    calcium, energy = {}, {}
    for roi in range(4):
        # Accumulate the phase so that neither signal jumps when the period changes.
        period = np.repeat([150.0, 92.0], SAMPLES) * (1 + 0.05 * roi)
        phase = np.cumsum(STEP_S / period) + 0.7 - 0.1 * roi
        event = np.mod(phase, 1)
        event = (1 - np.exp(-event / 0.02)) * np.exp(-event / 0.09)
        lag = 2 * np.pi * (phase - 0.38)
        wave = 0.5 + 0.5 * np.cos(lag - 0.35 * np.sin(lag))
        name = f"R{roi + 1}"
        calcium[name] = 0.8 + 0.6 * event + rng.normal(0, 0.006, event.size)
        energy[name] = 2.4 + 0.5 * wave + rng.normal(0, 0.008, wave.size)
    recording = Recording.from_arrays(
        np.arange(2 * SAMPLES) * STEP_S,
        {"calcium": calcium, "ATP/ADP": energy},
        recording_id="Recording 1",
        units={"calcium": "ratio", "ATP/ADP": "ratio"},
        sampling_interval_s=STEP_S,
        marks=(ProtocolMark(source_row=2, time_s=SAMPLES * STEP_S, label="Drug"),),
    )
    draft = Draft.start(
        recording,
        ReadoutSettings(detector_input=DetectorInputSettings(minimum_range=0.1)),
    )
    for item, name in zip(draft.current.windows, CONDITIONS[:2], strict=True):
        draft = draft.set_window(replace(item, condition=name))
    return Project.create(path, draft)


def _svg_text(x: float, y: float, text: str, extra: str = "") -> str:
    return f'<text x="{x:.1f}" y="{y:.1f}" {extra}>{text}</text>'


def draw_cycles() -> str:
    """Label complete cycles with the events and measures the library returns."""
    style = PlotStyle()
    t = np.arange(0, 170.5, 0.5)
    y = 1 + 1.4 * _pulses(t, 56, 26)
    kernel = np.hanning(15)
    y = np.convolve(np.pad(y, 7, mode="edge"), kernel / kernel.sum(), mode="valid")
    settings = ReadoutSettings(
        plateau=PlateauSettings(up_threshold=0.5, down_threshold=0.4)
    )
    trace = Observation.from_arrays(t, y, sampling_interval_s=0.5, unit="ratio")
    result = analyze(trace, settings)
    events = result.peak.events
    peaks = [e for e in events if e.kind == "maximum" and not e.censored]
    troughs = [e for e in events if e.kind == "minimum" and not e.censored]
    rises = [e for e in events if e.kind == "up"]
    falls = [e for e in events if e.kind == "down"]
    left, right, top, bottom = 70.0, 850.0, 70.0, 300.0
    low, high = float(y.min()), float(y.max())

    def px(time_s: float) -> float:
        return left + (right - left) * time_s / float(t[-1])

    def py(value: float) -> float:
        return bottom - (bottom - top) * (value - low) / (high - low)

    def span(x1: float, x2: float, at: float, text: str) -> list[str]:
        return [
            f'<path class="dim" d="M{x1:.1f} {at - 5}V{at + 5}M{x2:.1f} {at - 5}'
            f'V{at + 5}M{x1:.1f} {at}H{x2:.1f}"/>',
            _svg_text((x1 + x2) / 2, at - 8, text, 'text-anchor="middle"'),
        ]

    path = "M" + "L".join(f"{px(a):.1f} {py(b):.1f}" for a, b in zip(t, y, strict=True))
    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 470" '
        'font-family="Segoe UI, Helvetica, Arial, sans-serif" font-size="15">',
        "<title>What the detectors measure on two pulses</title>",
        f"<style>text{{fill:{style.foreground}}}.dim{{stroke:{style.foreground};"
        "stroke-width:1.3;fill:none}.quiet{stroke:"
        f"{style.context};stroke-width:1.2;stroke-dasharray:4 4;fill:none}}</style>",
        '<rect width="900" height="470" rx="12" fill="#ffffff"/>',
        f'<path d="{path}" fill="none" stroke="{style.readouts[0]}" '
        'stroke-width="3" stroke-linejoin="round"/>',
    ]
    for e in peaks:
        x, v = px(e.time_s), py(e.value)
        out.append(
            f'<path d="M{x - 8:.1f} {v - 6:.1f}h16l-8 -14z" fill="{style.peak}"/>'
        )
    for e in troughs:
        x, v = px(e.time_s), py(e.value)
        out.append(
            f'<path d="M{x - 8:.1f} {v + 6:.1f}h16l-8 14z" fill="{style.peak}"/>'
        )
    for e in rises:
        x, v = px(e.time_s), py(e.value)
        out.append(
            f'<rect x="{x - 6:.1f}" y="{v - 6:.1f}" width="12" height="12" '
            f'fill="{style.peak}"/>'
        )
    for e in falls:
        out.append(
            f'<circle cx="{px(e.time_s):.1f}" cy="{py(e.value):.1f}" r="6.5" '
            f'fill="{style.peak}"/>'
        )
    first, second = rises[0], rises[1]
    for e in (first, second):
        out.append(
            f'<path class="quiet" d="M{px(e.time_s):.1f} {py(e.value):.1f}V40"/>'
        )
    out += span(px(first.time_s), px(second.time_s), 40, "crossing interval")
    cycle = result.peak.cycles[1]
    x = px(troughs[2].time_s) - 20
    assert cycle.amplitude is not None
    crest = py(peaks[1].value)
    level = py(peaks[1].value - cycle.amplitude)
    out += [
        f'<path class="quiet" d="M{px(peaks[1].time_s):.1f} {crest:.1f}H{x + 8:.1f}"/>',
        f'<path class="dim" d="M{x - 5:.1f} {crest:.1f}h10M{x - 5:.1f} {level:.1f}h10'
        f'M{x:.1f} {crest:.1f}V{level:.1f}"/>',
        _svg_text(x - 10, (crest + level) / 2, "amplitude", 'text-anchor="end"'),
        _svg_text(px(peaks[0].time_s) + 14, py(peaks[0].value) - 4, "peak"),
        _svg_text(px(troughs[1].time_s), bottom + 40, "trough", 'text-anchor="middle"'),
        _svg_text(
            px(first.time_s) - 14,
            py(first.value) + 5,
            "upward crossing",
            'text-anchor="end"',
        ),
        _svg_text(
            px(falls[0].time_s) + 14, py(falls[0].value) + 5, "downward crossing"
        ),
    ]
    out.append(_svg_text(left, 372, "Plateau detector", 'font-weight="600"'))
    for state in result.plateau.states:
        a, b = px(state.start_s), px(state.end_s)
        is_high = state.state == "high"
        fill = style.plateau if is_high else "#dfe7ec"
        out.append(
            f'<rect x="{a:.1f}" y="386" width="{max(b - a, 1):.1f}" height="30" '
            f'fill="{fill}"/>'
        )
        if b - a > 50:
            color = "#ffffff" if is_high else style.foreground
            out.append(
                _svg_text(
                    (a + b) / 2,
                    406,
                    state.state,
                    f'text-anchor="middle" style="fill:{color}"',
                )
            )
    share = result.plateau.summary.states.high_state_occupancy
    assert share is not None
    out.append(
        _svg_text(left, 444, f"High-state occupancy: high for {share:.0%} of the time")
    )
    out.append("</svg>")
    return "\n".join(out) + "\n"


def _wait(done: Callable[[], bool]) -> None:
    from PySide6.QtCore import QEventLoop, QTimer

    start = monotonic()
    while not done():
        assert monotonic() - start < 30
        loop = QEventLoop()
        QTimer.singleShot(20, loop.quit)
        loop.exec()


def draw_inspector(folder: Path) -> None:
    """Follow the starter walkthrough, then show a project across conditions."""
    from PySide6.QtCore import QSettings, Qt
    from PySide6.QtWidgets import QApplication

    from oscarkit.desktop import Inspector
    from oscarkit.desktop.model import SynchronousCompute

    app = QApplication.instance() or QApplication([])
    with TemporaryDirectory() as temp:
        root = Path(temp)
        # Leave the reader's own display preferences alone.
        QSettings.setPath(
            QSettings.Format.IniFormat, QSettings.Scope.UserScope, str(root / "config")
        )
        view = Inspector(SynchronousCompute())
        view.setAttribute(Qt.WidgetAttribute.WA_DontShowOnScreen)

        def save(name: str) -> None:
            for _ in range(5):
                app.processEvents()
            view.grab().save(str(folder / name))

        example = create_example(root / "example")
        view.open_path(
            example / "recording.xlsx",
            load_column_mapping(example / "mapping.toml"),
            load_settings(example / "settings.toml"),
        )
        view.resize(1056, 640)
        view.show()
        assert view.model is not None
        for action in view.view_menu._units.actions():
            if action.data() == "s":
                action.trigger()
        view.model.select(window_id="W2", roi_id="R1")
        for key in ("up", "down"):
            view.view_menu.dialog.checkboxes[key].click()
        app.processEvents()
        markers = view.plots["ratio"].markers
        spot = next(
            s
            for s in markers.points()
            if s.data().event.kind == "maximum" and s.data().event.time_s == 315
        )
        markers.hoverEvent(SimpleNamespace(exit=False, pos=spot.pos))
        save("inspector-peak.png")

        view.open_project(create_demo_project(root / "demo").path)
        view.resize(1240, 760)
        for action in view.view_menu._units.actions():
            if action.data() == "min":
                action.trigger()
        view.model.select(window_id="W2", roi_id="R1")
        save("inspector-traces.png")

        view.tabs.setCurrentWidget(view.results.features_page)
        features = view.results.features
        _wait(lambda: features.model.rowCount() == 54)
        features.focus(Feature.PEAK_INTERVAL)
        features.views.setCurrentIndex(2)
        save("inspector-conditions.png")

        view.open_project(create_readout_project(root / "readouts").path)
        view.resize(1240, 700)
        view.model.select(window_id="W2", roi_id="R1")
        view.view_menu.options["context"].setChecked(False)
        view.overlay_button.click()
        save("inspector-readouts.png")
        view.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=IMAGES)
    target = parser.parse_args().folder
    target.mkdir(parents=True, exist_ok=True)
    (target / "cycles.svg").write_text(draw_cycles(), encoding="utf-8", newline="\n")
    draw_inspector(target)
