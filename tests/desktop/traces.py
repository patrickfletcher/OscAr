"""Make the saved project used for trace inspection tests and visual comparisons.

Run uv run python -m tests.desktop.traces .scratch/traces from the checkout.
Open it with uv run oscarkit-inspect .scratch/traces. Use a new folder each time.
"""

import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np
import openpyxl  # type: ignore[import-untyped]
from numpy.typing import NDArray

from oscarkit import (
    AfterGap,
    Draft,
    ExcludedTimeSpan,
    Project,
    ProjectSettings,
    Recording,
    Roi,
)
from oscarkit.model import ProtocolMark, Window
from oscarkit.settings import (
    AnchoredButterworthFit,
    BaselineSettings,
    DetectorInputSettings,
    PolynomialFit,
    ReadoutSettings,
    SamplingSettings,
    SupportSettings,
)

_UNITS = {"ratio": "ratio", "intensity": "counts"}


def _comparison() -> Recording:
    # Reproduce the same two exposures in both inspectors. Shift the phases
    # so drawing a sibling in place of the child is visible after correction.
    minutes = np.arange(601) / 10
    rng = np.random.default_rng(20261218)
    ratio: dict[str, NDArray[np.float64]] = {}
    intensity: dict[str, NDArray[np.float64]] = {}
    envelope = (1 + 0.2 * np.sin(0.22 * minutes)) * (1 - 0.51 * (minutes < 30))
    for i, offset in enumerate((0, 1, 0.45, 1.3, 2.1), start=1):
        roi = f"R{i}"
        other = i in (2, 5)
        phase = 2 * np.pi * minutes / (3.7 if other else 3) + offset
        wave = np.sin(phase) + 0.18 * np.sin(2 * phase + 0.4)
        ratio[roi] = (
            0.77
            + (0.064 if other else 0)
            + 0.017 * np.cos(minutes / 21)
            + 0.027 * wave * envelope
            + rng.normal(0, 0.0017, minutes.size)
        )
        intensity[roi] = (
            (2200 if other else 1800)
            - minutes * 3.4
            - 58 * np.roll(wave, 4) * envelope
            + rng.normal(0, 3, minutes.size)
        )
    return Recording.from_arrays(
        minutes * 60,
        {"ratio": ratio, "intensity": intensity},
        recording_id="comparison",
        units=_UNITS,
        marks=(ProtocolMark(source_row=301, time_s=1800, label="Change"),),
    )


def _controls() -> Recording:
    # Adapt the prototype's 4 min sine, trapezoid and flat control. A skipped
    # time affects every ROI. Missing values at recorded times affect R2 only.
    time = np.delete(np.arange(0.0, 1861, 6), 60)  # No sample at 360 s.
    step = np.interp(time % 240, [0, 60, 120, 180, 240], [0, 1, 1, 0, 0])
    step[(time > 720) & (time < 840)] = np.nan
    waves = {"R1": np.sin(2 * np.pi * time / 240), "R2": step, "R3": 0 * time}
    return Recording.from_arrays(
        time,
        {
            "ratio": {roi: 0.8 + 0.04 * wave for roi, wave in waves.items()},
            "intensity": {roi: 1800 + 180 * wave for roi, wave in waves.items()},
        },
        recording_id="controls",
        units=_UNITS,
        marks=(ProtocolMark(source_row=270, time_s=1620, label="Change"),),
    )


def create_roi_workbook(path: Path) -> None:
    """Write unmarked traces with shuffled signal headings and partial geometry."""
    path.parent.mkdir(parents=True, exist_ok=True)
    book = openpyxl.Workbook()
    # R4 and R5 lie inside R1. Their parentage needs an explicit decision.
    boxes = {
        1: (20, 70, 170, 145),
        2: (240, 15, 118, 100),
        3: (350, 200, 130, 119),
        4: (49, 95, 60, 63),
        5: (121, 133, 41, 50),
        6: (191, 242, 75, 82),
        7: (405, 68, 48, 66),
        9: (50, 254, 59, 61),
    }
    try:
        sheet = book.active
        for key, (x, y, width, height) in boxes.items():
            sheet.append(
                [f"Region {key}: [Location: ({x}, {y}), Size: ({width}, {height})]"]
            )
        # R8 has no header and R9 has no signal.
        order = (3, 4, 7, 1, 5, 2, 8, 6)
        sheet.append(["Time (s)", *(f"R{k} R1" for k in order)])
        for t in range(0, 1201, 6):
            sheet.append(
                [
                    t,
                    *(
                        0.85 + 0.04 * np.sin(2 * np.pi * t / (89 + 8 * k))
                        for k in order
                    ),
                ]
            )
        with path.open("xb") as stream:
            book.save(stream)
    finally:
        book.close()


def create_marked_workbook(path: Path) -> None:
    """Write two protocol marks and one missed sample as ambiguous worksheet rows."""
    path.parent.mkdir(parents=True, exist_ok=True)
    book = openpyxl.Workbook()
    try:
        sheet = book.active
        sheet.append(["Time (s)", "Ratio"])
        for t in range(0, 361, 6):
            if t == 90:
                sheet.append([90])  # Mark at the time of a real sample.
            if t == 216:
                sheet.append([213])  # Mark between samples.
            value = 0.8 + 0.04 * np.sin(2 * np.pi * t / 60)
            sheet.append([t, None if t == 150 else value])
        with path.open("xb") as stream:
            book.save(stream)
    finally:
        book.close()


def _settings() -> ProjectSettings:
    """Exercise two correction rules and the detector input display."""
    fit = AnchoredButterworthFit(
        transition_hz=0.07 / 60, max_interpolation_gap_s=60, grid_interval_s=6
    )
    ratio = ReadoutSettings(
        baseline=BaselineSettings(fit=fit, correction="subtract"),
        detector_input=DetectorInputSettings(
            lowpass_cutoff_hz=1 / 60, minimum_range=0.01
        ),
        # A 12 s step on the 6 s clock stays inside one analysis segment.
        sampling=SamplingSettings(max_gap_intervals=10),
    )
    intensity = replace(
        ratio, baseline=BaselineSettings(fit=fit, correction="fractional")
    )
    return ProjectSettings.from_readouts({"ratio": ratio, "intensity": intensity})


def create_trace_project(path: Path) -> Project:
    """Write a fresh project. These settings exercise the display only."""
    draft = Draft.start(
        _comparison(),
        _settings(),
        windows=(
            Window(window_id="A", condition="A", start_s=60, end_s=1620),
            Window(window_id="B", condition="B", start_s=1920, end_s=3480),
        ),
    )
    for child, parent in (("R3", "R1"), ("R4", "R1"), ("R5", "R2")):
        draft = draft.set_roi(Roi(roi_id=child, label=child, parent_id=parent))
    draft = draft.add_recording(
        _controls(),
        windows=(
            Window(window_id="long", condition="long", start_s=60, end_s=1500),
            Window(window_id="short", condition="short", start_s=1740, end_s=1830),
        ),
    )
    return Project.create(path, draft.select_recording("comparison"))


def create_segment_project(path: Path) -> Project:
    """Give two readouts different interruptions on one 6 s clock."""
    time = np.arange(0.0, 1381, 6)
    time = time[(time <= 300) | (time >= 354)]
    phase = 2 * np.pi * time / 120
    ratio = 0.8 + 0.04 * np.sin(phase)
    intensity = 1800 + 80 * np.sin(phase + 0.6)
    intensity[time == 564] = np.nan
    recording = Recording.from_arrays(
        time,
        {
            "ratio": {"R1": ratio, "R2": ratio + 0.01},
            "intensity": {"R1": intensity, "R2": 1800 + 50 * np.sin(phase)},
        },
        recording_id="interruptions",
        units=_UNITS,
        marks=(ProtocolMark(source_row=108, time_s=690, label="Wash"),),
    )
    settings = ReadoutSettings(
        baseline=BaselineSettings(fit=PolynomialFit(), correction="subtract"),
        support=SupportSettings(policy="all_segments"),
        sampling=SamplingSettings(bridge_max_s=24),
    )
    draft = Draft.start(
        recording,
        settings,
        windows=(
            Window(window_id="W1", condition="Rest", start_s=60, end_s=660),
            Window(window_id="W2", condition="Wash", start_s=720, end_s=1320),
        ),
    )
    # The short exclusion spans exactly 24 s between retained neighbors.
    draft = draft.set_sample_exclusions(
        (
            ExcludedTimeSpan(
                readout="ratio",
                roi_id="R1",
                start_s=144,
                end_s=156,
                reason="Brief flare",
            ),
            AfterGap(
                readout="ratio",
                roi_id="R1",
                n_samples=1,
                reason="First frame after pause",
            ),
            ExcludedTimeSpan(
                readout="ratio", roi_id="R1", start_s=450, end_s=504, reason="Movement"
            ),
        )
    )
    return Project.create(path, draft)


def create_feature_project(path: Path) -> Project:
    """Compare repeated exposures with different support for each feature."""
    t = np.arange(240.0)
    wave = 3 + np.sin(2 * np.pi * t / 20)
    fast = 3 + np.sin(2 * np.pi * t / 10)
    flat = np.full_like(t, 3)
    pulse = flat.copy()
    pulse[116:125] = [3, 2, 1, 2, 5, 2, 1, 2, 3]
    alternating = np.tile(np.repeat([2.0, 4.0], 10), 6)
    interrupted = np.r_[alternating, np.nan, np.full(119, 10.0)]
    recording = Recording.from_arrays(
        np.arange(720.0),
        {
            "intensity": {
                "R1": np.r_[fast, wave, flat],
                "R2": np.r_[np.zeros_like(t), wave, fast],
                "R3": np.r_[wave, fast, wave],
                "R4": np.r_[interrupted, pulse, wave],
            }
        },
        recording_id="switches",
        units={"intensity": "counts"},
        sampling_interval_s=1,
        marks=(
            ProtocolMark(source_row=241, time_s=240, label="B"),
            ProtocolMark(source_row=481, time_s=480, label="A"),
        ),
    )
    settings = ReadoutSettings(
        baseline=BaselineSettings(fit=PolynomialFit(), correction="fractional")
    )
    draft = Draft.start(recording, settings, metadata_fields=("donor",))
    for window, label in zip(draft.current.windows, ("A", "B", "A"), strict=True):
        draft = draft.set_window(replace(window, condition=label))
    draft = draft.set_recording(include=True, notes="", metadata={"donor": "D01"})
    return Project.create(path, draft.exclude("W2", "R3", "Movement"))


def create_cohort_project(path: Path) -> Project:
    """Exercise scrolling, repeated identifiers and unequal numbers of windows."""
    time = np.arange(0, 3601, 6, dtype=float)
    marks = tuple(
        ProtocolMark(source_row=i * 120 + 1, time_s=i * 720, label=f"Step {i}")
        for i in range(1, 5)
    )
    draft: Draft | None = None
    for i in range(1, 26):
        # Alternate the number of families. IDs restart in each recording.
        parents = 7 if i % 2 else 4
        waves = {
            f"R{j}": np.sin(2 * np.pi * time / (120 + 6 * i) + j / 4)
            for j in range(1, 4 * parents + 1)
        }
        name = f"Run-{i:02d}"
        rec = Recording.from_arrays(
            time,
            {
                "ratio": {
                    roi: 0.75 + 0.04 * wave + time / 50000
                    for roi, wave in waves.items()
                },
                "intensity": {
                    roi: 1800 - 80 * np.roll(wave, 3) for roi, wave in waves.items()
                },
            },
            recording_id=name,
            units=_UNITS,
            marks=() if i == 24 else marks if i % 2 else marks[:3],
        )
        if draft is None:
            draft = Draft.start(
                rec,
                _settings(),
                project_id="practice",
                metadata_fields=("donor", "batch", "treatment"),
            )
        else:
            draft = draft.add_recording(rec).select_recording(name)
        if i < 25:
            draft = draft.set_recording(
                include=True,
                metadata={
                    "donor": f"D{(i + 1) // 2:02d}",
                    "batch": str((i - 1) // 5 + 1),
                    # Both treatments occur for each donor. Alternate their order.
                    "treatment": "Vehicle" if i % 4 in (0, 1) else "Treatment",
                },
            )
        for j in range(parents + 1, 4 * parents + 1):
            parent = (j - parents - 1) // 3 + 1
            draft = draft.set_roi(
                Roi(roi_id=f"R{j}", label=f"R{j}", parent_id=f"R{parent}")
            )
        if i >= 24:
            continue  # Leave the last two imports at their automatic windows.
        for index, condition in enumerate(("Rest", "Low", "High", "Low", "Wash")):
            if index == 4 and i % 2 == 0:
                break
            draft = draft.set_window(
                Window(
                    window_id=f"W{index + 1}",
                    condition=condition,
                    include=not (i == 3 and index == 3),
                    reason="Wash started early." if i == 3 and index == 3 else "",
                    start_s=720 * index + 30,
                    end_s=720 * (index + 1) - 30,
                )
            )
        if i == 1:
            draft = draft.exclude("W2", "R8", "Movement during the first low exposure.")
    assert draft is not None
    return Project.create(path, draft.select_recording("Run-01"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    kind = parser.add_mutually_exclusive_group()
    kind.add_argument(
        "--workbook", action="store_true", help="Write a marked .xlsx file for import."
    )
    kind.add_argument(
        "--cohort", action="store_true", help="Write a larger practice project."
    )
    kind.add_argument(
        "--features", action="store_true", help="Compare level, variation and timing."
    )
    kind.add_argument(
        "--segments",
        action="store_true",
        help="Show a gap, a bridge and sample exclusions.",
    )
    kind.add_argument(
        "--roi-map", action="store_true", help="Write an .xlsx file with ROI boxes."
    )
    args = parser.parse_args()
    try:
        if args.workbook:
            create_marked_workbook(args.destination)
        elif args.roi_map:
            create_roi_workbook(args.destination)
        elif args.cohort:
            create_cohort_project(args.destination)
        elif args.features:
            create_feature_project(args.destination)
        elif args.segments:
            create_segment_project(args.destination)
        else:
            create_trace_project(args.destination)
    except FileExistsError as exc:
        parser.error(str(exc))
