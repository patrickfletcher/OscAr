"""Headless checks for the desktop's navigation and result ownership."""

import subprocess
import sys
from dataclasses import replace

from oscarkit import Draft, Project, Recording
from oscarkit.desktop.model import InspectorModel, Navigation, Receiver, Request


class ManualCompute:
    def submit(self, requests: tuple[Request, ...], accept: Receiver) -> None:
        self.queued = requests
        self.accept = accept


def test_model_import_needs_no_gui() -> None:
    # A fresh script must not load either optional dependency.
    subprocess.run(
        [
            sys.executable,
            "-I",
            "-c",
            """
import sys
from oscarkit.desktop.model import InspectorModel
assert not {"PySide6", "pyqtgraph"} & sys.modules.keys()
""",
        ],
        check=True,
    )


def test_navigation_and_priorities(manufactured_project: Project) -> None:
    # The fixture's north has four ROIs, three windows and two readouts.
    compute = ManualCompute()
    model = InspectorModel(manufactured_project.draft, manufactured_project, compute)
    model.navigate(Navigation.PREVIOUS_RECORDING)
    model.navigate(Navigation.NEXT_WINDOW)
    model.navigate(Navigation.NEXT_ROI)
    wanted = [k.observation for k in model.wanted()]
    assert [(o.window_id, o.roi_id) for o in wanted[::2]] == [
        ("w2", "R2"),
        ("w2", "R1"),
        ("w2", "R3"),
        ("w2", "R4"),
        ("w1", "R2"),
        ("w3", "R2"),
    ]
    assert [o.readout for o in wanted] == ["ratio", "intensity"] * 6
    model.navigate(Navigation.PREVIOUS_WINDOW)
    model.navigate(Navigation.PREVIOUS_ROI)
    assert model.selection.window_id == "w1"
    assert model.selection.roi_id == "R1"
    model.navigate(Navigation.NEXT_RECORDING)
    assert model.selection.recording_id == "south"
    # R1 and R2 are the only top-level ROIs in east. R3 and R4 share R1.
    model.select(recording_id="east", roi_id="R1")
    assert set(model.comparison_rois) == {"R2"}
    model.select(roi_id="R4")
    assert set(model.comparison_rois) == {"R1", "R3"}
    assert {k.observation.roi_id for k in model.wanted()} == {"R1", "R3", "R4"}
    model.navigate(Navigation.NEXT_ROI)
    model.navigate(Navigation.NEXT_ROI)
    assert model.selection.roi_id == "R5"  # Last child, no wrap.
    model.navigate(Navigation.NEXT_RECORDING)
    model.navigate(Navigation.PREVIOUS_RECORDING)
    assert model.selection.roi_id == "R5"
    assert not model.draft.dirty


def test_late_result_for_old_bounds_is_used_only_after_undo(
    manufactured_project: Project,
) -> None:
    # The first window starts at 60 s on a 15 s clock. Trimming to 90 s
    # changes its native offset from 4 to 6 without changing observation ID.
    compute = ManualCompute()
    model = InspectorModel(manufactured_project.draft, manufactured_project, compute)
    old = compute.queued[0]
    before = old.measure()
    model.apply(lambda d: d.set_window(replace(d.windows[0], start_s=90)))
    new = compute.queued[0]
    assert new.key.observation == old.key.observation
    assert new.key != old.key
    after = new.measure()
    assert compute.accept(new.key, after)
    assert not compute.accept(old.key, before)
    assert model.current is after
    assert after.observation is not None
    assert after.observation.sample_offset == 6
    model.undo()
    assert model.current is before
    assert before.observation is not None
    assert before.observation.sample_offset == 4
    assert old.key not in [r.key for r in compute.queued]
    model.redo()
    assert model.current is after
    model.select(roi_id="R2")
    # The previous ROI is still wanted for context, never as the active result.
    assert compute.queued[0].key.observation.roi_id == "R2"
    assert model.current is None


def test_reimport_with_identical_samples_uses_replacement_source() -> None:
    # Renaming changes export provenance without changing any samples.
    recording = Recording.from_arrays(
        [0, 1, 2], {"a": {"R1": [1, 2, 3]}}, recording_id="source"
    )
    model = InspectorModel(Draft.start(recording))
    old = model.current
    assert old is not None
    replacement = replace(
        recording, source=replace(recording.source, filename="replacement.csv")
    )
    model.apply(lambda d: d.reimport_recording(replacement, roi_mapping={"R1": "R1"}))
    assert not model.accept(model.wanted()[0], old)
    active = model.current
    assert active is not None
    assert active.result is not None
    assert active.result.observation.source == replacement.source
    model.undo()
    assert model.current == old


def test_full_recording_and_missing_channel() -> None:
    # The two source columns have no ROI in common.
    recording = Recording.from_arrays(
        [0, 1, 2],
        {"a": {"R1": [1, 2, 3]}, "b": {"R2": [3, 4, 5]}},
        recording_id="sparse",
    )
    model = InspectorModel(Draft.start(recording))
    assert model.current is not None
    assert model.current.result is not None
    assert model.request(None, "R1", "b") is None
    model.select(roi_id="R2", readout="b")
    assert model.current is not None
    assert model.current.observation is not None
    assert model.current.observation.values.tolist() == [3, 4, 5]
