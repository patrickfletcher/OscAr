"""Headless checks for the desktop's navigation and result ownership."""

import json
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import pytest

from oscarkit import Draft, Project, Recording
from oscarkit.desktop.commands import Commands, available_commands
from oscarkit.desktop.model import InspectorModel, Navigation, Receiver, Request
from oscarkit.model import Window
from oscarkit.settings import SectionNote


class ManualCompute:
    def submit(self, requests: tuple[Request, ...], accept: Receiver) -> None:
        self.queued = requests
        self.accept = accept


def test_file_export_needs_an_applied_result() -> None:
    assert available_commands(None) == Commands(open_session=True)
    compute = ManualCompute()
    recording = Recording.from_arrays(
        [0, 1, 2, 3], {"x": {"R1": [0, 1, 0, 1]}}, recording_id="raw"
    )
    model = InspectorModel(Draft.start(recording), compute=compute)
    # Saving needs only the recording. Export needs the selected measurement.
    assert available_commands(model).save
    assert not available_commands(model).export
    request = compute.queued[0]
    compute.accept(request.key, request.measure())
    assert available_commands(model).export
    assert not available_commands(model, settings_open=True).export
    assert not available_commands(model, pending=True).export


def test_project_commands_follow_the_saved_revision(
    manufactured_project: Project,
) -> None:
    model = InspectorModel(
        manufactured_project.draft, manufactured_project, ManualCompute()
    )
    # The project can export its saved revision even during a settings preview.
    settings = available_commands(model, settings_open=True)
    assert settings.export
    assert not settings.edit_project
    assert not settings.save_as
    assert not available_commands(model).save
    assert not available_commands(model, exporting=True).export
    typed = available_commands(model, pending=True)
    assert typed.save
    assert not typed.export
    model.apply(lambda d: d.set_recording(include=True, notes="checked"))
    changed = available_commands(model)
    assert changed.undo
    assert changed.save
    assert not changed.export
    # A running export owns its inputs. Editing the draft remains safe.
    busy = available_commands(model, exporting=True)
    assert busy.edit_project
    assert busy.undo
    assert not busy.open_session
    assert not busy.save
    assert not busy.save_as
    assert not busy.choose_workbook


def test_result_rows_are_independent_of_the_explorer(
    manufactured_project: Project,
) -> None:
    model = InspectorModel(
        manufactured_project.draft, manufactured_project, ManualCompute()
    )
    assert available_commands(model).edit_window
    model.show_traces(False)
    cohort = available_commands(model)
    assert cohort.edit_selection
    assert not cohort.edit_window
    results = available_commands(model, results_active=True)
    assert results.edit_project
    assert not results.edit_selection
    assert not results.edit_window


def test_resize_uses_the_recorded_clock_and_keeps_singleton_neighbors() -> None:
    # No samples were taken between 4 and 12 s. The successor of 4 is 12.
    rec = Recording.from_arrays(
        [0, 2, 4, 12, 14, 16],
        {"x": {"R1": [0, 1, 2, 3, 4, 5]}},
        recording_id="gaps",
    )
    a = Window(window_id="A", start_s=0, end_s=2, notes="early")
    b = Window(window_id="B", start_s=4, end_s=16, condition="late")
    model = InspectorModel(Draft.start(rec, windows=(a, b)), compute=ManualCompute())
    model.trim(0, 4.5)
    assert model.draft.windows == (replace(a, end_s=4.5), replace(b, start_s=12))
    model.trim(0, 14)
    assert model.draft.observation("B", "R1", "x").time_s.tolist() == [16]
    model.select(window_id="B")
    model.trim(2, 16)
    assert model.draft.observation("A", "R1", "x").time_s.tolist() == [0]
    assert model.draft.windows[0].notes == "early"
    assert model.window.condition == "late"


def test_trim_preserves_untouched_edges_between_samples() -> None:
    # These exact bounds share no samples. Both fall between 2 and 4 s.
    rec = Recording.from_arrays(
        [0, 2, 4, 6, 8], {"x": {"R1": [0, 1, 2, 3, 4]}}, recording_id="off_grid"
    )
    a = Window(window_id="A", start_s=0, end_s=3.8)
    b = Window(window_id="B", start_s=3.2, end_s=8)
    model = InspectorModel(Draft.start(rec, windows=(a, b)), compute=ManualCompute())
    model.trim(1, 3.8)
    model.select(window_id="B")
    model.trim(3.2, 7)
    assert model.draft.windows == (replace(a, start_s=1), replace(b, end_s=7))


def test_late_preview_never_overwrites_an_unsaved_recording(tmp_path: Path) -> None:
    # Changing the peak threshold changes the request, not the samples. Simulate
    # completion after Revert while an ordinary unsaved window edit is present.
    compute = ManualCompute()
    recording = Recording.from_arrays(
        [0, 1, 2, 3], {"x": {"R1": [0, 1, 0, 1]}}, recording_id="raw"
    )
    draft = Draft.start(recording).set_window(
        Window(window_id="W1", start_s=0, end_s=2)
    )
    model = InspectorModel(draft, compute=compute)
    initial = compute.queued[0]
    result = initial.measure()
    compute.accept(initial.key, result)
    settings = draft.settings_for("x")
    candidate = replace(settings, peak=replace(settings.peak, reversal_fraction=0.25))
    model.preview_settings(draft.set_settings(candidate, readout="x").settings_file)
    pending = compute.queued[0]
    assert pending.key != initial.key
    assert model.measurement("W1", "R1", "x") is None
    with pytest.raises(ValueError, match="preview"):
        model.export(tmp_path / "export")
    with pytest.raises(ValueError, match="preview"):
        model.save(tmp_path / "temp")
    model.preview_settings(None)
    assert not compute.queued
    assert not compute.accept(pending.key, pending.measure())
    assert model.current is result
    assert model.draft is draft
    model.undo()
    assert model.draft.windows == (Window(window_id="W1", start_s=0, end_s=3),)


def test_canceled_preview_notes_never_enter_an_export(tmp_path: Path) -> None:
    # A note alone does not change the request key. Reuse the numerical
    # result for the identical threshold but export only the applied note.
    recording = Recording.from_arrays(
        [0, 1, 2, 3], {"x": {"R1": [0, 1, 0, 1]}}, recording_id="raw"
    )
    model = InspectorModel(Draft.start(recording))
    settings = model.draft.settings_for("x")
    changed = replace(settings, peak=replace(settings.peak, reversal_fraction=0.25))
    candidate = model.draft.set_settings(changed, readout="x").settings_file
    note = SectionNote(section="peak", readout="x", text="Canceled")
    model.preview_settings(replace(candidate, notes=(note,)))
    model.finish_settings(None)
    model.finish_settings(candidate)
    current = model.current
    assert current is not None
    assert current.result is not None
    assert not current.result.peak.settings.section_notes
    path = model.export(tmp_path / "active")
    info = json.loads((path / "manifest.json").read_text(encoding="utf-8"))
    assert info["readouts"][0]["notes"] == {}


def test_model_import_needs_no_gui() -> None:
    # A fresh script must not load either optional dependency.
    subprocess.run(
        [
            sys.executable,
            "-I",
            "-c",
            """
import sys
from oscarkit.desktop.commands import available_commands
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
    # Shortcuts stay among top-level ROIs until a child is selected.
    model.navigate(Navigation.NEXT_ROI)
    assert model.selection.roi_id == "R2"
    model.navigate(Navigation.NEXT_ROI)
    assert model.selection.roi_id == "R2"
    model.select(roi_id="R3")
    model.navigate(Navigation.NEXT_ROI)
    assert model.selection.roi_id == "R4"
    assert set(model.comparison_rois) == {"R1", "R3"}
    assert {k.observation.roi_id for k in model.wanted()} == {"R1", "R3", "R4"}
    model.navigate(Navigation.NEXT_ROI)
    assert model.selection.roi_id == "R4"  # Last sibling, no wrap.
    model.select(roi_id="R5")
    model.navigate(Navigation.PREVIOUS_ROI)
    assert model.selection.roi_id == "R5"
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


def test_default_window_and_missing_channel() -> None:
    # The two source columns have no ROI in common.
    recording = Recording.from_arrays(
        [0, 1, 2],
        {"a": {"R1": [1, 2, 3]}, "b": {"R2": [3, 4, 5]}},
        recording_id="sparse",
    )
    model = InspectorModel(Draft.start(recording))
    assert model.current is not None
    assert model.current.result is not None
    assert model.request("W1", "R1", "b") is None
    model.select(roi_id="R2")
    assert model.for_readout("a") is None
    measured = model.for_readout("b")
    assert measured is not None
    assert measured.observation is not None
    assert measured.observation.values.tolist() == [3, 4, 5]


def test_readout_names_do_not_mask_an_export_choice() -> None:
    # A source key may already look like another signal's formatted label.
    from oscarkit.desktop.preferences import readout_names
    from oscarkit.model import FromChannel, ReadoutSpec

    specs = tuple(
        ReadoutSpec(key=k, label=label, expr=FromChannel(k), unit="unknown")
        for k, label in (("A", "Ratio"), ("Ratio (A)", "Ratio (A)"))
    )
    assert readout_names(specs) == {"A": "A", "Ratio (A)": "Ratio (A)"}


def test_browse_without_calculating_hidden_traces(
    manufactured_project: Project,
) -> None:
    service = ManualCompute()
    model = InspectorModel(manufactured_project.draft, compute=service)
    running = service.queued[0]
    model.show_traces(False)
    model.select(recording_id="east", window_id="w2", roi_id="R3")
    assert not service.queued
    assert not model.wanted()
    assert not service.accept(running.key, running.measure())
    assert model.current is None
    model.show_traces(True)
    assert service.queued
    assert all(job.key.observation.recording_id == "east" for job in service.queued)
    assert not model.draft.dirty
