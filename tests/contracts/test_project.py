"""Exercise the manufactured session through the public Python entry points."""

from __future__ import annotations

import csv
import json
import subprocess
import sys
from dataclasses import asdict, replace
from pathlib import Path
from typing import cast

import numpy as np
import pytest

from oscarkit import (
    AfterGap,
    Draft,
    ExcludedTimeSpan,
    Project,
    ProjectConflictError,
    ProjectError,
    Recording,
    RequestKey,
    Roi,
    WindowRoi,
    analyze,
    create_example,
)
from oscarkit.io import (
    ColumnMapping,
    load_column_mapping,
    load_settings,
    read_csv,
    read_workbook,
)
from oscarkit.model import Observation, ObservationKey, ProtocolMark, Window
from oscarkit.settings import (
    AnchoredButterworthFit,
    BaselineSettings,
    PeakSettings,
    PlateauSettings,
    PolynomialFit,
    SectionNote,
)


@pytest.mark.parametrize(
    ("marks", "expected"),
    [
        ([], [[10, 40, 70, 100, 130]]),
        ([10, 130], [[10, 40, 70, 100, 130]]),
        ([70], [[10, 40], [70, 100, 130]]),
        ([75], [[10, 40, 70], [100, 130]]),
        ([70, 70, 10, 130], [[10, 40], [70, 100, 130]]),
        ([25, 15, 30], [[10], [40, 70, 100, 130]]),
        ([40, 70, 100], [[10], [40], [70], [100, 130]]),
        ([35, 90, 125], [[10], [40, 70], [100], [130]]),
    ],
)
def test_windows_own_each_sample_once(
    marks: list[int], expected: list[list[int]], tmp_path: Path
) -> None:
    # Hand-partition a nonzero clock at each interior mark. On a mark,
    # the recorded sample belongs to the exposure that starts there.
    times = [10, 40, 70, 100, 130]
    rec = Recording.from_arrays(
        times,
        {"a": {"R1": [0, 1, 0, 1, 0]}},
        recording_id="first",
        marks=tuple(
            ProtocolMark(source_row=i + 1, time_s=t, label="change")
            for i, t in enumerate(marks)
        ),
    )
    first = Draft.start(rec)
    assert not first.dirty
    assert not first.can_undo
    draft = first.add_recording(replace(rec, recording_id="later"))
    assert draft.undo().recordings == first.recordings
    assert draft.recordings[1].windows == first.windows
    saved = Project.create(tmp_path / "project", draft)
    reopened = Project.open(saved.path).draft
    assert reopened.windows == first.windows
    assert reopened.recording.marks == rec.marks
    assert [w.window_id for w in reopened.windows] == [
        f"W{i + 1}" for i in range(len(expected))
    ]
    assert [
        d.observation(w.window_id, r.roi_id, s.key).time_s.tolist()
        for d, w, r, s in reopened.planned()
    ] == expected * 2
    assert all(
        w.start_s < w.end_s and not w.allow_mark_crossing and not w.condition
        for w in reopened.windows
    )
    with pytest.raises(KeyError):
        reopened.measure("full", "R1", "a")
    if marks == [70]:
        assert [(w.start_s, w.end_s) for w in reopened.windows] == [(10, 40), (70, 130)]
        assert reopened.measure("W2", "R1", "a").key.window_id == "W2"


def test_custom_windows_are_authoritative() -> None:
    # Explicitly supplied intervals may leave parts of the clock unused.
    rec = Recording.from_arrays(
        [0, 1, 2, 3], {"a": {"R1": [0, 1, 0, 1]}}, recording_id="a"
    )
    trimmed = Window(window_id="only", start_s=1, end_s=2)
    draft = Draft.start(rec, windows=(trimmed,))
    assert draft.windows == (trimmed,)
    assert draft.observation("only", "R1", "a").time_s.tolist() == [1, 2]
    # Leave the samples at 1 and 2 to the existing window.
    assert draft.unused_bounds() == (0, 0.5)
    draft = draft.set_window(Window(window_id="before", start_s=0, end_s=0.5))
    assert draft.unused_bounds() == (2.5, 3)
    draft = draft.set_window(Window(window_id="after", start_s=2.5, end_s=3))
    assert draft.unused_bounds() is None
    with pytest.raises(ProjectError, match="at least one window"):
        Draft.start(rec, windows=())


def test_joint_window_edit_validates_the_final_sample_ownership() -> None:
    rec = Recording.from_arrays(
        [0, 1, 2, 3, 4], {"x": {"R1": [1, 2, 3, 4, 5]}}, recording_id="a"
    )
    a = Window(window_id="A", start_s=0, end_s=1)
    b = Window(window_id="B", start_s=2, end_s=4)
    draft = Draft.start(rec, windows=(a, b))
    # Only the combined edit transfers the sample at 2 s away from B.
    extended = replace(a, end_s=2)
    with pytest.raises(ProjectError, match="overlaps"):
        draft.set_window(extended, b)
    with pytest.raises(ProjectError, match="only once"):
        draft.set_window(a, extended)
    moved = draft.set_window(extended, replace(b, start_s=3))
    assert moved.observation("A", "R1", "x").time_s.tolist() == [0, 1, 2]
    assert moved.observation("B", "R1", "x").time_s.tolist() == [3, 4]
    assert moved.undo().windows == (a, b)
    assert not moved.undo().can_undo


def test_project_needs_a_positive_recording_span() -> None:
    rec = Recording.from_arrays(
        [0], {"a": {"R1": [1]}}, recording_id="one", sampling_interval_s=1
    )
    with pytest.raises(ProjectError, match="two distinct recording times"):
        Draft.start(rec)


def _starter(tmp_path: Path) -> tuple[Path, Draft]:
    folder = create_example(tmp_path / "starter")
    recording = read_workbook(
        folder / "recording.xlsx",
        load_column_mapping(folder / "mapping.toml"),
        recording_id="starter",
    ).recording
    return folder, Draft.start(
        recording,
        load_settings(folder / "settings.toml"),
        windows=(
            Window(window_id="First", start_s=15, end_s=180),
            Window(window_id="Second", start_s=195, end_s=555),
        ),
    )


def _trim(draft: Draft) -> Draft:
    return draft.set_window(
        Window(window_id="First", start_s=30, end_s=165, notes="Trim the window edges.")
    )


_REASON = "Movement in the first window."


def _python(code: str, arg: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-I", "-c", code, str(arg)],
        cwd=arg.parent,
        capture_output=True,
        text=True,
    )


def test_fresh_process_reproduces_trimmed_samples_and_scoped_exclusion(
    tmp_path: Path,
) -> None:
    folder, draft = _starter(tmp_path)
    other = {
        roi: analyze(
            draft.observation("Second", roi, "ratio"), draft.settings_file
        ).peak
        for roi in ("R1", "R2")
    }
    trimmed = _trim(draft)
    excluded = trimmed.exclude("First", "R2", _REASON)
    assert excluded.undo().windows == trimmed.windows
    assert excluded.undo().exclusion_reason("First", "R2") is None
    assert excluded.undo().redo().exclusions == excluded.exclusions

    rec = draft.recording
    time = rec.timebase.time_s
    indices = np.flatnonzero((time >= 30) & (time <= 165))
    direct = analyze(
        Observation.from_arrays(
            time[indices],
            rec.channel_values("ratio", "R1")[indices],
            sampling_interval_s=rec.timebase.sampling_interval_s,
            sample_offset=int(indices[0]),
            unit="ratio",
            key=ObservationKey(
                recording_id="starter", window_id="First", roi_id="R1", readout="ratio"
            ),
        ),
        draft.settings_file,
    ).peak
    project = Project.create(tmp_path / "saved", excluded.undo().redo())
    assert not project.draft.dirty
    assert project.draft.undo().dirty
    assert project.draft.undo().redo() == project.draft
    (folder / "recording.xlsx").unlink()
    result = _python(
        """
import json, sys
from dataclasses import asdict
from oscarkit import Project, analyze

draft = Project.open(sys.argv[1]).draft
first = draft.observation("First", "R1", "ratio")
control = draft.observation("First", "R2", "ratio")
stop = first.sample_offset + len(first.time_s)
second = {roi: draft.observation("Second", roi, "ratio") for roi in ("R1", "R2")}
print(json.dumps({
    "bounds": asdict(draft.windows[0]),
    "indices": list(range(first.sample_offset, stop)),
    "peak": asdict(analyze(first, draft.settings_file).peak),
    "reason": draft.exclusion_reason("First","R2"),
    "status": draft.measure("First","R2","ratio").status,
    "other": {
        roi: asdict(analyze(obs, draft.settings_file).peak)
        for roi, obs in second.items()
    },
}))
""",
        project.path,
    )
    assert result.returncode == 0, result.stderr
    assert json.loads(result.stdout) == json.loads(
        json.dumps(
            {
                "bounds": asdict(trimmed.windows[0]),
                "indices": indices.tolist(),
                "peak": asdict(direct),
                "reason": _REASON,
                "status": "excluded",
                "other": {roi: asdict(peak) for roi, peak in other.items()},
            }
        )
    )
    peak = next(event for event in direct.events if event.kind == "maximum")
    assert (peak.sample, peak.time_s, peak.value, peak.confirmed_s) == (
        4,
        75,
        7,
        105,
    )


def test_recovers_after_process_exits_between_replacements(tmp_path: Path) -> None:
    _, draft = _starter(tmp_path)
    project = Project.create(tmp_path / "saved", draft)
    result = _python(
        """
import os, sys
from dataclasses import replace
from oscarkit import Project
import oscarkit.project as files

project = Project.open(sys.argv[1])
draft = project.draft
draft = draft.set_window(replace(draft.windows[0], start_s=30))
draft = draft.exclude("First", "R2", "Interruption test.")
replace_file = files._replace_file

def stop_after_first(root, file, payload):
    replace_file(root, file, payload)
    os._exit(19)

files._replace_file = stop_after_first
project.save(draft)
""",
        project.path,
    )
    assert result.returncode == 19, result.stderr
    recording = project.path / "recordings" / "starter"
    assert float(_csv_rows(recording / "windows.csv")[0]["start_s"]) == 15
    assert _csv_rows(recording / "window_rois.csv")[0]["reason"] == "Interruption test."
    reopened = Project.open(project.path).draft
    assert reopened.windows[0].start_s == 30
    assert reopened.exclusion_reason("First", "R2") == "Interruption test."
    assert reopened.base_revision != draft.base_revision
    assert not (project.path / ".oscarkit" / "pending").exists()
    assert Project.open(project.path).draft == reopened


def _csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def _excel_edit(path: Path) -> bytes:
    rows = _csv_rows(path)
    rows[0]["notes"] = "Entered in Excel"
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=tuple(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return path.read_bytes()


def test_external_csv_edit_preserves_file_and_draft(tmp_path: Path) -> None:
    _, draft = _starter(tmp_path)
    project = Project.create(tmp_path / "saved", draft)
    windows = project.path / "recordings" / "starter" / "windows.csv"
    original = windows.read_bytes()
    pending = _trim(project.draft).exclude("First", "R2", _REASON)
    edited = _excel_edit(windows)
    with pytest.raises(ProjectConflictError, match=r"windows\.csv"):
        project.save(pending)
    assert windows.read_bytes() == edited
    assert pending.dirty
    assert pending.windows[0].end_s == 165
    assert pending.exclusion_reason("First", "R2") == _REASON
    conflict_copy = Project.create(tmp_path / "copy", pending)
    assert Project.open(conflict_copy.path).draft.windows == pending.windows
    assert windows.read_bytes() == edited
    windows.write_bytes(original)
    assert not project.save(pending).dirty
    assert Project.open(project.path).draft.exclusions == pending.exclusions


@pytest.mark.parametrize(
    "baseline",
    [
        BaselineSettings(fit=PolynomialFit(), correction="subtract"),
        BaselineSettings(
            fit=AnchoredButterworthFit(transition_hz=0.005, max_interpolation_gap_s=30),
            correction="fractional",
        ),
    ],
)
def test_settings_save_and_stale_editor(
    tmp_path: Path, baseline: BaselineSettings
) -> None:
    _, draft = _starter(tmp_path)
    project = Project.create(tmp_path / "saved", draft)
    stale = Project.open(project.path)
    changed = project.draft.set_settings(
        replace(
            project.draft.settings_for("ratio"),
            baseline=baseline,
            plateau=PlateauSettings(
                threshold_method="absolute", up_threshold=0.2, down_threshold=-0.1
            ),
            detector_input=replace(
                project.draft.settings_for("ratio").detector_input,
                lowpass_cutoff_hz=0.01,
            ),
        )
    )
    saved = project.save(changed)
    assert saved.base_revision != changed.base_revision
    reopened = Project.open(project.path).draft
    assert reopened.settings_file == changed.settings_file
    before = analyze(
        changed.observation("Second", "R2", "ratio"), changed.settings_file
    )
    after = analyze(
        reopened.observation("Second", "R2", "ratio"), reopened.settings_file
    )
    assert before == after
    assert after.baseline.status == "ok"
    grid = after.peak.segments[0].filter_grid
    assert grid is not None
    assert grid.status == "ok"
    with pytest.raises(ProjectConflictError, match="revision"):
        stale.save(_trim(stale.draft))
    assert (
        project.save(saved.undo()).settings_for("ratio").baseline == BaselineSettings()
    )


def test_recovery_preserves_external_edit_and_journal(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from oscarkit import project as files

    _, draft = _starter(tmp_path)
    project = Project.create(tmp_path / "saved", draft)
    pending = _trim(project.draft).exclude("First", "R2", _REASON)
    replace_file = files._replace_file

    def stop(root: Path, file: str, payload: bytes) -> None:
        replace_file(root, file, payload)
        raise OSError("interrupted")

    with monkeypatch.context() as patch:
        patch.setattr(files, "_replace_file", stop)
        with pytest.raises(OSError, match="interrupted"):
            project.save(pending)
    recording = project.path / "recordings" / "starter"
    windows = recording / "windows.csv"
    recoverable = windows.read_bytes()
    edited = _excel_edit(windows)
    with pytest.raises(ProjectConflictError, match=r"windows\.csv"):
        Project.open(project.path)
    assert windows.read_bytes() == edited
    assert _csv_rows(recording / "window_rois.csv")[0]["reason"] == _REASON
    assert (project.path / ".oscarkit" / "pending" / "changes.json").is_file()
    windows.write_bytes(recoverable)
    assert not project.save(pending).dirty
    assert Project.open(project.path).draft.exclusions == pending.exclusions


def test_restoring_an_roi_leaves_only_meaningful_decisions(tmp_path: Path) -> None:
    # The replacement omits R2. Only a note or an exclusion needs a match.
    axis = [0, 1, 2]
    signals = {"R1": [0, 1, 2], "R2": [2, 1, 0]}
    rec = Recording.from_arrays(axis, {"a": signals}, recording_id="example")
    replacement = Recording.from_arrays(
        axis, {"a": {"R1": signals["R1"]}}, recording_id="example"
    )
    mapping = {"R1": "R1", "R2": None}
    draft = Draft.start(rec)
    included = WindowRoi("W1", "R2", include=True)
    assert draft.set_window_roi(included) is draft
    with pytest.raises(ProjectError, match="existing window and ROI"):
        draft.set_window_roi(replace(included, roi_id="missing"))

    excluded = draft.exclude("W1", "R2", "Movement.")
    with pytest.raises(ProjectError, match="Map R2"):
        excluded.reimport_recording(replacement, roi_mapping=mapping)
    restored = excluded.set_window_roi(included)
    assert restored.current.window_rois == ()
    assert not restored.dirty
    assert restored.undo().exclusion_reason("W1", "R2") == "Movement."
    assert (
        restored.reimport_recording(replacement, roi_mapping=mapping).recording
        == replacement
    )

    annotated = draft.set_window_roi(replace(included, notes="Check motion."))
    excluded = annotated.exclude("W1", "R2", "Movement.")
    assert excluded.window_roi("W1", "R2").notes == "Check motion."
    saved = Project.create(tmp_path / "saved", annotated)
    with pytest.raises(ProjectError, match="Map R2"):
        Project.open(saved.path).draft.reimport_recording(
            replacement, roi_mapping=mapping
        )


def test_reimport_reorders_named_rois_and_requires_explicit_mapping(
    tmp_path: Path,
) -> None:
    folder, draft = _starter(tmp_path)
    project = Project.create(
        tmp_path / "saved", _trim(draft).exclude("First", "R2", _REASON)
    )
    with (folder / "recording.csv").open(newline="", encoding="utf-8") as stream:
        rows = list(csv.reader(stream))
    changed = folder / "reordered.csv"
    with changed.open("w", newline="", encoding="utf-8") as stream:
        csv.writer(stream).writerows(
            [row[0], row[2], row[1]] if len(row) == 3 else row for row in rows
        )
    mapping = load_column_mapping(folder / "mapping.toml")
    recording = read_csv(changed, mapping, recording_id="another-file").recording
    assert recording.columns[1].source_column == 2
    plan = project.draft.preview_reimport(recording)
    assert plan.added == plan.missing == plan.ambiguous == ()
    rebound = project.save(project.draft.reimport_recording(recording))
    reopened = Project.open(project.path).draft
    assert reopened.recording.recording_id == draft.recording.recording_id
    assert reopened.exclusion_reason("First", "R2") == _REASON
    assert reopened.observation("Second", "R2", "ratio").values.tobytes() == (
        draft.observation("Second", "R2", "ratio").values.tobytes()
    )

    positional = ColumnMapping(
        header=True,
        time_column=1,
        time_unit="min",
        time_only="mark",
        channels={"ratio": {"R1": 2, "unknown": 3}},
        units={"ratio": "ratio"},
        row_roles={14: "mark"},
    )
    # A different digest forces confirmation even when the file uses the same layout.
    ambiguous_path = folder / "ambiguous.csv"
    ambiguous_path.write_bytes(changed.read_bytes() + b"\r\n")
    recording = read_csv(
        ambiguous_path, positional, recording_id="replacement"
    ).recording
    # Reopening the identical positional input can add the missing report
    # from an earlier project without changing the identity of either ROI.
    legacy = Draft.start(replace(recording, import_issues=None))
    assert legacy.preview_reimport(recording).ambiguous == ()
    refreshed = legacy.reimport_recording(recording)
    assert refreshed.recording.import_issues == recording.import_issues
    assert [c.field for c in refreshed.pending_changes()] == ["Import issues"]
    assert rebound.preview_reimport(recording).missing == ("R2",)
    assert rebound.preview_reimport(recording).ambiguous == ("R1",)
    with pytest.raises(ValueError, match="R1, R2"):
        rebound.reimport_recording(recording)
    with pytest.raises(ValueError, match="row overrides"):
        rebound.reimport_recording(recording, roi_mapping={"R1": "unknown", "R2": "R1"})
    reconciled = rebound.reimport_recording(
        recording,
        roi_mapping={"R1": "unknown", "R2": "R1"},
        confirm_row_roles=True,
    )
    assert reconciled.exclusion_reason("First", "R1") == _REASON
    assert reconciled.exclusion_reason("First", "unknown") is None
    assert Project.open(project.path).draft.exclusions == rebound.exclusions


def test_mark_permission_never_allows_a_shared_sample(tmp_path: Path) -> None:
    _, draft = _starter(tmp_path)
    with pytest.raises(ValueError, match="window Second: a sample cannot belong"):
        draft.set_window(replace(draft.windows[0], end_s=195, allow_mark_crossing=True))
    with pytest.raises(ValueError, match="window Second: it crosses the protocol mark"):
        draft.set_window(replace(draft.windows[1], start_s=190))
    accepted = draft.set_window(
        replace(
            draft.windows[1],
            start_s=190,
            allow_mark_crossing=True,
            notes="",
        )
    )
    assert accepted.windows[1].start_s == 190
    with pytest.raises(ValueError, match="protocol mark"):
        accepted.set_window(replace(accepted.windows[1], allow_mark_crossing=False))


def test_parent_edits_are_one_project_decision(manufactured_project: Project) -> None:
    # The same ROI ID can have different parents in different recordings.
    draft = manufactured_project.draft.select_recording("east")
    changed = draft.set_roi_parents(
        {"east": {"R3": None, "R4": "R2"}, "north": {"R3": "R2"}}
    )
    assert changed.current.rois[2] == replace(draft.current.rois[2], parent_id=None)
    assert changed.current.rois[3].parent_id == "R2"
    assert changed.select_recording("north").current.rois[2].parent_id == "R2"
    assert changed.undo().recordings == draft.recordings
    assert changed.undo().redo().recordings == changed.recordings
    with pytest.raises(ProjectError, match="ROI parents"):
        draft.set_roi_parents({"north": {"R3": "R2"}, "east": {"R1": "R3"}})
    with pytest.raises(ProjectError, match="recording IDs"):
        draft.set_roi_parents({"unknown": {"R1": None}})
    with pytest.raises(ProjectError, match="existing source ROI"):
        draft.set_roi_parents({"east": {"unknown": "R1"}})


def test_multi_recording_scopes_and_two_readout_round_trip(
    manufactured_project: Project,
) -> None:
    saved = Project.open(manufactured_project.path)
    draft = saved.draft.select_recording("east")
    assert len(draft.recordings) == 4
    assert [(r.roi_id, r.parent_id) for r in draft.current.rois[2:]] == [
        ("R3", "R1"),
        ("R4", "R1"),
        ("R5", "R2"),
    ]
    assert dict(draft.current.metadata)["animal"] == "B"
    assert draft.windows[0].condition == "A"
    assert (
        draft.select_recording("west").measure("w1", "R1", "ratio").status == "excluded"
    )
    for readout, unit in (("ratio", "ratio"), ("intensity", "1")):
        measured = draft.measure("w1", "R1", readout).result
        assert measured is not None
        assert measured.baseline.unit == unit
        assert (
            measured
            == manufactured_project.draft.select_recording("east")
            .measure("w1", "R1", readout)
            .result
        )
    changed = (
        draft.set_recording(include=False, reason="Movement.")
        .set_roi(
            Roi(
                roi_id="R3",
                label="child",
                parent_id="R1",
                include=False,
                reason="Blur.",
            )
        )
        .exclude("w1", "R3", "Bleaching.")
    )
    changed = changed.set_window(
        replace(changed.windows[0], include=False, reason="Transition.")
    )
    assert [scope for scope, _ in changed.measure("w1", "R3", "ratio").scopes] == [
        "recording",
        "window",
        "roi",
        "window_roi",
    ]
    assert changed.measure("w1", "R3", "intensity").result is None
    with pytest.raises(ProjectError, match="forest"):
        changed.set_roi(Roi(roi_id="R1", label="root", parent_id="R3"))
    with pytest.raises(ProjectError, match="distinct recording"):
        changed.add_recording(draft.recording)
    saved.save(changed)
    reopened = Project.open(saved.path).draft
    assert reopened.recordings == changed.recordings
    assert reopened.select_recording("south").current.include


def test_saved_rounded_interval_requires_an_explicit_edit(tmp_path: Path) -> None:
    # The old 6 ms rule lost the gap at index 3 of this 3 ms recording.
    # Build its original untagged recording.toml with the old inferred value.
    t = np.array([0, 1, 2, 4, 5, 6]) * 0.003
    rec = Recording.from_arrays(t, {"light": {"R1": np.ones(6)}}, recording_id="fast")
    old = replace(
        rec,
        timebase=replace(
            rec.timebase, sampling_interval_s=0.006, uses_rounded_interval=True
        ),
    )
    rule = AfterGap(readout="light", n_samples=1, reason="Allow settling.")
    draft = Draft.start(old).set_sample_exclusions((rule,))
    path = Project.create(tmp_path / "old", draft).path
    assert "interval_rule" not in (path / "recordings/fast/recording.toml").read_text()
    project = Project.open(path)
    saved = project.draft
    assert saved.recording == old
    assert not saved.observation("W1", "R1", "light").excluded.any()
    assert not saved.dirty
    updated = saved.set_sampling_interval(None)
    assert updated.recording == rec
    assert updated.observation("W1", "R1", "light").excluded.nonzero()[0].tolist() == [
        3
    ]
    assert updated.current.sample_exclusions == (rule,)
    assert updated.request_key("W1", "R1", "light").sampling_interval_s == 0.003
    assert updated.undo().recording == old
    project.save(updated)
    assert Project.open(path).draft.recording == rec
    declared = updated.set_sampling_interval(0.006)
    assert declared.recording.timebase.declared_interval_s == 0.006
    assert not declared.recording.timebase.uses_rounded_interval
    with pytest.raises(ValueError, match="positive, finite"):
        saved.set_sampling_interval(0)


def test_full_clock_exclusions_survive_window_edits_and_recording_undo(
    tmp_path: Path,
) -> None:
    # The gap starts the count at index 3. At 8 s one excluded sample remains.
    rec = Recording.from_arrays(
        [0, 1, 2, 7, 8, 9, 10],
        {"light": {"R1": [1] * 7, "R2": [2] * 7}},
        recording_id="alpha",
        sampling_interval_s=1,
    )
    win = Window(window_id="view", start_s=7, end_s=10)
    draft = Draft.start(rec, windows=(win,))
    rules = (
        AfterGap(readout="light", roi_id="R1", n_samples=2, reason="Allow settling."),
        ExcludedTimeSpan(
            readout="light", roi_id="R2", start_s=9, end_s=9, reason="Marked sample."
        ),
    )
    changed = draft.set_sample_exclusions(rules).set_window(replace(win, start_s=8))
    assert changed.observation("view", "R1", "light").excluded.tolist() == [
        True,
        False,
        False,
    ]
    assert changed.observation("view", "R2", "light").excluded.tolist() == [
        False,
        True,
        False,
    ]
    assert changed.request_key("view", "R1", "light") != draft.request_key(
        "view", "R1", "light"
    )
    project = Project.create(tmp_path / "saved", changed)
    other = replace(rec, recording_id="beta")
    added = project.save(project.draft.add_recording(other))
    assert (
        Project.open(project.path)
        .draft.select_recording("alpha")
        .current.sample_exclusions
        == rules
    )
    project.save(added.undo())
    assert not (project.path / "recordings" / "beta" / "samples.csv").exists()
    assert len(Project.open(project.path).draft.recordings) == 1


def test_span_precision_and_missing_excluded_readout(tmp_path: Path) -> None:
    # float32 0.1 lies just above binary64 0.1. The second sample stays retained.
    rec = Recording.from_arrays(
        [0, 0.1, 0.2, 0.3], {"a": {"root": [0, 1, 2, 3]}}, recording_id="first"
    )
    span = ExcludedTimeSpan(
        readout="a", start_s=cast(float, np.float32(0.1)), end_s=0.2, reason="Marked."
    )
    draft = Draft.start(rec).set_sample_exclusions((span,))
    saved = Project.create(tmp_path / "project", draft)
    assert Project.open(saved.path).draft.observation(
        "W1", "root", "a"
    ).excluded.tolist() == [False, False, True, False]
    with pytest.raises(ProjectError, match="gap_intervals"):
        AfterGap(readout="a", n_samples=1, reason="Marked.", gap_intervals=1)
    with pytest.raises(ProjectError, match="gap_intervals"):
        AfterGap(readout="a", n_samples=1, reason="Marked.", gap_intervals=True)
    other = Recording.from_arrays(
        [0, 0.1], {"b": {"root": [1, 2]}}, recording_id="other"
    )
    omitted = (
        draft.add_recording(other)
        .select_recording("other")
        .set_recording(include=False, reason="Excluded source.")
    )
    assert omitted.measure("W1", "root", "a").status == "excluded"
    assert omitted.measure("W1", "root", "a").observation is None


def test_interrupted_new_recording_recovers_complete_tables(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from oscarkit import project as files

    rec = Recording.from_arrays(
        [1, 2, 3], {"light": {"R": [1, 2, 1]}}, recording_id="first"
    )
    saved = Project.create(tmp_path / "project", Draft.start(rec))
    changed = saved.draft.add_recording(replace(rec, recording_id="second"))
    original = files._replace_file

    def stop(root: Path, name: str, payload: bytes) -> None:
        original(root, name, payload)
        if name.startswith("recordings/second/"):
            raise OSError("interrupted new recording")

    with monkeypatch.context() as patch:
        patch.setattr(files, "_replace_file", stop)
        with pytest.raises(OSError, match="interrupted new recording"):
            saved.save(changed)
    reopened = Project.open(saved.path)
    assert reopened.draft.recordings == changed.recordings
    assert not saved.save(changed).dirty


def test_roi_order_breaks_numeric_and_case_ties() -> None:
    ids = ("R10", "r1", "R2", "R1", "R01", "R")
    rec = Recording.from_arrays(
        [0, 1], {"light": {key: [1, 2] for key in ids}}, recording_id="table"
    )
    assert [r.roi_id for r in Draft.start(rec).current.rois] == [
        "R",
        "R01",
        "R1",
        "r1",
        "R2",
        "R10",
    ]


def test_recordings_share_each_readouts_unit() -> None:
    def recording(key: str, unit: str) -> Recording:
        return Recording.from_arrays(
            [0, 1, 2],
            {"calcium": {"R1": [1, 2, 3]}},
            recording_id=key,
            units={"calcium": unit},
        )

    draft = Draft.start(recording("first", "nM"))
    with pytest.raises(ProjectError, match="readout calcium uses nM"):
        draft.add_recording(recording("second", "µM"))
    assert len(draft.add_recording(recording("third", "unknown")).recordings) == 2


def test_request_key_follows_native_samples_and_source_rows(tmp_path: Path) -> None:
    # In each pair the window holds the same times and values. Its native
    # offset, or the source row of one sample, differs.
    path = tmp_path / "table.csv"
    base = ColumnMapping(
        header=True, time_column="time", time_unit="s", channels={"ratio": {"R1": "R1"}}
    )

    def key(text: str, window: str | None, mapping: ColumnMapping) -> RequestKey:
        path.write_text(text, encoding="utf8")
        windows = (Window(window_id=window, start_s=2, end_s=5),) if window else None
        draft = Draft.start(
            read_csv(path, mapping, recording_id="t").recording, windows=windows
        )
        return draft.request_key(draft.windows[-1].window_id, "R1", "ratio")

    gap = "time,R1\n0,1\n1,\n2,3\n3,4\n4,5\n5,6\n"
    sample, mark = replace(base, time_only="sample"), replace(base, time_only="mark")
    assert key(gap, "w", sample) != key(gap, "w", mark)
    assert key(gap, "w", mark) == key(gap, "w", mark)
    twice = "time,R1\n0,1\n1,2\n1,2\n2,3\n3,4\n4,5\n5,6\n"
    first, second = (replace(base, row_roles={row: "mark"}) for row in (4, 3))
    assert key(twice, None, first) != key(twice, None, second)


def test_excluded_roi_without_the_readout_channel_has_a_request_key() -> None:
    rec = Recording.from_arrays(
        [0, 1, 2],
        {"ratio": {"R1": [1, 2, 3]}, "light": {"R2": [4, 5, 6]}},
        recording_id="r",
    )
    draft = Draft.start(rec)
    with pytest.raises(KeyError):
        draft.request_key("W1", "R2", "ratio")
    roi = next(r for r in draft.current.rois if r.roi_id == "R2")
    excluded = draft.set_roi(replace(roi, include=False, reason="Out of focus."))
    assert excluded.measure("W1", "R2", "ratio").status == "excluded"
    assert excluded.request_key("W1", "R2", "ratio").observation.roi_id == "R2"


def test_a_settings_edit_for_one_readout_keeps_its_note(tmp_path: Path) -> None:
    rec = Recording.from_arrays(
        [0, 1, 2],
        {"ratio": {"R1": [1, 2, 3]}, "light": {"R1": [4, 5, 6]}},
        recording_id="r",
    )
    draft = Draft.start(rec)
    note = SectionNote(section="peak", readout="ratio", text="Shorter pulses.")
    resolved = draft.settings_for("ratio")
    noted = draft.set_settings(
        replace(resolved, section_notes=(note,)), readout="ratio"
    )
    assert noted.dirty
    edited = replace(
        noted.settings_for("ratio"), peak=PeakSettings(span_level=0.3), based_on="lab"
    )
    changed = noted.set_settings(edited, readout="ratio")
    saved = Project.open(Project.create(tmp_path / "p", changed).path).draft
    assert saved.settings_file.notes == (note,)
    assert saved.settings_file.based_on == "lab"
    assert saved.settings_for("ratio").peak.span_level == 0.3
    assert saved.settings_for("light").peak == PeakSettings()


def test_metadata_edits_reject_unknown_ids_and_fields(
    manufactured_project: Project,
) -> None:
    draft = manufactured_project.draft
    # A typo in a row or column must fail even if the new cell is blank.
    with pytest.raises(ProjectError, match="recording IDs"):
        draft.edit_metadata({"absent": {"date": ""}})
    with pytest.raises(ProjectError, match="declared"):
        draft.edit_metadata({"north": {"missing": ""}})
    with pytest.raises(ProjectError, match="existing"):
        draft.edit_metadata(remove_fields=("missing",))
    for name in ("date", "invalid name"):
        with pytest.raises(ProjectError, match="identifier"):
            draft.edit_metadata(add_fields=(name,))
    assert draft.edit_metadata({"north": {"animal": "A"}}) is draft
    assert not draft.pending_changes()
