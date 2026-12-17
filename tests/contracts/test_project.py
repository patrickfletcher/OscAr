"""Exercise the manufactured session through the public Python entry points."""

from __future__ import annotations

import csv
import json
import subprocess
import sys
from dataclasses import asdict, replace
from pathlib import Path
from typing import Literal

import numpy as np
import pytest

from oscarkit import Draft, Project, ProjectConflictError, analyze, create_example
from oscarkit.io import (
    ColumnMapping,
    load_column_mapping,
    load_settings,
    read_csv,
    read_workbook,
)
from oscarkit.model import Observation, ObservationKey, Window
from oscarkit.settings import (
    AnchoredButterworthTrend,
    BaselineSettings,
    PlateauSettings,
)


def _starter(tmp_path: Path) -> tuple[Path, Draft]:
    folder = create_example(tmp_path / "starter")
    recording = read_workbook(
        folder / "recording.xlsx",
        load_column_mapping(folder / "mapping.toml"),
        recording_id="starter",
    ).recording
    draft = Draft.start(recording, load_settings(folder / "settings.toml"))
    return folder, draft.set_window(
        Window(window_id="First", start_s=15, end_s=180)
    ).set_window(Window(window_id="Second", start_s=195, end_s=555))


def _trim(draft: Draft) -> Draft:
    return draft.set_window(
        Window(window_id="First", start_s=30, end_s=165, note="Trim the window edges.")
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
        roi: analyze(draft.observation("Second", roi, "ratio"), draft.settings).peak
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
            cadence_s=rec.timebase.cadence_s,
            sample_offset=int(indices[0]),
            unit="ratio",
            key=ObservationKey(
                recording_id="starter", window_id="First", roi_id="R1", readout="ratio"
            ),
        ),
        draft.settings,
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
    "peak": asdict(analyze(first, draft.settings).peak),
    "reason": control.exclusion_reason,
    "status": analyze(control, draft.settings).peak.status,
    "other": {
        roi: asdict(analyze(obs, draft.settings).peak) for roi, obs in second.items()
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
    recording = project.path / "recordings" / "recording"
    assert float(_csv_rows(recording / "windows.csv")[0]["start_s"]) == 30
    assert _csv_rows(recording / "exclusions.csv") == []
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
    rows[0]["note"] = "Entered in Excel"
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=tuple(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return path.read_bytes()


def test_external_csv_edit_preserves_file_and_draft(tmp_path: Path) -> None:
    _, draft = _starter(tmp_path)
    project = Project.create(tmp_path / "saved", draft)
    windows = project.path / "recordings" / "recording" / "windows.csv"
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
        "constant_subtract",
        BaselineSettings(
            trend=AnchoredButterworthTrend(
                transition_hz=0.005, max_interpolation_gap_s=30
            ),
            correction="fractional",
        ),
    ],
)
def test_settings_save_and_stale_editor(
    tmp_path: Path, baseline: BaselineSettings | Literal["constant_subtract"]
) -> None:
    _, draft = _starter(tmp_path)
    project = Project.create(tmp_path / "saved", draft)
    stale = Project.open(project.path)
    changed = project.draft.set_settings(
        replace(
            project.draft.settings,
            baseline=baseline,
            plateau=PlateauSettings(
                threshold_method="absolute", up_threshold=0.2, down_threshold=-0.1
            ),
            detector_input=replace(
                project.draft.settings.detector_input, lowpass_cutoff_hz=0.01
            ),
        )
    )
    saved = project.save(changed)
    assert saved.base_revision != changed.base_revision
    reopened = Project.open(project.path).draft
    assert reopened.settings == changed.settings
    before = analyze(changed.observation("Second", "R2", "ratio"), changed.settings)
    after = analyze(reopened.observation("Second", "R2", "ratio"), reopened.settings)
    assert before == after
    assert after.baseline.status == "ok"
    grid = after.peak.segments[0].filter_grid
    assert grid is not None
    assert grid.status == "ok"
    with pytest.raises(ProjectConflictError, match="revision"):
        stale.save(_trim(stale.draft))
    assert project.save(saved.undo()).settings.resolved_baseline == BaselineSettings()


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
    recording = project.path / "recordings" / "recording"
    windows = recording / "windows.csv"
    recoverable = windows.read_bytes()
    edited = _excel_edit(windows)
    with pytest.raises(ProjectConflictError, match=r"windows\.csv"):
        Project.open(project.path)
    assert windows.read_bytes() == edited
    assert _csv_rows(recording / "exclusions.csv") == []
    assert (project.path / ".oscarkit" / "pending" / "changes.json").is_file()
    windows.write_bytes(recoverable)
    assert not project.save(pending).dirty
    assert Project.open(project.path).draft.exclusions == pending.exclusions


def test_reimport_reorders_named_regions_and_requires_explicit_mapping(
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
    assert rebound.preview_reimport(recording).missing == ("R2",)
    assert rebound.preview_reimport(recording).ambiguous == ("R1",)
    with pytest.raises(ValueError, match="R1, R2"):
        rebound.reimport_recording(recording)
    with pytest.raises(ValueError, match="row overrides"):
        rebound.reimport_recording(
            recording, region_mapping={"R1": "unknown", "R2": "R1"}
        )
    reconciled = rebound.reimport_recording(
        recording,
        region_mapping={"R1": "unknown", "R2": "R1"},
        confirm_row_roles=True,
    )
    assert reconciled.exclusion_reason("First", "R1") == _REASON
    assert reconciled.exclusion_reason("First", "unknown") is None
    assert Project.open(project.path).draft.exclusions == rebound.exclusions


def test_rejects_shared_sample_and_unexplained_mark_crossing(tmp_path: Path) -> None:
    _, draft = _starter(tmp_path)
    with pytest.raises(ValueError, match="two windows"):
        draft.set_window(replace(draft.windows[0], end_s=195))
    with pytest.raises(ValueError, match="protocol mark"):
        draft.set_window(replace(draft.windows[1], start_s=190))
    accepted = draft.set_window(
        replace(
            draft.windows[1],
            start_s=190,
            allow_mark_crossing=True,
            note="Keep the pulse.",
        )
    )
    assert accepted.windows[1].start_s == 190
