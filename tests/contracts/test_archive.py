"""Raw acquisition copies survive changes to the files and curated decisions."""

import math
import stat
from dataclasses import replace
from pathlib import Path

import pytest
from tests.workbooks import write_roi_pair

from oscarkit import (
    ColumnMapping,
    Draft,
    Project,
    ProjectConflictError,
    WindowRoi,
    read_csv,
    read_roi_outlines,
    read_workbook,
)
from oscarkit import project as storage


def _csv(file: Path, value: int) -> Draft:
    file.write_bytes(f"time,A\r\n0,1\r\n1,{value}\r\n2,3\r\n".encode())
    mapping = ColumnMapping(
        header=True, time_column="time", time_unit="s", channels={"ratio": {"R1": "A"}}
    )
    return Draft.start(read_csv(file, mapping, recording_id="trial").recording)


def test_project_import_report_keeps_locations_without_raw_text(tmp_path: Path) -> None:
    # A nonnumeric cell at B3 and an unused heading at C1. Neither piece
    # of arbitrary worksheet text belongs in the normalized export.
    source = tmp_path / "run.csv"
    source.write_text("time,A,unused label\n0,1,\n1,cell note,\n2,2,\n")
    mapping = ColumnMapping(
        header=True, time_column="time", time_unit="s", channels={"ratio": {"R1": "A"}}
    )
    imported = read_csv(source, mapping, recording_id="A")
    assert {i.message for i in imported.issues} == {"unused label", "cell note"}
    clean = _csv(tmp_path / "clean.csv", 5).recording
    draft = Draft.start(imported.recording, additional_recordings=(clean,))
    project = Project.create(tmp_path / "saved", draft)
    source.unlink()
    reopened = Project.open(project.path)
    assert reopened.draft.select_recording("trial").recording.import_issues == ()
    issues = reopened.draft.recording.import_issues
    assert issues is not None
    assert [(i.kind, i.row, i.column) for i in issues] == [
        ("unmapped_column", 1, 3),
        ("nonnumeric_signal", 3, 2),
    ]
    snapshot = reopened.export(tmp_path / "out", include_samples=True) / "project"
    assert Project.open(snapshot).draft.recording.import_issues == issues
    text = (snapshot / "recordings/A/recording.toml").read_text()
    assert "unused label" not in text
    assert "cell note" not in text


def test_capture_the_actual_import_and_keep_raw_files_out_of_exports(
    tmp_path: Path,
) -> None:
    book, region = write_roi_pair(tmp_path / "first")
    second, _ = write_roi_pair(tmp_path / "second", reverse=True)
    originals = [p.read_bytes() for p in (book, region, second)]
    draft = Draft.start(
        read_workbook(book, recording_id="A").recording,
        additional_recordings=(read_workbook(second, recording_id="B").recording,),
    ).set_roi_outlines(read_roi_outlines(region))
    # An external change before the first save must not become the saved input.
    book.write_bytes(b"changed outside OscarKit")
    region.unlink()
    second.unlink()
    project = Project.create(tmp_path / "saved", draft)
    assert book.read_bytes() == b"changed outside OscarKit"
    raw = project.path / "raw"
    for name, file, expected in zip(
        ("A", "A", "B"), (book, region, second), originals, strict=True
    ):
        (copy,) = (raw / name).glob("*/" + file.name)
        assert copy.read_bytes() == expected
        assert not copy.stat().st_mode & stat.S_IWUSR
    restored = Project.open(project.path)
    clone = Project.create(tmp_path / "new", restored.draft)
    assert {
        f.read_bytes() for f in (clone.path / "raw").rglob("*") if f.is_file()
    } == set(originals)
    folder = restored.export(tmp_path / "out", include_samples=True)
    assert not (folder / "project" / "raw").exists()
    normalized = Project.open(folder / "project")
    assert normalized.draft.recording.raw_filenames == ()
    assert normalized.draft.recording.columns == restored.draft.recording.columns
    assert normalized.draft.recording.source == restored.draft.recording.source
    # A matching normalized replacement must not discard the available
    # originals, including when we save a copy before reopening.
    same = restored.draft.reimport_recording(normalized.draft.recording)
    assert not same.dirty
    assert same.recording.raw_filenames == (book.name, region.name)
    assert same.set_roi_outlines(normalized.draft.recording.roi_outlines) == same
    # Re-importing identical signals can supply previously unavailable raw files.
    restored_raw = normalized.draft.reimport_recording(restored.draft.recording)
    assert restored_raw.dirty
    assert restored_raw.pending_changes()[0].field == "Original files"
    normalized.save(restored_raw)
    assert Project.open(normalized.path).draft.recording == restored.draft.recording
    restored.save(restored.draft.set_roi_outlines(None))
    (kept,) = raw.rglob(region.name)
    assert kept.read_bytes() == originals[1]


def test_new_source_is_append_only_even_after_an_interrupted_save(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    source = tmp_path / "signals.csv"
    initial = _csv(source, 2)
    original = source.read_bytes()
    project = Project.create(tmp_path / "project", initial)
    raw = project.path / "raw" / "trial"
    (first,) = raw.glob("*/signals.csv")
    stamp = first.stat().st_mtime_ns
    replacement = _csv(source, 17)
    changed = project.draft.reimport_recording(
        replacement.recording, roi_mapping={"R1": "R1"}
    )
    publish = storage._replace_file

    def interrupt(root: Path, name: str, data: bytes) -> None:
        publish(root, name, data)
        if name.startswith("raw/"):
            raise OSError("power loss")

    with monkeypatch.context() as patch:
        patch.setattr(storage, "_replace_file", interrupt)
        with pytest.raises(OSError, match="power loss"):
            project.save(changed)
    recovered = Project.open(project.path)
    assert recovered.draft.recording.channel_values("ratio", "R1")[1] == 17
    assert first.stat().st_mtime_ns == stamp
    assert first.read_bytes() == original
    assert {f.read_bytes() for f in raw.glob("*/signals.csv")} == {
        original,
        source.read_bytes(),
    }

    # Check historical copies too. Never repair an external edit by overwriting it.
    first.chmod(0o644)
    first.write_bytes(b"external edit")
    pending = recovered.draft.set_recording(include=True, notes="Keep this")
    with pytest.raises(ProjectConflictError, match="raw/"):
        recovered.save(pending)
    with pytest.raises(ProjectConflictError, match="raw/"):
        Project.open(project.path)
    with pytest.raises(ProjectConflictError, match="raw/"):
        recovered.export(tmp_path / "out")
    assert first.read_bytes() == b"external edit"
    assert pending.current.notes == "Keep this"


def test_net_edits_match_their_scopes_and_undo(manufactured_project: Project) -> None:
    east = manufactured_project.draft.select_recording("east")
    draft = east.set_window_roi(WindowRoi("w2", "R3", "Moved"))
    draft = draft.set_window(replace(east.windows[0], start_s=90))
    draft = draft.select_recording("south").set_recording(include=True, notes="Inspect")
    assert {
        (c.recording_id, c.scope, c.field, c.before, c.after)
        for c in draft.pending_changes()
    } == {
        ("east", "ROI R3 in window w2", "Include", "Yes", "No"),
        ("east", "ROI R3 in window w2", "Reason", "", "Moved"),
        ("east", "Window w1", "Start (s)", "60", "90"),
        ("south", "Recording", "Notes", "", "Inspect"),
    }
    assert draft.undo().undo().undo().pending_changes() == ()
    saved = manufactured_project.save(draft)
    assert saved.pending_changes() == ()
    assert saved.undo().pending_changes()[0].before == "Inspect"


def test_review_identifies_new_meaning_for_identical_csv_bytes(tmp_path: Path) -> None:
    path = tmp_path / "input.csv"
    draft = _csv(path, 9)
    # The replacement maps the very same column by position but now declares
    # the value 9 missing. A file digest alone cannot reveal either change.
    mapping = ColumnMapping(
        header=True,
        time_column="time",
        time_unit="s",
        channels={"ratio": {"R1": 2}},
        missing_values=("9",),
        time_only="sample",
    )
    rec = read_csv(path, mapping, recording_id="trial").recording
    changed = draft.reimport_recording(rec, roi_mapping={"R1": "R1"})
    assert math.isnan(changed.recording.channel_values("ratio", "R1")[1])
    edits = {e.field: e for e in changed.pending_changes()}
    assert edits["Requested column"].before == "Heading A"
    assert edits["Requested column"].after == "Column 2"
    assert edits["Missing values"].after == "'9'"


def test_edits_on_new_recordings_appear_before_the_first_save(tmp_path: Path) -> None:
    draft = _csv(tmp_path / "input.csv", 9)
    new = replace(draft.recording, recording_id="second")
    added = draft.add_recording(new).select_recording("second")
    changed = added.set_recording(include=False, reason="Clock", notes="Check")
    fields = {
        item.field: item.after
        for item in changed.pending_changes()
        if item.scope == "Recording" and item.recording_id == "second"
    }
    assert fields["Include"] == "No"
    assert fields["Reason"] == "Clock"
    assert fields["Notes"] == "Check"


def test_save_review_uses_named_settings_and_units(
    manufactured_project: Project,
) -> None:
    from oscarkit.settings import PolynomialFit

    draft = manufactured_project.draft
    before = draft.settings_for("ratio")
    settings = replace(
        before,
        baseline=replace(before.baseline, fit=PolynomialFit(degree=2)),
        sampling=replace(before.sampling, bridge_max_s=12),
    )
    revised = draft.set_settings(settings, readout="ratio")
    fields = {e.field: (e.before, e.after) for e in revised.pending_changes()}
    assert fields["Polynomial degree"] == ("0", "2")
    assert fields["Maximum bridge (s)"][1] in ("12", "12.0")
