"""Recorded polygons attach only to signals with matching source evidence."""

import hashlib
from dataclasses import replace
from pathlib import Path

import pytest
from tests.workbooks import write_roi_pair

from oscarkit import (
    Draft,
    Project,
    Recording,
    read_roi_outlines,
    read_workbook,
    resolve_roi_bounds,
)


def test_recorded_outlines_round_trip_without_changing_observations(
    tmp_path: Path,
) -> None:
    book, file = write_roi_pair(tmp_path / "first")
    rec = read_workbook(book, recording_id="trial").recording
    draft = Draft.start(rec)
    request = draft.request_key("W1", "R1", "R1")
    shapes = read_roi_outlines(file, image_size_px=(225, 110))
    assert shapes.filename == file.name
    assert shapes.sha256 == hashlib.sha256(file.read_bytes()).hexdigest()
    attached = draft.set_roi_outlines(shapes)
    assert attached.request_key("W1", "R1", "R1") == request
    # R3 has an outline and no measured signal. The L spans x and y 10..109.
    one, two = resolve_roi_bounds(attached.recording)
    assert (one.roi_id, one.width_px, one.height_px) == ("R1", 100, 100)
    assert one.vertices_px == (
        (10, 10),
        (109, 10),
        (109, 39),
        (38, 39),
        (38, 109),
        (10, 109),
    )
    assert two.roi_id == "R2"
    assert two.vertices_px[0] == (184, 14)
    assert attached.undo().recording == rec
    project = Project.create(tmp_path / "project", attached)
    book.unlink()
    file.unlink()
    restored = Project.open(project.path).draft
    assert restored.recording == attached.recording
    assert restored.set_roi_outlines(None).recording == rec
    # Reorder both source columns. The L and its sample must still belong to R1.
    other, _ = write_roi_pair(tmp_path / "second", reverse=True)
    replacement = read_workbook(other, recording_id="other").recording
    moved = restored.reimport_recording(replacement)
    assert resolve_roi_bounds(moved.recording) == (two, one)
    assert moved.recording.channel_values("R1", "R1")[13] == 1
    project.save(moved)
    assert Project.open(project.path).draft.recording == moved.recording


@pytest.mark.parametrize(
    ("old", "new"),
    [
        ("6 4 184", "6 5 184"),  # Missing x and y pair
        ("0 5,", "0 12,"),  # Unknown shape
        ("7 2", "7 1"),  # Duplicate candidate number
        ("7 2", "7 2, 7 1"),  # Repeated field
        ("2 144 14", "2 145 14"),  # Origin conflicts with vertices
        ("6 4 0 0 20 0 0 30 0 0", "6 3 0 0 20 0 10 0"),  # Collinear
        ("6 4 0 0 20 0 0 30 0 0", "6 4 0 0 20 0 20 30 20 0"),  # Retraced
    ],
)
def test_invalid_outline_records_are_rejected(
    tmp_path: Path, old: str, new: str
) -> None:
    _, file = write_roi_pair(tmp_path)
    file.write_text(file.read_text().replace(old, new), encoding="ascii")
    with pytest.raises(ValueError, match=r"Invalid ROI record|distinct source ROI"):
        read_roi_outlines(file)


def test_outline_matching_checks_frame_and_workbook_on_every_attachment(
    tmp_path: Path,
) -> None:
    book, file = write_roi_pair(tmp_path)
    # The last occupied x pixel is 224, requiring width 225.
    with pytest.raises(ValueError, match="dimensions"):
        read_roi_outlines(file, image_size_px=(224, 110))
    shapes = read_roi_outlines(file)
    assert shapes.image_size_px is None
    draft = Draft.start(read_workbook(book, recording_id="trial").recording)
    no_headers = Recording.from_arrays(
        [0, 1], {"R1": {"R1": [1, 2]}}, recording_id="plain"
    )
    with pytest.raises(ValueError, match="unique workbook box"):
        Draft.start(no_headers).set_roi_outlines(shapes)
    # The maximum x of R2 now differs by one pixel.
    file.write_text(file.read_text().replace("224 59", "223 59"), encoding="ascii")
    with pytest.raises(ValueError, match="R2"):
        draft.set_roi_outlines(read_roi_outlines(file))
    current = draft.set_roi_outlines(shapes)
    other = replace(
        draft.recording, source=replace(draft.recording.source, attributes=())
    )
    with pytest.raises(ValueError, match="unique workbook box"):
        current.reimport_recording(other)
    assert current.recording.roi_outlines == shapes


def test_opening_a_cohort_requires_shared_channels(tmp_path: Path) -> None:
    # One acquisition has only a ratio. The second adds a channel which
    # would be lost if we let the first workbook choose all the readouts.
    book, _ = write_roi_pair(tmp_path)
    first = read_workbook(book, recording_id="first").recording
    second = Recording.from_arrays(
        [0, 1], {"R1": {"R1": [1, 2]}, "extra": {"R1": [0, 3]}}, recording_id="second"
    )
    with pytest.raises(ValueError, match="different channels"):
        Draft.start(first, additional_recordings=(second,))
