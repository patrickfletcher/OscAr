"""Describe the draft's recording design without requesting measurements."""

from collections import defaultdict
from dataclasses import dataclass

from oscarkit import Draft
from oscarkit.model import Window


@dataclass(frozen=True, slots=True)
class RecordingRow:
    """Keep one recording's local decisions, including excluded windows."""

    name: str
    include: bool
    reason: str
    notes: str
    marks: int
    windows: tuple[Window, ...]
    top_level: int
    children: int
    metadata: tuple[str | None, ...]


@dataclass(frozen=True, slots=True)
class Counts:
    """Count each recording and known biological unit once in a group."""

    recordings: int
    windows: int
    units: int | None
    missing_ids: int | None


@dataclass(frozen=True, slots=True)
class Cohort:
    """All recordings and each condition in first-appearance order."""

    rows: tuple[RecordingRow, ...]
    total: Counts
    conditions: tuple[tuple[str | None, Counts], ...]


def _value(text: str) -> str | None:
    # Keep identifiers exact. Only an absent or all-whitespace field is missing.
    return text if text.strip() else None


def summarize(draft: Draft, unit_field: str | None = None) -> Cohort:
    """Count windows in the draft, independently of readouts and inclusion."""
    fields = draft.metadata_fields
    index = fields.index(unit_field) if unit_field is not None else None
    rows = []
    groups: dict[str | None, list[RecordingRow]] = defaultdict(list)
    for entry in draft.recordings:
        top = sum(roi.parent_id is None for roi in entry.rois)
        metadata = dict(entry.metadata)
        row = RecordingRow(
            name=entry.recording.recording_id,
            include=entry.include,
            reason=entry.reason,
            notes=entry.notes,
            marks=len(entry.recording.marks),
            windows=entry.windows,
            top_level=top,
            children=len(entry.rois) - top,
            metadata=tuple(_value(metadata.get(k, "")) for k in fields),
        )
        rows.append(row)
        for window in row.windows:
            groups[_value(window.condition)].append(row)

    def count(group: list[RecordingRow], windows: int) -> Counts:
        # A repeated condition adds a window but no extra recording or unit.
        distinct = {r.name: r for r in group}
        if index is None:
            return Counts(len(distinct), windows, None, None)
        ids = [row.metadata[index] for row in distinct.values()]
        return Counts(len(distinct), windows, len(set(ids) - {None}), ids.count(None))

    return Cohort(
        rows=tuple(rows),
        total=count(rows, sum(len(row.windows) for row in rows)),
        conditions=tuple(
            (key, count(group, len(group))) for key, group in groups.items()
        ),
    )
