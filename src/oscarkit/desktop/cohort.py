"""Describe the draft's recording design without requesting measurements."""

import json
from collections import defaultdict
from dataclasses import dataclass

from oscarkit import Draft
from oscarkit.model import Window

# Metadata names are identifiers, so this derived choice cannot mask a field.
BY_PROTOCOL = "window.condition"
type Group = str | tuple[str | None, ...] | None


def condition_label(value: str | None) -> str:
    """Keep a literal label distinct from missing values and display marks."""
    if value is None or not value.strip():
        return "Unlabelled"
    if value == "Unlabelled" or "→" in value or "(excluded)" in value or '"' in value:
        return json.dumps(value, ensure_ascii=False)
    return value


def protocol_text(windows: tuple[Window, ...]) -> tuple[str, str]:
    """Show the ordered conditions and a separate explanation of each window."""
    labels = []
    details = []
    for window in windows:
        label = condition_label(window.condition)
        if not window.include:
            label += " (excluded)"
        labels.append(label)
        details.append(
            " · ".join(filter(None, (window.window_id, label, window.reason)))
        )
    return " → ".join(labels), "\n".join(details)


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
    pending: tuple[str, ...]
    metadata: tuple[str | None, ...]
    unit: str | None
    group: Group


@dataclass(frozen=True, slots=True)
class Counts:
    """Count each recording and known biological unit once in a group."""

    recordings: int
    windows: int
    units: int | None
    missing_ids: int | None


@dataclass(frozen=True, slots=True)
class Contribution:
    """One recording and all its windows for a particular condition."""

    row: RecordingRow
    windows: tuple[Window, ...]


@dataclass(frozen=True, slots=True)
class Cell:
    """Keep counts and their exact sources together for inspection."""

    counts: Counts
    contributions: tuple[Contribution, ...]

    @property
    def shares_units(self) -> bool:
        """Explain why adding the groups would overcount known units."""
        pairs = {
            (e.row.unit, e.row.group)
            for e in self.contributions
            if e.row.unit is not None
        }
        return self.counts.units is not None and len(pairs) > self.counts.units


@dataclass(frozen=True, slots=True)
class ConditionRow:
    """One group per column, plus distinct counts across the whole condition."""

    label: str | None
    total: Cell
    groups: tuple[Cell, ...]


@dataclass(frozen=True, slots=True)
class Cohort:
    """All recordings and each condition in first-appearance order."""

    rows: tuple[RecordingRow, ...]
    total: Counts
    conditions: tuple[ConditionRow, ...]
    groups: tuple[Group, ...]


def known_value(text: str) -> str | None:
    """Keep identifiers exact. Only an absent or all-whitespace field is missing."""
    return text if text.strip() else None


def summarize(
    draft: Draft, unit_field: str | None = None, group_field: str | None = None
) -> Cohort:
    """Count exposures before filtering, with an independent biological unit ID."""
    fields = draft.metadata_fields
    unit = fields.index(unit_field) if unit_field is not None else None
    by_protocol = group_field == BY_PROTOCOL
    index = fields.index(group_field) if group_field and not by_protocol else None
    rows = []
    conditions: dict[str | None, list[Contribution]] = defaultdict(list)
    for entry in draft.recordings:
        top = sum(roi.parent_id is None for roi in entry.rois)
        metadata = dict(entry.metadata)
        values = tuple(known_value(metadata.get(k, "")) for k in fields)
        # Group on exact labels before adding arrows or exclusion annotations.
        sequence = tuple(known_value(w.condition) for w in entry.windows)
        group = (
            sequence if by_protocol else values[index] if index is not None else None
        )
        row = RecordingRow(
            name=entry.recording.recording_id,
            include=entry.include,
            reason=entry.reason,
            notes=entry.notes,
            marks=len(entry.recording.marks),
            windows=entry.windows,
            top_level=top,
            children=len(entry.rois) - top,
            pending=tuple(entry.pending_roi_parents),
            metadata=values,
            unit=values[unit] if unit is not None else None,
            group=group,
        )
        rows.append(row)
        repeats: dict[str | None, list[Window]] = defaultdict(list)
        for label, window in zip(sequence, row.windows, strict=True):
            repeats[label].append(window)
        for label, windows in repeats.items():
            conditions[label].append(Contribution(row, tuple(windows)))

    def cell(entries: tuple[Contribution, ...]) -> Cell:
        # Each entry is a distinct recording. A donor can span several groups.
        windows = sum(len(e.windows) for e in entries)
        ids = [e.row.unit for e in entries]
        counts = Counts(
            len(entries),
            windows,
            len(set(ids) - {None}) if unit is not None else None,
            ids.count(None) if unit is not None else None,
        )
        return Cell(counts, entries)

    groups = tuple(dict.fromkeys(r.group for r in rows)) if group_field else ()
    return Cohort(
        rows=tuple(rows),
        total=cell(tuple(Contribution(r, r.windows) for r in rows)).counts,
        groups=groups,
        conditions=tuple(
            ConditionRow(
                label,
                cell(tuple(entries)),
                tuple(
                    cell(tuple(e for e in entries if e.row.group == key))
                    for key in groups
                ),
            )
            for label, entries in conditions.items()
        ),
    )
