"""Describe the decisions in a draft without serializing its samples."""

from collections.abc import Iterator
from dataclasses import dataclass

from oscarkit._curation import ProjectState, RecordingDecisions
from oscarkit.model import Recording, RoiOutlines, SourceInfo
from oscarkit.settings import _SHARED, SETTING_FIELDS, ProjectSettings, _sections


@dataclass(frozen=True, slots=True)
class PendingChange:
    """A changed field relative to the opened or last saved project."""

    recording_id: str | None
    scope: str
    field: str
    before: str
    after: str


type _Fields = dict[tuple[str, str], object]


def _settings(settings: ProjectSettings) -> _Fields:
    # Use the same shared and readout sections that the settings file records.
    values: _Fields = {("Project", "Based on"): settings.based_on}

    def field(scope: str, key: str, value: object) -> None:
        if isinstance(value, dict):
            for name, child in value.items():
                field(scope, f"{key}.{name}", child)
        elif key == "spectrum.bands" and isinstance(value, tuple):
            for i, band in enumerate(value, 1):
                field(f"{scope} · Band {i}", key, band)
        else:
            info = SETTING_FIELDS.get(key)
            label = info.label if info else key
            if info and info.unit not in {"1", "text", ""}:
                label += f" ({info.unit})"
            values[scope, label] = value

    for readout in settings.readouts:
        for section, fields in _sections(settings.for_readout(readout.key)).items():
            prefix = "Project" if section in _SHARED else readout.key
            for name, value in fields.items():
                scope = f"{prefix} · {section.replace('_', ' ')}"
                field(scope, f"{section}.{name}", value)
    for note in settings.notes:
        values[f"{note.readout or 'Project'} · {note.section}", "Note"] = note.text
    return values


def _source(info: SourceInfo | RoiOutlines) -> str:
    return f"{info.filename or 'Arrays'} · {info.sha256[:16]}"


def _column(request: str | int) -> str:
    return f"Column {request}" if isinstance(request, int) else f"Heading {request}"


def _inputs(recording: Recording) -> _Fields:
    source = recording.source
    selection = source.selection
    values: _Fields = {
        ("Recording", "Original files"): ", ".join(recording.raw_filenames),
        ("Recording", "Source"): _source(source),
        ("Recording", "Sheet"): source.sheet,
        ("Recording", "Sampling interval (s)"): recording.timebase.sampling_interval_s,
        ("Recording", "Declared interval (s)"): recording.timebase.declared_interval_s,
        ("Recording", "Samples"): len(recording.timebase.time_s),
        ("Recording", "Time column"): _column(selection.time_column),
        ("Recording", "Layout"): selection.layout,
        ("Recording", "Column headings"): selection.header,
        ("Recording", "Heading row"): source.header_row,
        ("Recording", "Clock reset row"): source.reset_row,
        ("Recording", "Import issues"): len(recording.import_issues)
        if recording.import_issues is not None
        else None,
        ("Recording", "Missing values"): tuple(
            repr(v) for v in selection.missing_values
        ),
        ("Recording", "Reader"): f"{source.reader} {source.reader_version}",
        ("Recording", "Time unit"): source.time_unit,
        ("Recording", "Row choices"): ", ".join(
            f"{n} {role}" for n, role in source.selection.row_roles
        ),
        ("Recording", "Time only"): source.selection.time_only,
        ("Recording", "Numeric mark"): source.selection.numeric_marker,
        ("Recording", "ROI outlines"): _source(recording.roi_outlines)
        if recording.roi_outlines
        else None,
    }
    for key, value in selection.dialect:
        values["Table", key] = repr(value)
    for mark in recording.marks:
        scope = f"Mark at row {mark.source_row}"
        values[scope, "Time (s)"] = mark.time_s
        values[scope, "Label"] = mark.label
    for col in selection.columns:
        scope = f"ROI {col.roi_id} · {col.channel}"
        values[scope, "Requested column"] = _column(col.requested)
        values[scope, "Column number"] = col.column
        values[scope, "Unit"] = col.unit
    return values


def _fields(entry: RecordingDecisions) -> _Fields:
    values: _Fields = {}
    for k, v in entry.metadata:
        values["Metadata", k] = v
    for i, rule in enumerate(entry.sample_exclusions, start=1):
        values["Sample exclusions", f"Rule {i}"] = rule

    def decision(scope: str, include: bool, reason: str, notes: str) -> None:
        values[scope, "Include"] = include
        values[scope, "Reason"] = reason
        values[scope, "Notes"] = notes

    decision("Recording", entry.include, entry.reason, entry.notes)
    for window in entry.windows:
        scope = f"Window {window.window_id}"
        decision(scope, window.include, window.reason, window.notes)
        values[scope, "Start (s)"] = window.start_s
        values[scope, "End (s)"] = window.end_s
        values[scope, "Condition"] = window.condition
        values[scope, "Allow mark crossing"] = window.allow_mark_crossing
    for roi in entry.rois:
        scope = f"ROI {roi.roi_id}"
        decision(scope, roi.include, roi.reason, roi.notes)
        values[scope, "Parent ROI"] = roi.parent_id
        values[scope, "Label"] = roi.label
    for local in entry.window_rois:
        scope = f"ROI {local.roi_id} in window {local.window_id}"
        decision(scope, local.include, local.reason, local.notes)
    return values


def _text(value: object) -> str:
    if isinstance(value, tuple):
        return ", ".join(_text(item) for item in value)
    if isinstance(value, bool):
        return "Yes" if value else "No"
    return "" if value is None else str(value)


def _compare(name: str | None, old: _Fields, new: _Fields) -> Iterator[PendingChange]:
    for key in dict.fromkeys((*old, *new)):
        scope, field = key
        # A local row is omitted when the ROI is included without notes.
        default = True if field == "Include" and " in window " in scope else None
        before, after = _text(old.get(key, default)), _text(new.get(key, default))
        if before != after:
            yield PendingChange(name, scope, field, before, after)


def changes(saved: ProjectState, current: ProjectState) -> Iterator[PendingChange]:
    """List net changes, excluding navigation and edits that have been undone."""
    if saved.metadata_fields != current.metadata_fields:
        yield PendingChange(
            None,
            "Project",
            "Metadata fields",
            _text(saved.metadata_fields),
            _text(current.metadata_fields),
        )
    if saved.settings != current.settings:
        yield from _compare(
            None, _settings(saved.settings), _settings(current.settings)
        )
    previous = {e.recording.recording_id: e for e in saved.recordings}
    for entry in current.recordings:
        name = entry.recording.recording_id
        old = previous.pop(name, None)
        if old is None:
            yield PendingChange(
                name, "Recording", "Added", "", _source(entry.recording.source)
            )
            yield from _compare(name, {}, _fields(entry))
        elif old != entry:
            if old.recording != entry.recording:
                inputs = tuple(
                    _compare(name, _inputs(old.recording), _inputs(entry.recording))
                )
                # A custom reader can replace data without changing any of
                # the metadata we can describe. Never report a clean draft.
                yield from inputs or (
                    PendingChange(
                        name, "Recording", "Input data", "Previous", "Replaced"
                    ),
                )
            yield from _compare(name, _fields(old), _fields(entry))
    for name, removed in previous.items():
        yield PendingChange(
            name, "Recording", "Removed", _source(removed.recording.source), ""
        )
