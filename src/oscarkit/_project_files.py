"""Encode and validate the project tables and normalized source files."""

from __future__ import annotations

import csv
import hashlib
import io
import re
import tomllib
from collections.abc import Iterable
from dataclasses import asdict, replace
from itertools import chain

import numpy as np
from numpy.typing import NDArray

from oscarkit._curation import (
    AfterGap,
    ExcludedTimeSpan,
    ProjectState,
    RecordingDecisions,
    Roi,
    SampleExclusion,
    WindowRoi,
    recording_folder,
)
from oscarkit._reader_layout import ImportIssue
from oscarkit.errors import ProjectError
from oscarkit.model import (
    FromChannel,
    ProtocolMark,
    ReadoutSpec,
    Recording,
    RoiOutline,
    RoiOutlines,
    SelectedColumn,
    SignalColumn,
    SourceInfo,
    SourceSelection,
    TimeBase,
    Window,
    infer_sampling_interval,
)
from oscarkit.settings import _toml, parse_settings, settings_text

PROJECT = "project.toml"
SETTINGS = "settings.toml"
RECORDINGS = "recordings.csv"
ROOT_FILES = (PROJECT, SETTINGS, RECORDINGS)
RECORDING_FILES = (
    "recording.toml",
    "samples.csv",
    "marks.csv",
    "windows.csv",
    "rois.csv",
    "window_rois.csv",
    "sample_exclusions.csv",
)


RAW = "raw/"


def _raw_name(key: str, source: SourceInfo | RoiOutlines) -> str:
    """Separate successive versions of the same acquisition filename."""
    filename = recording_folder(source.filename)
    return f"{RAW}{recording_folder(key)}/{source.sha256[:16]}/{filename}"


def _raw_files(recording: Recording) -> dict[str, bytes]:
    files = {}
    outlines = recording.roi_outlines
    for source, data in (
        (recording.source, recording._source_bytes),
        (outlines, outlines._source_bytes if outlines else None),
    ):
        if source is not None and data is not None:
            if hashlib.sha256(data).hexdigest() != source.sha256:
                raise ProjectError(
                    f"The original bytes do not match {source.filename}."
                )
            files[_raw_name(recording.recording_id, source)] = data
    return files


def _restore_raw(recording: Recording, files: dict[str, bytes]) -> Recording:
    # Arrays and normalized export copies can have no original file.
    def content(source: SourceInfo | RoiOutlines) -> bytes | None:
        if not source.filename:
            return None
        data = files.get(_raw_name(recording.recording_id, source))
        if data is not None and hashlib.sha256(data).hexdigest() != source.sha256:
            raise ProjectError(f"The archived file does not match {source.filename}.")
        return data

    outlines = recording.roi_outlines
    if outlines is not None:
        outlines = replace(outlines, _source_bytes=content(outlines))
    return replace(
        recording, _source_bytes=content(recording.source), roi_outlines=outlines
    )


def valid_layout(names: set[str]) -> bool:
    """Require complete tables for each recording and portable directory names."""
    raw = {name for name in names if name.startswith(RAW)}
    for name in raw:
        parts = name.split("/")
        if len(parts) != 4 or not re.fullmatch("[0-9a-f]{16}", parts[2]):
            return False
        recording_folder(parts[1])
        recording_folder(parts[3])
    ids = set()
    for name in names - set(ROOT_FILES) - raw:
        parts = name.split("/")
        if (
            len(parts) != 3
            or parts[0] != "recordings"
            or parts[2] not in RECORDING_FILES
        ):
            return False
        ids.add(recording_folder(parts[1]))
    return (
        bool(ids)
        and len({i.casefold() for i in ids}) == len(ids)
        and names
        == set(ROOT_FILES)
        | raw
        | {f"recordings/{k}/{f}" for k in ids for f in RECORDING_FILES}
    )


def _flag(text: str) -> bool:
    if text not in ("true", "false"):
        raise ProjectError("Use true or false for project inclusion.")
    return text == "true"


def _toml_fields(values: dict[str, object]) -> str:
    return "".join(
        f"{key} = " + _toml(value) + "\n"
        for key, value in values.items()
        if value is not None
    )


def _table(fields: Iterable[str], rows: Iterable[Iterable[object]]) -> bytes:
    stream = io.StringIO(newline="")
    writer = csv.writer(stream)
    writer.writerow(fields)
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8")


def _rows(data: bytes) -> list[dict[str, str]]:
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"), newline="")))


def _signal_header(column: SignalColumn) -> str:
    return "|".join(
        part.replace("%", "%25").replace("|", "%7C")
        for part in (column.channel, column.roi_id)
    )


def _recording_files(state: RecordingDecisions) -> dict[str, bytes]:
    files = {
        "windows.csv": _table(
            (
                "window_id",
                "condition",
                "start_s",
                "end_s",
                "include",
                "notes",
                "reason",
                "allow_mark_crossing",
            ),
            (
                (
                    w.window_id,
                    w.condition,
                    float(w.start_s),
                    float(w.end_s),
                    str(w.include).lower(),
                    w.notes,
                    w.reason,
                    str(w.allow_mark_crossing).lower(),
                )
                for w in state.windows
            ),
        ),
        "rois.csv": _table(
            ("roi_id", "label", "parent_id", "include", "reason", "notes"),
            (
                (
                    r.roi_id,
                    r.label,
                    r.parent_id,
                    str(r.include).lower(),
                    r.reason,
                    r.notes,
                )
                for r in state.rois
            ),
        ),
        "window_rois.csv": _table(
            ("window_id", "roi_id", "include", "reason", "notes"),
            (
                (r.window_id, r.roi_id, str(r.include).lower(), r.reason, r.notes)
                for r in state.window_rois
            ),
        ),
        "sample_exclusions.csv": _table(
            (
                "kind",
                "readout",
                "roi_id",
                "start_s",
                "end_s",
                "n_samples",
                "gap_intervals",
                "reason",
            ),
            (
                ("span", r.readout, r.roi_id, r.start_s, r.end_s, None, None, r.reason)
                if isinstance(r, ExcludedTimeSpan)
                else (
                    "after_gap",
                    r.readout,
                    r.roi_id,
                    None,
                    None,
                    r.n_samples,
                    r.gap_intervals,
                    r.reason,
                )
                for r in state.sample_exclusions
            ),
        ),
    }
    rec = state.recording
    axis = rec.timebase
    metadata = _toml_fields(
        {
            "elapsed_zero_s": axis.elapsed_zero_s,
            "origin": axis.origin,
            "sampling_interval_s": axis.sampling_interval_s,
            "declared_interval_s": axis.declared_interval_s,
            "interval_rule": (
                "grouped"
                if axis.declared_interval_s is None and not axis.uses_rounded_interval
                else None
            ),
            "import_issues": (
                [asdict(issue) for issue in rec.import_issues]
                if rec.import_issues is not None
                else None
            ),
        }
    )
    metadata += "\n[source]\n" + _toml_fields(asdict(rec.source))
    if rec.roi_outlines is not None:
        outlines = asdict(rec.roi_outlines)
        del outlines["_source_bytes"]
        metadata += "\n[roi_outlines]\n" + _toml_fields(outlines)
    for col in rec.columns:
        metadata += "\n[[columns]]\n" + _toml_fields(
            {
                "channel": col.channel,
                "roi_id": col.roi_id,
                "source_column": col.source_column,
                "label": col.label,
                "unit": col.unit,
            }
        )
    files.update(
        {
            "recording.toml": metadata.encode("utf-8"),
            "samples.csv": _table(
                chain(("time_s",), map(_signal_header, rec.columns)),
                (
                    ("" if np.isnan(value) else float(value) for value in row)
                    for row in zip(
                        axis.time_s, *(col.values for col in rec.columns), strict=True
                    )
                ),
            ),
            "marks.csv": _table(
                ("source_row", "time_s", "label"),
                ((m.source_row, float(m.time_s), m.label) for m in rec.marks),
            ),
        }
    )
    return files


def encode(state: ProjectState, *, include_source: bool = True) -> dict[str, bytes]:
    """Serialize one complete project, optionally omitting normalized samples."""
    project = _toml_fields(
        {
            "project_id": state.project_id,
            "metadata_fields": state.metadata_fields,
        }
    )
    for readout in state.readouts:
        project += "\n[[readouts]]\n" + _toml_fields(
            {
                "key": readout.key,
                "label": readout.label,
                "channel": readout.expr.channel,
                "unit": readout.unit,
            }
        )
    files = {
        PROJECT: project.encode("utf8"),
        SETTINGS: settings_text(state.settings).encode("utf8"),
        RECORDINGS: _table(
            (
                "recording_id",
                "source_file",
                "include",
                "reason",
                "notes",
                *("metadata." + k for k in state.metadata_fields),
            ),
            (
                (
                    d.recording.recording_id,
                    d.recording.source.filename,
                    str(d.include).lower(),
                    d.reason,
                    d.notes,
                    *(dict(d.metadata).get(k, "") for k in state.metadata_fields),
                )
                for d in state.recordings
            ),
        ),
    }
    for entry in state.recordings:
        if include_source:
            files.update(_raw_files(entry.recording))
        prefix = "recordings/" + recording_folder(entry.recording.recording_id) + "/"
        files.update(
            {
                prefix + name: data
                for name, data in _recording_files(entry).items()
                if include_source or name != "samples.csv"
            }
        )
    return files


def _saved_clock(
    times: NDArray[np.float64],
    *,
    saved: float | None,
    declared: float | None,
    reset: float | None,
    rule: str | None,
) -> TimeBase:
    """Verify the saved interval by the rule that produced it."""
    if saved is None or isinstance(saved, bool) or not isinstance(saved, (float, int)):
        raise ProjectError("Missing or invalid saved sampling interval.")
    if rule is not None and (rule != "grouped" or declared is not None):
        raise ProjectError("Unknown or conflicting sampling interval rule.")
    if declared is None and rule is None:
        # Older projects counted steps in minutes to four places. Reproduce
        # that calculation only here, including its discarded short steps.
        steps = np.round(np.diff(times / 60), decimals=4)
        values, counts = np.unique(steps[steps > 0], return_counts=True)
        modes = values[counts == counts.max()] if counts.size else values
        if modes.size != 1 or saved != float(modes[0] * 60):
            raise ProjectError("Saved samples do not match their sampling interval.")
        if saved != infer_sampling_interval(times):
            axis = TimeBase.from_seconds(
                times, reset_s=reset, sampling_interval_s=saved
            )
            return replace(axis, declared_interval_s=None, uses_rounded_interval=True)
    axis = TimeBase.from_seconds(times, reset_s=reset, sampling_interval_s=declared)
    if axis.sampling_interval_s != saved:
        raise ProjectError("Saved samples do not match their sampling interval.")
    return axis


def _decode_recording(files: dict[str, bytes], key: str) -> Recording:
    metadata = tomllib.loads(files["recording.toml"].decode("utf8"))
    fields = metadata["source"]
    fields["sample_rows"] = tuple(fields["sample_rows"])
    fields["attributes"] = tuple((k, tuple(v)) for k, v in fields["attributes"])
    selection = fields.pop("selection")
    for name in ("aliases", "dialect", "row_roles"):
        selection[name] = tuple(tuple(item) for item in selection[name])
    for name in ("local_roi_ids", "missing_values"):
        selection[name] = tuple(selection[name])
    selection["columns"] = tuple(SelectedColumn(**c) for c in selection["columns"])
    fields["selection"] = SourceSelection(**selection)
    for name in ("sheet", "header_row", "reset_row"):
        fields.setdefault(name, None)
    source = SourceInfo(**fields)
    outlines = None
    if "roi_outlines" in metadata:
        info = metadata["roi_outlines"]
        info["polygons"] = tuple(
            RoiOutline(
                source_roi_id=item["source_roi_id"],
                vertices_px=tuple(tuple(pair) for pair in item["vertices_px"]),
            )
            for item in info["polygons"]
        )
        if "image_size_px" in info:
            info["image_size_px"] = tuple(info["image_size_px"])
        outlines = RoiOutlines(**info)
    samples = csv.reader(io.StringIO(files["samples.csv"].decode("utf-8"), newline=""))
    header = next(samples)
    data = np.array(
        [[float(value) if value else np.nan for value in row] for row in samples],
        dtype=np.float64,
    )
    if (
        data.ndim != 2
        or data.shape[1] != len(metadata["columns"]) + 1
        or (source.sample_rows and data.shape[0] != len(source.sample_rows))
    ):
        raise ValueError("Saved samples do not match their source mapping.")
    if np.isinf(data).any():
        raise ValueError("Saved samples contain an infinite value.")
    columns = tuple(
        SignalColumn(**col, _samples=data[:, i].tobytes())
        for i, col in enumerate(metadata["columns"], 1)
    )
    if header != ["time_s", *map(_signal_header, columns)]:
        raise ValueError("Saved sample columns do not match their source mapping.")
    return Recording(
        recording_id=key,
        timebase=_saved_clock(
            data[:, 0],
            saved=metadata.get("sampling_interval_s"),
            declared=metadata.get("declared_interval_s"),
            rule=metadata.get("interval_rule"),
            reset=metadata["elapsed_zero_s"]
            if metadata["origin"] == "clock_reset"
            else None,
        ),
        columns=columns,
        marks=tuple(
            ProtocolMark(
                source_row=int(m["source_row"]),
                time_s=float(m["time_s"]),
                label=m["label"],
            )
            for m in _rows(files["marks.csv"])
        ),
        source=source,
        roi_outlines=outlines,
        import_issues=(
            tuple(ImportIssue(**issue) for issue in metadata["import_issues"])
            if "import_issues" in metadata
            else None
        ),
    )


def _rule(row: dict[str, str]) -> SampleExclusion:
    roi = row["roi_id"] or None
    if row["kind"] == "span":
        return ExcludedTimeSpan(
            readout=row["readout"],
            roi_id=roi,
            reason=row["reason"],
            start_s=float(row["start_s"]),
            end_s=float(row["end_s"]),
        )
    if row["kind"] == "after_gap":
        return AfterGap(
            readout=row["readout"],
            roi_id=roi,
            reason=row["reason"],
            n_samples=int(row["n_samples"]),
            gap_intervals=float(row["gap_intervals"]),
        )
    raise ProjectError("Unknown sample exclusion kind.")


def decode(files: dict[str, bytes]) -> ProjectState:
    """Read every recording and verify curation against native samples."""
    project = tomllib.loads(files[PROJECT].decode("utf8"))
    fields = tuple(project["metadata_fields"])
    readouts = tuple(
        ReadoutSpec(
            key=r["key"],
            label=r["label"],
            expr=FromChannel(r["channel"]),
            unit=r["unit"],
        )
        for r in project["readouts"]
    )
    entries = []
    covered = set(ROOT_FILES) | {name for name in files if name.startswith(RAW)}
    for row in _rows(files[RECORDINGS]):
        key = recording_folder(row["recording_id"])
        prefix = "recordings/" + key + "/"
        group = {name: files[prefix + name] for name in RECORDING_FILES}
        covered.update(prefix + name for name in group)
        recording = _restore_raw(_decode_recording(group, key), files)
        if recording.source.filename != row["source_file"]:
            raise ProjectError(
                "The source filename does not match the recording table."
            )
        entries.append(
            RecordingDecisions(
                recording=recording,
                include=_flag(row["include"]),
                reason=row["reason"],
                notes=row["notes"],
                metadata=tuple(
                    (k, row["metadata." + k]) for k in fields if row["metadata." + k]
                ),
                rois=tuple(
                    Roi(
                        roi_id=r["roi_id"],
                        label=r["label"],
                        parent_id=r["parent_id"] or None,
                        include=_flag(r["include"]),
                        reason=r["reason"],
                        notes=r["notes"],
                    )
                    for r in _rows(group["rois.csv"])
                ),
                windows=tuple(
                    Window(
                        window_id=w["window_id"],
                        condition=w["condition"],
                        start_s=float(w["start_s"]),
                        end_s=float(w["end_s"]),
                        include=_flag(w["include"]),
                        notes=w["notes"],
                        reason=w["reason"],
                        allow_mark_crossing=_flag(w["allow_mark_crossing"]),
                    )
                    for w in _rows(group["windows.csv"])
                ),
                window_rois=tuple(
                    WindowRoi(
                        r["window_id"],
                        r["roi_id"],
                        r["reason"],
                        _flag(r["include"]),
                        r["notes"],
                    )
                    for r in _rows(group["window_rois.csv"])
                ),
                sample_exclusions=tuple(
                    _rule(r) for r in _rows(group["sample_exclusions.csv"])
                ),
            )
        )
    if covered != files.keys():
        raise ProjectError("The recording table and project folders disagree.")
    state = ProjectState(
        project["project_id"],
        tuple(entries),
        parse_settings(files[SETTINGS].decode("utf8")),
        readouts,
        fields,
    )
    state.validate()
    return state
