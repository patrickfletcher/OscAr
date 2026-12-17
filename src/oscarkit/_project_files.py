"""Encode the first single-recording project schema."""

from __future__ import annotations

import csv
import io
import tomllib
from collections.abc import Iterable
from dataclasses import asdict
from itertools import chain

import numpy as np

from oscarkit.model import (
    ProtocolMark,
    Recording,
    SelectedColumn,
    SignalColumn,
    SourceInfo,
    SourceSelection,
    TimeBase,
    Window,
)
from oscarkit.session import Exclusion, _State
from oscarkit.settings import _toml, parse_settings, settings_text

PROJECT = "project.toml"
SETTINGS = "settings.toml"
RECORDING = "recordings/recording/recording.toml"
SAMPLES = "recordings/recording/samples.csv"
MARKS = "recordings/recording/marks.csv"
WINDOWS = "recordings/recording/windows.csv"
EXCLUSIONS = "recordings/recording/exclusions.csv"
MANAGED = (PROJECT, SETTINGS, RECORDING, SAMPLES, MARKS, WINDOWS, EXCLUSIONS)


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


def encode(state: _State, *, include_source: bool) -> dict[str, bytes]:
    """Serialize decisions and, on import, the original normalized samples."""
    files = {
        SETTINGS: settings_text(state.settings).encode("utf-8"),
        WINDOWS: _table(
            ("window_id", "start_s", "end_s", "note", "allow_mark_crossing"),
            (
                (
                    w.window_id,
                    float(w.start_s),
                    float(w.end_s),
                    w.note,
                    int(w.allow_mark_crossing),
                )
                for w in state.windows
            ),
        ),
        EXCLUSIONS: _table(
            ("window_id", "roi_id", "reason"),
            ((e.window_id, e.roi_id, e.reason) for e in state.exclusions),
        ),
    }
    if not include_source:
        return files
    rec = state.recording
    axis = rec.timebase
    metadata = _toml_fields(
        {
            "elapsed_zero_s": axis.elapsed_zero_s,
            "origin": axis.origin,
            "cadence_s": axis.cadence_s,
            "declared_interval_s": axis.declared_interval_s,
        }
    )
    metadata += "\n[source]\n" + _toml_fields(asdict(rec.source))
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
            PROJECT: _toml_fields(
                {"schema_version": 1, "recording_id": rec.recording_id}
            ).encode("utf-8"),
            RECORDING: metadata.encode("utf-8"),
            SAMPLES: _table(
                chain(("time_s",), map(_signal_header, rec.columns)),
                (
                    ("" if np.isnan(value) else float(value) for value in row)
                    for row in zip(
                        axis.time_s, *(col.values for col in rec.columns), strict=True
                    )
                ),
            ),
            MARKS: _table(
                ("source_row", "time_s", "label"),
                ((m.source_row, m.time_s, m.label) for m in rec.marks),
            ),
        }
    )
    return files


def decode(files: dict[str, bytes]) -> _State:
    """Read and validate one complete saved state."""
    project = tomllib.loads(files[PROJECT].decode("utf-8"))
    if project["schema_version"] != 1:
        raise ValueError("This version of OscarKit cannot open that project format.")
    metadata = tomllib.loads(files[RECORDING].decode("utf-8"))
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
    samples = csv.reader(io.StringIO(files[SAMPLES].decode("utf-8"), newline=""))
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
    axis = TimeBase.from_seconds(
        data[:, 0],
        sampling_interval_s=metadata.get("declared_interval_s"),
        reset_s=(
            metadata["elapsed_zero_s"] if metadata["origin"] == "clock_reset" else None
        ),
    )
    if axis.cadence_s != metadata.get("cadence_s"):
        raise ValueError("Saved samples do not match their sampling interval.")
    recording = Recording(
        recording_id=project["recording_id"],
        timebase=axis,
        columns=columns,
        marks=tuple(
            ProtocolMark(
                source_row=int(m["source_row"]),
                time_s=float(m["time_s"]),
                label=m["label"],
            )
            for m in _rows(files[MARKS])
        ),
        source=source,
    )
    state = _State(
        recording,
        parse_settings(
            files[SETTINGS].decode("utf-8"),
            legacy_readout=tuple(dict.fromkeys(c.channel for c in columns)),
        ),
        tuple(
            Window(
                window_id=w["window_id"],
                start_s=float(w["start_s"]),
                end_s=float(w["end_s"]),
                note=w["note"],
                allow_mark_crossing=bool(int(w["allow_mark_crossing"])),
            )
            for w in _rows(files[WINDOWS])
        ),
        tuple(Exclusion(**e) for e in _rows(files[EXCLUSIONS])),
    )
    state.validate()
    return state
