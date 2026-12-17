"""Encode the first single-recording project schema."""

from __future__ import annotations

import csv
import io
import json
import tomllib
from collections.abc import Iterable
from dataclasses import asdict
from itertools import chain

import numpy as np

from oscarkit.io import _parse_settings
from oscarkit.model import (
    ProtocolMark,
    Recording,
    SignalColumn,
    SourceInfo,
    TimeBase,
    Window,
)
from oscarkit.session import Exclusion, _State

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
        f"{key} = "
        + json.dumps(value, ensure_ascii=False).replace("\x7f", "\\u007f")
        + "\n"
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
    settings = asdict(state.settings)
    detector = settings.pop("detector_input")
    peak = settings.pop("peak")
    plateau = settings.pop("plateau")
    support = settings.pop("support")
    spectral = settings.pop("spectrum")
    bands = spectral.pop("bands")
    agreement = settings.pop("agreement")
    baseline_table = ""
    if isinstance(settings["baseline"], dict):
        baseline = settings.pop("baseline")
        trend = baseline.pop("trend")
        baseline_table = "\n[baseline]\n" + _toml_fields(baseline)
        if trend is not None:
            baseline_table += "\n[baseline.trend]\n" + _toml_fields(trend)
    files = {
        SETTINGS: (
            _toml_fields(settings)
            + baseline_table
            + "\n[detector_input]\n"
            + _toml_fields(detector)
            + "\n[peak]\n"
            + _toml_fields(peak)
            + "\n[plateau]\n"
            + _toml_fields(plateau)
            + "\n[support]\n"
            + _toml_fields(support)
            + "\n[agreement]\n"
            + _toml_fields(agreement)
            + "\n[spectrum]\n"
            + _toml_fields(spectral)
            + "".join("\n[[spectrum.bands]]\n" + _toml_fields(band) for band in bands)
        ).encode("utf-8"),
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
    for name in ("sample_rows", "wavelengths", "region_headers"):
        fields[name] = tuple(fields[name])
    for name in ("sheet", "header_row", "reset_row"):
        fields.setdefault(name, None)
    source = SourceInfo(**fields)
    samples = csv.reader(io.StringIO(files[SAMPLES].decode("utf-8"), newline=""))
    header = next(samples)
    data = np.array(
        [[float(value) if value else np.nan for value in row] for row in samples],
        dtype=np.float64,
    )
    if data.shape != (len(source.sample_rows), len(metadata["columns"]) + 1):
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
        _parse_settings(files[SETTINGS].decode("utf-8")),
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
