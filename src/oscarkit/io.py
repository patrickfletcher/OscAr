"""Open a fluorescence recording from Excel or a delimited text table."""

from __future__ import annotations

import csv
import hashlib
import io
import math
import struct
import tomllib
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from importlib.metadata import version
from itertools import pairwise
from pathlib import Path
from typing import Literal, cast

import numpy as np

from oscarkit._metafluor import table as _metafluor
from oscarkit._metafluor.regions import read_roi_outlines as read_roi_outlines
from oscarkit._reader_layout import Column, Role, Row, Table, _cell, _Layout, _text
from oscarkit._reader_layout import ImportIssue as ImportIssue
from oscarkit._reader_layout import ReaderError as ReaderError
from oscarkit.model import (
    ProtocolMark,
    Recording,
    RoiBounds,
    SelectedColumn,
    SignalColumn,
    SourceInfo,
    SourceSelection,
    TimeBase,
)
from oscarkit.settings import load_settings as load_settings

_UNITS = {"min": 60.0, "s": 1.0, "ms": 0.001}


class SheetSelectionError(ReaderError):
    """More than one sheet matches the recording layout."""

    def __init__(self, sheets: Sequence[str]) -> None:
        self.sheets = tuple(sheets)
        super().__init__(f"Select a sheet from {list(sheets)}.")


class MappingRequiredError(ReaderError):
    """The available sheets require explicit column positions or names."""

    def __init__(self, sheets: Sequence[str]) -> None:
        self.sheets = tuple(sheets)
        super().__init__(
            "No matching table. Supply a column mapping for unnamed signals."
        )


@dataclass(frozen=True, slots=True)
class CandidateRow:
    """An ambiguous source row, including its one-based address and cells."""

    row: int
    time_s: float
    cells: tuple[object, ...]
    pattern: Literal["time_only", "numeric_marker"]


class AmbiguousRowsError(ReaderError):
    """Row roles must be supplied before the recording can be used."""

    def __init__(self, candidates: Sequence[CandidateRow]) -> None:
        self.candidates = tuple(candidates)
        rows = ", ".join(str(c.row) for c in candidates)
        super().__init__(f"Specify sample or mark for ambiguous source rows {rows}.")


@dataclass(frozen=True, slots=True, kw_only=True)
class RowOptions:
    """Source conventions for rows with ambiguous signal or mark cells."""

    time_only: Literal["ask", "sample", "mark"] = "ask"
    numeric_marker: Literal["ask", "sample", "mark"] = "ask"
    row_roles: Mapping[int, Role] = field(default_factory=dict)
    missing_values: tuple[str, ...] = ("", "NA", "N/A", "NaN")


@dataclass(frozen=True, slots=True, kw_only=True)
class LayoutOptions(RowOptions):
    """Recognize ROI column headers and optionally rename exported channels."""

    channel_keys: Mapping[str, str] = field(default_factory=dict)


@dataclass(frozen=True, slots=True, kw_only=True)
class ColumnMapping(RowOptions):
    """Map header names or one-based column numbers to channels and ROIs."""

    header: bool
    time_column: Column
    time_unit: Literal["s", "min", "ms"]
    channels: Mapping[str, Mapping[str, Column]]
    units: Mapping[str, str] = field(default_factory=dict)


@dataclass(frozen=True, slots=True)
class ImportResult:
    """The recording and all observations made while reading it."""

    recording: Recording
    issues: tuple[ImportIssue, ...]


def _number(value: object, decimal: str = ".") -> float | None:
    if isinstance(value, bool):
        return None
    try:
        return float(_text(value).replace(decimal, "."))
    except ValueError:
        return None


def _column(column: Column, labels: list[str]) -> int:
    if isinstance(column, int) and not isinstance(column, bool) and column >= 1:
        return column - 1
    if isinstance(column, str) and column and labels.count(column) == 1:
        return labels.index(column)
    raise ReaderError(
        f"Expected a unique header name or one-based column, got {column!r}."
    )


def _layout(
    rows: Table, mapping: ColumnMapping | LayoutOptions, decimal: str
) -> _Layout | None:
    if isinstance(mapping, ColumnMapping):
        refs = [
            mapping.time_column,
            *(c for rois in mapping.channels.values() for c in rois.values()),
        ]
        names = [c for c in refs if isinstance(c, str)]
        if mapping.time_unit not in _UNITS or len(refs) < 2:
            raise ReaderError("Specify a time unit and at least one signal column.")
        header = None
        labels: list[str] = []
        if mapping.header:
            for i, row in enumerate(rows):
                labels = [_text(v) for v in row]
                if names and all(name in labels for name in names):
                    header = i
                    break
                if (
                    not names
                    and all(_text(_cell(row, _column(ref, []))) for ref in refs)
                    and _number(_cell(row, _column(mapping.time_column, [])), decimal)
                    is None
                ):
                    header = i
                    break
            if header is None:
                return None
        elif names:
            raise ReaderError("A headerless table needs one-based column numbers.")
        time = _column(mapping.time_column, labels)
        signals = tuple(
            (key, roi, _column(ref, labels), mapping.units.get(key, "unknown"))
            for key, rois in mapping.channels.items()
            for roi, ref in rois.items()
        )
        if not mapping.header and (
            not rows or _number(_cell(rows[0], time), decimal) is None
        ):
            return None
        width = max((len(row) for row in rows), default=0)
        indices = [time, *(s[2] for s in signals)]
        if len(set(indices)) != len(indices):
            raise ReaderError("Mapped columns must be distinct.")
        if max(indices) >= width:
            return None
        layout = _Layout(header, time, mapping.time_unit, signals, name="explicit")
        return _metafluor.with_conventions(rows, layout)

    return _metafluor.recognize(rows, mapping.channel_keys)


def classify_row(
    options: RowOptions,
    source_row: int,
    occupied: Sequence[int],
    *,
    coincides: bool,
    marker_column: bool,
    numeric: bool,
) -> str:
    """Resolve an original row from its overrides, occupancy and mark convention."""
    if source_row in options.row_roles:
        return options.row_roles[source_row]
    if not occupied:
        return "mark" if coincides else options.time_only
    if marker_column and list(occupied) == [1]:
        return options.numeric_marker if numeric else "mark"
    return "sample"


def _clock_reset(times: list[tuple[int, float]]) -> tuple[int | None, float | None]:
    """Return the row and time of the last restart of the source clock.

    The time column may fall only where the acquisition clock restarts near
    zero, within 1.5 median steps between rows. Any other fall is an error.
    """
    falls = [k for k in range(1, len(times)) if times[k][1] < times[k - 1][1]]
    if not falls:
        return None, None
    steps = [b - a for (_, a), (_, b) in pairwise(times) if b > a]
    limit = 1.5 * float(np.median(steps)) if steps else 0.0
    for k in falls:
        row, time_s = times[k]
        if abs(time_s) > limit:
            raise ReaderError(
                f"Time decreases at row {row} without restarting near zero. "
                "Check the time column."
            )
    return times[falls[-1]]


def _valid_row_role(row: object, role: object) -> bool:
    """Check values from mapping files before relying on the RowOptions types."""
    return type(row) is int and row >= 1 and role in ("sample", "mark")


def _read_rows(
    rows: Table,
    layout: _Layout,
    options: ColumnMapping | LayoutOptions,
    *,
    path: Path,
    source_bytes: bytes,
    sheet: str | None,
    reader: str,
    reader_version: str,
    recording_id: str,
    decimal: str = ".",
    sampling_interval_s: float | None = None,
    dialect: Mapping[str, str] | None = None,
) -> ImportResult:
    if not recording_id.strip():
        raise ReaderError("Supply a recording identifier.")
    if any(
        rule not in {"ask", "sample", "mark"}
        for rule in (options.time_only, options.numeric_marker)
    ) or not all(_valid_row_role(row, role) for row, role in options.row_roles.items()):
        raise ReaderError("Row roles must refer to one-based source rows.")
    header = layout.header
    first = 0 if header is None else header + 1
    labels = [] if header is None else [_text(v) for v in rows[header]]
    issues = list(layout.issues)
    mapped = {layout.time, *(p for _, _, p, _ in layout.signals)}
    for col, label in enumerate(labels):
        if label and col not in mapped:
            issues.append(ImportIssue("unmapped_column", label, first, col + 1))
    scale = _UNITS[layout.unit]
    filled = [
        (i, row, _number(_cell(row, layout.time), decimal))
        for i, row in enumerate(rows[first:], first + 1)
        if any(_text(v) for v in row)
    ]
    reset_row, reset_s = _clock_reset(
        [(i, t * scale) for i, _, t in filled if t is not None and math.isfinite(t)]
    )
    if reset_row is not None:
        issues.append(
            ImportIssue(
                "clock_reset",
                f"The clock restarts at row {reset_row}. Earlier rows are left out.",
                reset_row,
            )
        )
        filled = [item for item in filled if item[0] >= reset_row]
        restart = filled[0][1]
        cells = [
            _number(_cell(restart, col), decimal) for _, _, col, _ in layout.signals
        ]
        if all(value is None for value in cells):
            # A restart row without signal values records the reset itself.
            filled = filled[1:]
    missing = {v.casefold() for v in options.missing_values} | {""}
    timed: list[tuple[int, float, Row, list[int]]] = []
    times_with_signal: set[float] = set()
    for i, row, t in filled:
        if t is None or not math.isfinite(t * scale):
            raise ReaderError(f"Invalid time at row {i}, column {layout.time + 1}.")
        # Use every source column before any channel selection.
        occupied = [
            j
            for j, v in enumerate(row)
            if j != layout.time and _text(v).casefold() not in missing
        ]
        timed.append((i, t * scale, row, occupied))
        if (
            occupied
            and classify_row(
                options,
                i,
                occupied,
                coincides=False,
                marker_column=layout.second_column_marks,
                numeric=len(row) > 1 and _number(row[1], decimal) is not None,
            )
            == "sample"
        ):
            times_with_signal.add(t * scale)
    if unknown := set(options.row_roles) - {i for i, *_ in timed}:
        raise ReaderError(
            f"Row roles refer to rows outside the data: {sorted(unknown)}."
        )
    candidates = []
    samples: list[tuple[int, float, Row]] = []
    marks: list[ProtocolMark] = []
    for i, time_s, row, occupied in timed:
        role = classify_row(
            options,
            i,
            occupied,
            coincides=layout.coincident_marks and time_s in times_with_signal,
            marker_column=layout.second_column_marks,
            numeric=len(row) > 1 and _number(row[1], decimal) is not None,
        )
        if role == "ask":
            candidates.append(
                CandidateRow(
                    i, time_s, tuple(row), "numeric_marker" if occupied else "time_only"
                )
            )
        elif role == "mark":
            marks.append(
                ProtocolMark(
                    source_row=i,
                    time_s=time_s,
                    label=next(
                        (
                            _text(v)
                            for j, v in enumerate(row)
                            if j != layout.time and _text(v)
                        ),
                        "",
                    ),
                )
            )
        else:
            samples.append((i, time_s, row))
    if candidates:
        raise AmbiguousRowsError(candidates)
    if not samples:
        raise ReaderError("No sample rows remain in the selected sheet.")
    for left, right in pairwise(samples):
        if right[1] <= left[1]:
            raise ReaderError(f"Sample time does not increase at row {right[0]}.")
    axis = TimeBase.from_seconds(
        [t for _, t, _ in samples],
        reset_s=reset_s,
        sampling_interval_s=sampling_interval_s,
    )
    if axis.sampling_interval_s and len(samples) >= 3:
        step = samples[-1][1] - samples[-2][1]
        if (
            step < 0.5 * axis.sampling_interval_s
            or step > 1.5 * axis.sampling_interval_s
        ):
            issues.append(
                ImportIssue(
                    "odd_trailing_step", "Retained the final sample.", samples[-1][0]
                )
            )
    columns: list[SignalColumn] = []
    for key, roi, col, unit in layout.signals:
        values = []
        for i, _, row in samples:
            cell = _cell(row, col)
            value = _number(cell, decimal)
            if _text(cell).casefold() in missing:
                value = math.nan
            elif value is None or math.isnan(value):
                issues.append(ImportIssue("nonnumeric_signal", _text(cell), i, col + 1))
                value = math.nan
            elif not math.isfinite(value):
                raise ReaderError(f"Infinite signal at row {i}, column {col + 1}.")
            values.append(value)
        columns.append(
            SignalColumn(
                channel=key,
                roi_id=roi,
                source_column=col + 1,
                label=labels[col] if col < len(labels) else "",
                unit=unit,
                _samples=np.asarray(values, dtype=np.float64).tobytes(),
            )
        )
    selections = tuple(
        SelectedColumn(
            channel=c.channel,
            roi_id=c.roi_id,
            column=c.source_column,
            requested=options.channels[c.channel][c.roi_id]
            if isinstance(options, ColumnMapping)
            else c.label,
            unit=c.unit,
        )
        for c in columns
    )
    selection = SourceSelection(
        layout=layout.name,
        header=header is not None,
        time_column=options.time_column
        if isinstance(options, ColumnMapping)
        else labels[layout.time]
        if labels.count(labels[layout.time]) == 1
        else layout.time + 1,
        columns=selections,
        aliases=tuple(options.channel_keys.items())
        if isinstance(options, LayoutOptions)
        else (),
        local_roi_ids=layout.local_roi_ids,
        time_only=options.time_only,
        numeric_marker=options.numeric_marker,
        row_roles=tuple(sorted(options.row_roles.items())),
        missing_values=options.missing_values,
        dialect=tuple((dialect or {}).items()),
    )
    source = SourceInfo(
        filename=path.name,
        sha256=hashlib.sha256(source_bytes).hexdigest(),
        reader=reader,
        reader_version=reader_version,
        sheet=sheet,
        time_unit=layout.unit,
        time_column=layout.time + 1,
        header_row=None if header is None else header + 1,
        reset_row=reset_row,
        sample_rows=tuple(i for i, _, _ in samples),
        selection=selection,
        attributes=layout.attributes,
    )
    # The project also travels with exports. Keep addresses and consequences
    # there, leaving arbitrary cell contents in the immediate reader result.
    descriptions = {
        "unmapped_column": "Column left out.",
        "nonnumeric_signal": "Signal stored as missing.",
    }
    return ImportResult(
        Recording(
            recording_id=recording_id,
            timebase=axis,
            columns=tuple(columns),
            marks=tuple(marks),
            source=source,
            import_issues=tuple(
                ImportIssue(i.kind, descriptions[i.kind], i.row, i.column)
                if i.kind in descriptions
                else i
                for i in issues
            ),
            _source_bytes=source_bytes,
        ),
        tuple(issues),
    )


def _binary_workbook(data: bytes, sheet: str | None) -> dict[str, Table]:
    """Load binary Excel cells and report decoder failures as source errors."""
    import xlrd  # type: ignore[import-untyped]

    tables: dict[str, Table] = {}
    try:
        with xlrd.open_workbook(file_contents=data, on_demand=True) as book:
            for name in book.sheet_names():
                if sheet is None or name == sheet:
                    table = book.sheet_by_name(name)
                    values = []
                    for row_number in range(table.nrows):
                        row = table.row_values(row_number)
                        for col, kind in enumerate(table.row_types(row_number)):
                            if kind == xlrd.XL_CELL_ERROR:
                                row[col] = xlrd.error_text_from_code.get(
                                    row[col], "#ERROR"
                                )
                            elif kind == xlrd.XL_CELL_BOOLEAN:
                                row[col] = bool(row[col])
                            elif kind == xlrd.XL_CELL_DATE:
                                row[col] = xlrd.xldate_as_datetime(
                                    row[col], book.datemode
                                )
                        values.append(row)
                    tables[name] = values
    # A truncated sector table can make xlrd index beyond the available file.
    except (xlrd.compdoc.CompDocError, xlrd.XLRDError, struct.error, IndexError) as exc:
        raise ReaderError(
            "Cannot read the binary Excel workbook. Check that it opens "
            "in Excel and save a new copy."
        ) from exc
    return tables


def read_workbook(
    path: Path | str,
    mapping: ColumnMapping | LayoutOptions | None = None,
    *,
    sheet: str | None = None,
    recording_id: str,
    sampling_interval_s: float | None = None,
) -> ImportResult:
    """Read binary Excel or Office Open XML, recognizing the table from its cells.

    A headerless sheet needs an explicit column mapping. AmbiguousRowsError
    exposes the source rows for a script or desktop to resolve together.
    """
    path = Path(path)
    data = path.read_bytes()
    options = mapping if mapping is not None else LayoutOptions()
    tables: dict[str, Table] = {}
    try:
        if data.startswith(bytes.fromhex("D0CF11E0A1B11AE1")):
            reader = "xlrd"
            tables = _binary_workbook(data, sheet)
        elif data.startswith(b"PK"):
            import openpyxl  # type: ignore[import-untyped]

            reader = "openpyxl"
            workbook = openpyxl.load_workbook(
                io.BytesIO(data), read_only=True, data_only=True
            )
            try:
                for ws in workbook.worksheets:
                    if sheet is None or ws.title == sheet:
                        tables[ws.title] = list(ws.values)
            finally:
                workbook.close()
        else:
            raise ReaderError("Unrecognized Excel file format.")
    except ImportError as exc:
        raise ImportError("Install oscarkit[excel] to open Excel files.") from exc
    if sheet is not None and sheet not in tables:
        raise ReaderError(f"Sheet {sheet!r} does not exist.")
    matches = [
        (name, rows, layout)
        for name, rows in tables.items()
        if (layout := _layout(rows, options, ".")) is not None
    ]
    if not matches:
        raise MappingRequiredError(tuple(tables))
    if len(matches) > 1:
        raise SheetSelectionError([name for name, _, _ in matches])
    name, rows, layout = matches[0]
    return _read_rows(
        rows,
        layout,
        options,
        path=path,
        source_bytes=data,
        sheet=name,
        reader=reader,
        reader_version=version(reader),
        recording_id=recording_id,
        sampling_interval_s=sampling_interval_s,
    )


def read_csv(
    path: Path | str,
    mapping: ColumnMapping | LayoutOptions | None = None,
    *,
    recording_id: str,
    sampling_interval_s: float | None = None,
    delimiter: str = ",",
    decimal: str = ".",
    encoding: str = "utf-8-sig",
) -> ImportResult:
    """Apply the same column and row conventions to a delimited text file."""
    path = Path(path)
    data = path.read_bytes()
    if len(decimal) != 1 or len(delimiter) != 1 or decimal == delimiter:
        raise ReaderError("Use different one-character decimal and column separators.")
    rows = list(
        csv.reader(io.StringIO(data.decode(encoding), newline=""), delimiter=delimiter)
    )
    options = mapping or LayoutOptions()
    layout = _layout(rows, options, decimal)
    if layout is None:
        raise ReaderError("The CSV does not match the supplied column mapping.")
    return _read_rows(
        rows,
        layout,
        options,
        path=path,
        source_bytes=data,
        sheet=None,
        reader="csv",
        reader_version="1",
        recording_id=recording_id,
        sampling_interval_s=sampling_interval_s,
        decimal=decimal,
        dialect={"delimiter": delimiter, "decimal": decimal, "encoding": encoding},
    )


def column_mapping(recording: Recording) -> ColumnMapping:
    """Express a resolved file layout as an explicit mapping with the same row rules."""
    source = recording.source
    selection = source.selection
    if source.reader == "arrays":
        raise ReaderError("An array recording has no source table.")
    channels: dict[str, dict[str, Column]] = {}
    for col in selection.columns:
        channels.setdefault(col.channel, {})[col.roi_id] = col.requested
    return ColumnMapping(
        header=selection.header,
        time_column=selection.time_column,
        time_unit=cast(Literal["s", "min", "ms"], source.time_unit),
        channels=channels,
        units={c.channel: c.unit for c in selection.columns},
        time_only=selection.time_only,
        numeric_marker=selection.numeric_marker,
        row_roles=dict(selection.row_roles),
        missing_values=selection.missing_values,
    )


def load_column_mapping(path: Path | str) -> ColumnMapping:
    """Load the same explicit TOML column mapping used by scripts and the desktop."""
    data = tomllib.loads(Path(path).read_text(encoding="utf-8"))
    if "row_roles" in data:
        data["row_roles"] = {int(k): v for k, v in data["row_roles"].items()}
    return ColumnMapping(**data)


def resolve_roi_bounds(recording: Recording) -> tuple[RoiBounds, ...]:
    """Match saved ROI headers to the original signal headings.

    Return the available boxes in pixels, ordered by first signal column.
    Each match must be unique in both directions across all channels.
    An assigned ROI ID or a column position alone cannot locate a signal.
    """
    boxes = _metafluor.roi_boxes(recording.source.roi_headers)
    attachment = recording.roi_outlines
    if not boxes and attachment is None:
        return ()
    polygons = {p.source_roi_id: p for p in attachment.polygons} if attachment else {}
    sources: dict[str, set[str | None]] = {}
    targets: dict[str, set[str]] = {}
    for column in recording.columns:
        source = _metafluor.roi_key(column.label)
        sources.setdefault(column.roi_id, set()).add(source)
        if source is not None:
            targets.setdefault(source, set()).add(column.roi_id)

    matched = []
    for roi, candidates in sources.items():
        if len(candidates) != 1:
            continue
        (key,) = candidates
        if key is None or key not in boxes or len(targets[key]) != 1:
            continue
        polygon = polygons.get(key)
        if attachment and (not polygon or polygon.box_px != boxes[key]):
            raise ReaderError(
                f"{attachment.filename} does not match the workbook box for {key}. "
                "Check that both files come from the same acquisition."
            )
        x, y, width, height = boxes[key]
        matched.append(
            RoiBounds(
                roi_id=roi,
                source_roi_id=key,
                x_px=x,
                y_px=y,
                width_px=width,
                height_px=height,
                vertices_px=polygon.vertices_px if polygon else (),
            )
        )
    if attachment and not matched:
        raise ReaderError(
            "No measured ROI has a unique workbook box to verify the outlines."
        )
    return tuple(matched)


def _named_rois(recording: Recording) -> set[str]:
    """Find ROIs whose source labels establish identity across imports."""
    selection = recording.source.selection
    named, uncertain = set(), set()
    for column in selection.columns:
        label = next(
            c.label for c in recording.columns if c.source_column == column.column
        )
        names = _metafluor.source_names(label)
        source_name = names[0] if names else label
        if (
            isinstance(column.requested, str)
            and source_name.casefold() == column.roi_id.casefold()
            and not _metafluor.is_local_label(source_name)
        ):
            named.add(column.roi_id)
        else:
            uncertain.add(column.roi_id)
    return named - uncertain


def reimport_channel_keys(recording: Recording) -> dict[str, str]:
    """Return the `LayoutOptions` channel keys that read a replacement source.

    Saved aliases and unambiguous channel names carry over, so the replacement
    keeps the recording's channel keys.
    """
    aliases = {name: {key} for name, key in recording.source.selection.aliases}
    for column in recording.columns:
        if match := _metafluor.source_names(column.label):
            aliases.setdefault(match[1], set()).add(column.channel)
    return {name: next(iter(keys)) for name, keys in aliases.items() if len(keys) == 1}


__all__ = [
    "AmbiguousRowsError",
    "CandidateRow",
    "ColumnMapping",
    "ImportIssue",
    "ImportResult",
    "LayoutOptions",
    "MappingRequiredError",
    "ReaderError",
    "RowOptions",
    "SheetSelectionError",
    "classify_row",
    "column_mapping",
    "load_column_mapping",
    "load_settings",
    "read_csv",
    "read_roi_outlines",
    "read_workbook",
    "reimport_channel_keys",
    "resolve_roi_bounds",
]
