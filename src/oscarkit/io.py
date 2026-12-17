"""Open a fluorescence recording from Excel or a delimited text table."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import re
import tomllib
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from importlib.metadata import version
from itertools import pairwise
from pathlib import Path
from typing import Literal

import numpy as np

from oscarkit.model import ProtocolMark, Recording, SignalColumn, SourceInfo, TimeBase
from oscarkit.settings import (
    AgreementSettings,
    AnalysisSettings,
    AnchoredButterworthTrend,
    BaselineSettings,
    DetectorInputSettings,
    FrequencyBand,
    PeakSettings,
    PlateauSettings,
    PolynomialTrend,
    SpectrumSettings,
    SupportSettings,
)

type Row = Sequence[object]
type Table = Sequence[Row]
type Role = Literal["sample", "mark"]
type Column = int | str
_TIME = re.compile(r"time\s*(?:\((min|s|ms)\)|\[(min|s|ms)\]|_(min|s|ms))", re.I)
_SIGNAL = re.compile(r"(R\d+)\s+(.+)", re.I)
_UNITS = {"min": 60.0, "s": 1.0, "ms": 0.001}


class ReaderError(ValueError):
    """The selected sheet or row cannot be interpreted using this mapping."""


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
class MetaFluorOptions(RowOptions):
    """Recognize region-column headers and optionally rename exported channels."""

    channel_keys: Mapping[str, str] = field(default_factory=dict)


@dataclass(frozen=True, slots=True, kw_only=True)
class ColumnMapping(RowOptions):
    """Map header names or one-based column numbers to channels and regions."""

    header: bool
    time_column: Column
    time_unit: Literal["s", "min", "ms"]
    channels: Mapping[str, Mapping[str, Column]]
    units: Mapping[str, str] = field(default_factory=dict)


@dataclass(frozen=True, slots=True)
class ImportIssue:
    """A retained irregularity with a one-based source address when available."""

    kind: str
    message: str
    row: int | None = None
    column: int | None = None


@dataclass(frozen=True, slots=True)
class ImportResult:
    """The recording and all observations made while reading it."""

    recording: Recording
    issues: tuple[ImportIssue, ...]


@dataclass(frozen=True, slots=True)
class _Layout:
    header: int | None  # zero-based internally
    time: int
    unit: str
    signals: tuple[tuple[str, str, int, str], ...]
    acquisition: bool


def _text(value: object) -> str:
    return "" if value is None else str(value).strip()


def _cell(row: Row, column: int) -> object:
    return row[column] if column < len(row) else None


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


def _acquisition(rows: Table, header: int | None) -> bool:
    if header is None:
        return False
    return any(
        re.match(r"R\d+\s+W\d+\b", _text(cell), re.I) for cell in rows[header]
    ) or any(
        _text(cell).lower().startswith(("region ", "wavelength names:", "file: ddelog"))
        for row in rows[:header]
        for cell in row
    )


def _layout(
    rows: Table, mapping: ColumnMapping | MetaFluorOptions, decimal: str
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
        return _Layout(
            header,
            time,
            mapping.time_unit,
            signals,
            time == 0 and _acquisition(rows, header),
        )

    for i, row in enumerate(rows):
        clock = _TIME.fullmatch(_text(_cell(row, 0)))
        signals_by_roi = [
            (col, match)
            for col, cell in enumerate(row[1:], 1)
            if (match := _SIGNAL.fullmatch(_text(cell)))
        ]
        if clock and signals_by_roi:
            unit = next(v.lower() for v in clock.groups() if v)
            signals = tuple(
                (
                    mapping.channel_keys.get(m[2], m[2]),
                    m[1],
                    col,
                    "ratio" if re.fullmatch(r"R\d+", m[2], re.I) else "unknown",
                )
                for col, m in signals_by_roi
            )
            if len({(key, roi) for key, roi, _, _ in signals}) != len(signals):
                raise ReaderError(
                    "A channel and region identify more than one source column."
                )
            return _Layout(i, 0, unit, signals, _acquisition(rows, i))
        if (
            clock
            and _text(_cell(row, 1)).casefold() in {"ratio", "calcium ratio"}
            and not any(_text(cell) for cell in row[2:])
        ):
            unit = next(v.lower() for v in clock.groups() if v)
            return _Layout(i, 0, unit, (("ratio", "R1", 1, "ratio"),), False)
    return None


def _read_rows(
    rows: Table,
    layout: _Layout,
    options: ColumnMapping | MetaFluorOptions,
    *,
    path: Path,
    digest: str,
    sheet: str | None,
    reader: str,
    reader_version: str,
    recording_id: str,
    decimal: str = ".",
    dialect: Mapping[str, str] | None = None,
) -> ImportResult:
    if not recording_id.strip():
        raise ReaderError("Supply a recording identifier.")
    if any(
        rule not in {"ask", "sample", "mark"}
        for rule in (options.time_only, options.numeric_marker)
    ) or any(
        role not in {"sample", "mark"} or type(row) is not int or row < 1
        for row, role in options.row_roles.items()
    ):
        raise ReaderError("Row roles must refer to one-based source rows.")
    header = layout.header
    first = 0 if header is None else header + 1
    labels = [] if header is None else [_text(v) for v in rows[header]]
    issues: list[ImportIssue] = []
    marker_column = layout.acquisition and sum(bool(label) for label in labels) > 2
    assigned_roi = (
        isinstance(options, MetaFluorOptions)
        and len(layout.signals) == 1
        and not _SIGNAL.fullmatch(labels[layout.signals[0][2]])
    )
    if assigned_roi:
        issues.append(
            ImportIssue("local_roi", "Assigned R1 to the sole ratio column.", first, 2)
        )
    mapped = {layout.time, *(p for _, _, p, _ in layout.signals)}
    for col, label in enumerate(labels):
        if label and col not in mapped:
            issues.append(ImportIssue("unmapped_column", label, first, col + 1))
    scale = _UNITS[layout.unit]
    reset_row = None
    reset_s = None
    if layout.acquisition:
        for i in range(first, len(rows)):
            if "clock reset" in _text(_cell(rows[i], 1)).lower():
                reset = _number(_cell(rows[i], layout.time), decimal)
                if reset is None or not math.isfinite(reset):
                    raise ReaderError(f"Invalid reset time at row {i + 1}.")
                reset_row, reset_s = i + 1, reset * scale
        if reset_row is not None:
            issues.append(
                ImportIssue(
                    "clock_reset",
                    f"Post-reset data start at row {reset_row + 1}.",
                    reset_row,
                )
            )
            first = reset_row
    missing = {v.casefold() for v in options.missing_values} | {""}
    timed: list[tuple[int, float, Row, list[int]]] = []
    times_with_signal: set[float] = set()
    for i, row in enumerate(rows[first:], first + 1):
        if not any(_text(v) for v in row):
            continue
        t = _number(_cell(row, layout.time), decimal)
        if t is None or not math.isfinite(t * scale):
            raise ReaderError(f"Invalid time at row {i}, column {layout.time + 1}.")
        # Use every source column before any channel selection.
        occupied = [
            j
            for j, v in enumerate(row)
            if j != layout.time and _text(v).casefold() not in missing
        ]
        timed.append((i, t * scale, row, occupied))
        numeric_sample = options.row_roles.get(i, options.numeric_marker) == "sample"
        if (
            occupied
            and options.row_roles.get(i) != "mark"
            and (occupied != [1] or not marker_column or numeric_sample)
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
        role: str = options.row_roles.get(i, "")
        if not role:
            if not occupied:
                role = (
                    "mark"
                    if layout.acquisition and time_s in times_with_signal
                    else options.time_only
                )
            elif marker_column and occupied == [1]:
                role = (
                    options.numeric_marker
                    if _number(row[1], decimal) is not None
                    else "mark"
                )
            else:
                role = "sample"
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
    axis = TimeBase.from_seconds([t for _, t, _ in samples], reset_s=reset_s)
    if axis.cadence_s and len(samples) >= 3:
        step = samples[-1][1] - samples[-2][1]
        if step < 0.5 * axis.cadence_s or step > 1.5 * axis.cadence_s:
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
    preamble = [
        _text(cell) for row in rows[: header or 0] for cell in row if _text(cell)
    ]
    wavelengths = tuple(
        v
        for line in preamble
        if line.lower().startswith("wavelength names:")
        for v in line.split(":", 1)[1].strip().split("\t")
        if v
    )
    channels: dict[str, dict[str, int]] = {}
    for column in columns:
        channels.setdefault(column.channel, {})[column.roi_id] = column.source_column
    selection: dict[str, object]
    if isinstance(options, ColumnMapping):
        selection = {
            "mode": "explicit",
            "time_column": options.time_column,
            "channels": {key: dict(rois) for key, rois in options.channels.items()},
        }
    else:
        selection = {
            "mode": "metafluor",
            "channel_keys": dict(options.channel_keys),
            "local_roi_ids": ["R1"] if assigned_roi else [],
        }
    saved_options = dict(
        header=header is not None,
        column_selection=selection,
        time_column=layout.time + 1,
        time_unit=layout.unit,
        channels=channels,
        units={c.channel: c.unit for c in columns},
        time_only=options.time_only,
        numeric_marker=options.numeric_marker,
        row_roles=dict(options.row_roles),
        missing_values=options.missing_values,
        **(dialect or {}),
    )
    source = SourceInfo(
        filename=path.name,
        sha256=digest,
        reader=reader,
        reader_version=reader_version,
        sheet=sheet,
        time_unit=layout.unit,
        time_column=layout.time + 1,
        header_row=None if header is None else header + 1,
        reset_row=reset_row,
        sample_rows=tuple(i for i, _, _ in samples),
        options_json=json.dumps(saved_options, sort_keys=True),
        wavelengths=wavelengths,
        region_headers=tuple(s for s in preamble if re.match(r"Region \d+:", s, re.I)),
    )
    return ImportResult(
        Recording(
            recording_id=recording_id,
            timebase=axis,
            columns=tuple(columns),
            marks=tuple(marks),
            source=source,
        ),
        tuple(issues),
    )


def read_workbook(
    path: Path | str,
    mapping: ColumnMapping | MetaFluorOptions | None = None,
    *,
    sheet: str | None = None,
    recording_id: str,
) -> ImportResult:
    """Read binary Excel or Office Open XML, recognizing the table from its cells.

    A headerless sheet needs an explicit column mapping. AmbiguousRowsError
    exposes the source rows for a script or desktop to resolve together.
    """
    path = Path(path)
    data = path.read_bytes()
    options = mapping if mapping is not None else MetaFluorOptions()
    tables: dict[str, Table] = {}
    try:
        if data.startswith(bytes.fromhex("D0CF11E0A1B11AE1")):
            import xlrd  # type: ignore[import-untyped]

            reader = "xlrd"
            book = xlrd.open_workbook(file_contents=data, on_demand=True)
            try:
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
            finally:
                book.release_resources()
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
        digest=hashlib.sha256(data).hexdigest(),
        sheet=name,
        reader=reader,
        reader_version=version(reader),
        recording_id=recording_id,
    )


def read_csv(
    path: Path | str,
    mapping: ColumnMapping,
    *,
    recording_id: str,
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
    layout = _layout(rows, mapping, decimal)
    if layout is None:
        raise ReaderError("The CSV does not match the supplied column mapping.")
    return _read_rows(
        rows,
        layout,
        mapping,
        path=path,
        digest=hashlib.sha256(data).hexdigest(),
        sheet=None,
        reader="csv",
        reader_version="1",
        recording_id=recording_id,
        decimal=decimal,
        dialect={"delimiter": delimiter, "decimal": decimal, "encoding": encoding},
    )


def load_column_mapping(path: Path | str) -> ColumnMapping:
    """Load the same explicit TOML column mapping used by scripts and the desktop."""
    data = tomllib.loads(Path(path).read_text(encoding="utf-8"))
    if "row_roles" in data:
        data["row_roles"] = {int(k): v for k, v in data["row_roles"].items()}
    return ColumnMapping(**data)


def load_settings(path: Path | str) -> AnalysisSettings:
    """Load settings for the headless calculation."""
    return _parse_settings(Path(path).read_text(encoding="utf-8"))


def _parse_settings(text: str) -> AnalysisSettings:
    data = tomllib.loads(text)
    try:
        if isinstance(data.get("baseline"), dict):
            section = data["baseline"].copy()
            trend = section.pop("trend", None)
            if trend is not None:
                if not isinstance(trend, dict):
                    raise ValueError("Choose a supported trend method.")
                method = trend.pop("method", None)
                if method == "polynomial":
                    trend = PolynomialTrend(**trend)
                elif method == "anchored_butterworth":
                    trend = AnchoredButterworthTrend(**trend)
                else:
                    raise ValueError("Choose a supported trend method.")
            data["baseline"] = BaselineSettings(trend=trend, **section)
        detector = DetectorInputSettings(**data.pop("detector_input", {}))
        peak_fields = data.pop("peak", {})
        if "active_level" in peak_fields:
            if "span_level" in peak_fields:
                raise ValueError("Specify the peak span level only once.")
            peak_fields["span_level"] = peak_fields.pop("active_level")
        peak = PeakSettings(**peak_fields)
        plateau = PlateauSettings(**data.pop("plateau", {}))
        spectral = data.pop("spectrum", {})
        bands = tuple(FrequencyBand(**band) for band in spectral.pop("bands", ()))
        data["spectrum"] = SpectrumSettings(bands=bands, **spectral)
        data["agreement"] = AgreementSettings(**data.pop("agreement", {}))
        support = SupportSettings(**data.pop("support", {}))
        return AnalysisSettings(
            detector_input=detector, peak=peak, plateau=plateau, support=support, **data
        )
    except TypeError as exc:
        raise ValueError(f"Unrecognized analysis settings: {exc}") from exc


def _named_regions(recording: Recording) -> set[str]:
    """Find regions whose source labels establish identity across imports."""
    selection = json.loads(recording.source.options_json).get("column_selection", {})
    named, uncertain = set(), set()
    for column in recording.columns:
        label = _SIGNAL.fullmatch(column.label)
        ref = (
            selection.get("channels", {}).get(column.channel, {}).get(column.roi_id)
            if selection.get("mode") == "explicit"
            else column.label
            if selection.get("mode") == "metafluor"
            else None
        )
        source_name = label[1] if label else column.label
        if (
            isinstance(ref, str)
            and source_name.casefold() == column.roi_id.casefold()
            and source_name.casefold() not in {"ratio", "calcium ratio"}
        ):
            named.add(column.roi_id)
        else:
            uncertain.add(column.roi_id)
    return named - uncertain


def _reimport_channels(recording: Recording) -> dict[str, str]:
    """Keep unambiguous channel names when rereading named acquisition columns."""
    aliases: dict[str, set[str]] = {}
    for column in recording.columns:
        if match := _SIGNAL.fullmatch(column.label):
            aliases.setdefault(match[2], set()).add(column.channel)
    return {name: next(iter(keys)) for name, keys in aliases.items() if len(keys) == 1}
