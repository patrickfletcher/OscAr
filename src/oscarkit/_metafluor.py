"""Resolve MetaFluor headings, acquisition metadata and mark conventions."""

import re
from collections.abc import Mapping
from dataclasses import replace

from oscarkit._reader_layout import (
    ImportIssue,
    ReaderError,
    Table,
    _cell,
    _Layout,
    _text,
)

_TIME = re.compile(r"time\s*(?:\((min|s|ms)\)|\[(min|s|ms)\]|_(min|s|ms))", re.I)
_SIGNAL = re.compile(r"(R\d+)\s+(.+)", re.I)
_REGION = re.compile(r"Region (\d+):", re.I)
_FIELDS = re.compile(r"\b(?:region|location|size)\b")
_BOX = re.compile(
    r"Location:\s*\(\s*(\d{1,9})\s*,\s*(\d{1,9})\s*\).*?"
    r"Size:\s*\(\s*(\d{1,9})\s*,\s*(\d{1,9})\s*\)",
    re.I,
)


def _roi_key(number: str) -> str:
    return "R" + (number.lstrip("0") or "0")


def roi_key(label: str) -> str | None:
    """Use the exported ROI number even if the channel or project ID changed."""
    names = source_names(label)
    return _roi_key(names[0][1:]) if names else None


def roi_boxes(headers: tuple[str, ...]) -> dict[str, tuple[int, int, int, int]]:
    """Read top-left pixel locations and sizes, omitting repeated source IDs."""
    boxes: dict[str, tuple[int, int, int, int]] = {}
    seen: set[str] = set()
    for line in headers:
        # Pasted cells may contain multiple records. Do not take an ID from
        # one record and dimensions from another, or trust a repeated header.
        keys = [_roi_key(n) for n in _REGION.findall(line)]
        if len(keys) != 1 or keys[0] in seen:
            for key in keys:
                boxes.pop(key, None)
            seen.update(keys)
            continue
        key = keys[0]
        seen.add(key)
        if _FIELDS.findall(line.casefold()) != ["region", "location", "size"]:
            continue
        match = _BOX.search(line)
        if match:
            x, y, width, height = map(int, match.groups())
            if width and height:
                boxes[key] = x, y, width, height
    return boxes


def _acquisition(rows: Table, header: int) -> bool:
    return any(
        re.match(r"R\d+\s+W\d+\b", _text(cell), re.I) for cell in rows[header]
    ) or any(
        _text(cell).lower().startswith(("region ", "wavelength names:", "file: ddelog"))
        for row in rows[:header]
        for cell in row
    )


def with_conventions(rows: Table, layout: _Layout) -> _Layout:
    """Use the full source header even if a mapping selects only one signal."""
    header = layout.header
    if header is None:
        return layout
    acquisition = layout.time == 0 and _acquisition(rows, header)
    return replace(
        layout,
        coincident_marks=acquisition,
        second_column_marks=acquisition
        and sum(bool(_text(v)) for v in rows[header]) > 2,
        attributes=_attributes(rows, header),
    )


def recognize(rows: Table, channel_keys: Mapping[str, str]) -> _Layout | None:
    """Resolve ROI column headers from a known export."""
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
                    channel_keys.get(m[2], m[2]),
                    m[1],
                    col,
                    "ratio" if re.fullmatch(r"R\d+", m[2], re.I) else "unknown",
                )
                for col, m in signals_by_roi
            )
            if len({(key, roi) for key, roi, _, _ in signals}) != len(signals):
                raise ReaderError(
                    "A channel and ROI identify more than one source column."
                )
            return with_conventions(
                rows, _Layout(i, 0, unit, signals, name="metafluor")
            )
        if (
            clock
            and is_local_label(_text(_cell(row, 1)))
            and not any(_text(cell) for cell in row[2:])
        ):
            unit = next(v.lower() for v in clock.groups() if v)
            key = channel_keys.get("ratio", "ratio")
            return _Layout(
                i,
                0,
                unit,
                ((key, "R1", 1, "ratio"),),
                name="metafluor",
                attributes=_attributes(rows, i),
                local_roi_ids=("R1",),
                issues=(
                    ImportIssue(
                        "local_roi", "Assigned R1 to the sole ratio column.", i + 1, 2
                    ),
                ),
            )
    return None


def _attributes(rows: Table, header: int) -> tuple[tuple[str, tuple[str, ...]], ...]:
    """Retain optional source headers for the recognized layout."""
    preamble = [_text(cell) for row in rows[:header] for cell in row if _text(cell)]
    wavelengths = tuple(
        v
        for line in preamble
        if line.lower().startswith("wavelength names:")
        for v in line.split(":", 1)[1].strip().split("\t")
        if v
    )
    roi_lines = tuple(line for line in preamble if _REGION.match(line))
    return tuple(
        (key, values)
        for key, values in (("wavelengths", wavelengths), ("roi_headers", roi_lines))
        if values
    )


def source_names(label: str) -> tuple[str, str] | None:
    """Resolve source ROI and channel labels from a recognized header."""
    match = _SIGNAL.fullmatch(label)
    return (match[1], match[2]) if match else None


def is_local_label(label: str) -> bool:
    """Identify a sole signal label with no source ROI identity."""
    return label.casefold() in {"ratio", "calcium ratio"}
