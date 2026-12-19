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
    roi_lines = tuple(line for line in preamble if re.match(r"Region \d+:", line, re.I))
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
