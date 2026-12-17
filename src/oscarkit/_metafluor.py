"""Recognize MetaFluor source headers and clock marks."""

import re
from collections.abc import Mapping

from oscarkit._reader_layout import ReaderError, Table, _cell, _Layout, _text

_TIME = re.compile(r"time\s*(?:\((min|s|ms)\)|\[(min|s|ms)\]|_(min|s|ms))", re.I)
_SIGNAL = re.compile(r"(R\d+)\s+(.+)", re.I)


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


def recognize(rows: Table, channel_keys: Mapping[str, str]) -> _Layout | None:
    """Resolve region-column headers from a known export."""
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


def attributes(
    rows: Table, header: int | None
) -> tuple[tuple[str, tuple[str, ...]], ...]:
    """Retain optional source headers for the recognized layout."""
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
    regions = tuple(line for line in preamble if re.match(r"Region \d+:", line, re.I))
    return tuple(
        (key, values)
        for key, values in (("wavelengths", wavelengths), ("region_headers", regions))
        if values
    )


def source_names(label: str) -> tuple[str, str] | None:
    """Resolve source ROI and channel labels from a recognized header."""
    match = _SIGNAL.fullmatch(label)
    return (match[1], match[2]) if match else None


def is_reset(value: object) -> bool:
    """Recognize the acquisition clock-reset row."""
    return "clock reset" in _text(value).lower()


def is_local_label(label: str) -> bool:
    """Identify a sole signal label with no source ROI identity."""
    return label.casefold() in {"ratio", "calcium ratio"}
