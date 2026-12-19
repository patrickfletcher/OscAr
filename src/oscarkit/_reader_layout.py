"""Shared row addresses and resolved table layout for source recognizers."""

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Literal

from oscarkit.errors import OscarKitError


class ReaderError(OscarKitError):
    """The selected sheet or row cannot be interpreted using this mapping."""


type Row = Sequence[object]
type Table = Sequence[Row]
type Role = Literal["sample", "mark"]
type Column = int | str


@dataclass(frozen=True, slots=True)
class ImportIssue:
    """A retained irregularity with a one-based source address when available."""

    kind: str
    message: str
    row: int | None = None
    column: int | None = None


@dataclass(frozen=True, slots=True)
class _Layout:
    header: int | None  # zero-based internally
    time: int
    unit: str
    signals: tuple[tuple[str, str, int, str], ...]
    name: str
    coincident_marks: bool = False
    second_column_marks: bool = False
    attributes: tuple[tuple[str, tuple[str, ...]], ...] = ()
    local_roi_ids: tuple[str, ...] = ()
    issues: tuple[ImportIssue, ...] = ()


def _text(value: object) -> str:
    return "" if value is None else str(value).strip()


def _cell(row: Row, column: int) -> object:
    return row[column] if column < len(row) else None
