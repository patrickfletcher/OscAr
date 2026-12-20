"""Stream typed feature cells to an optional Excel copy of the CSV table."""

from collections.abc import Callable, Iterator, Mapping
from contextlib import contextmanager
from pathlib import Path
from typing import Any

from ._columns import Cell, Column


@contextmanager
def feature_workbook(
    path: Path, columns: tuple[Column, ...]
) -> Iterator[Callable[[Mapping[str, Cell]], None]]:
    """Write the same ordered fields as the CSV, before formatting its values."""
    try:
        from openpyxl import Workbook  # type: ignore[import-untyped]
        from openpyxl.cell import WriteOnlyCell  # type: ignore[import-untyped]
        from openpyxl.utils import get_column_letter  # type: ignore[import-untyped]
    except ImportError as exc:
        raise ImportError("Install oscarkit[excel] to export features.xlsx.") from exc

    if len(columns) > 16384:
        raise ValueError("The feature table exceeds the Excel column limit.")
    book = Workbook(write_only=True)
    sheet = book.create_sheet("Features")
    sheet.freeze_panes = "E2"
    for i, col in enumerate(columns, 1):
        width = min(44, max(14, len(col.name) + 5))
        sheet.column_dimensions[get_column_letter(i)].width = width

    def cell(value: Cell) -> Any:
        if not isinstance(value, str):
            return value
        if len(value) > 32767:
            raise ValueError("A feature value exceeds Excel's 32,767 character limit.")
        # Binding the value infers formulas and errors. Override it afterwards.
        text = WriteOnlyCell(sheet, value=str(value))
        text.data_type = "s"
        return text

    rows = 1

    def append(row: Mapping[str, Cell]) -> None:
        nonlocal rows
        if rows >= 1048576:
            raise ValueError("The feature table exceeds the Excel row limit.")
        sheet.append([cell(row.get(col.name)) for col in columns])
        rows += 1

    sheet.append([cell(col.name) for col in columns])
    try:
        yield append
    finally:
        # Finalize the streaming writer even on failure. The staged export
        # folder (including an incomplete workbook) is then discarded.
        sheet.auto_filter.ref = f"A1:{get_column_letter(len(columns))}{rows}"
        book.save(path)
