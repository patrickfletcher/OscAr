"""Write manufactured workbook layouts for the reader and integration tests."""

from pathlib import Path

import openpyxl  # type: ignore[import-untyped]
import xlwt  # type: ignore[import-untyped]


def write_book(path: Path, data: dict[str, list[list[object]]]) -> None:
    if path.suffix == ".xls":
        book = xlwt.Workbook()
        for name, rows in data.items():
            sheet = book.add_sheet(name)
            for i, row in enumerate(rows):
                for j, cell in enumerate(row):
                    if cell is not None:
                        sheet.write(i, j, cell)
        book.save(str(path))
    else:
        book = openpyxl.Workbook()
        book.remove(book.active)
        for name, rows in data.items():
            sheet = book.create_sheet(name)
            for row in rows:
                sheet.append(row)
        book.save(path)
        book.close()
