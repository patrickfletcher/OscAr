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


def write_roi_pair(directory: Path, *, reverse: bool = False) -> tuple[Path, Path]:
    """Manufacture an L, a diamond and an unmeasured triangle in image pixels."""
    directory.mkdir(parents=True, exist_ok=True)
    book = directory / "Sheet1.xlsx"
    region = directory / "Outlines.RGN"
    signals = ["R1 R1", "R2 R1"]
    rows: list[list[object]] = [
        ["Region 1: [Location: (10, 10), Size: (100, 100)]"],
        ["Region 2: [Location: (144, 14), Size: (81, 91)]"],
        ["Region 3: [Location: (0, 0), Size: (21, 31)]"],
        ["Time (s)", *(signals[::-1] if reverse else signals)],
    ]
    for t in range(121):
        values = [t % 12, t % 21]
        rows.append([t, *(values[::-1] if reverse else values)])
    write_book(book, {"Signals": rows})
    # File order differs from the signal order. Field 7 identifies the candidate.
    region.write_text(
        "0 5, 1 255, 2 144 14, 3 0 0, 4 0, 5 1, 6 4 184 14 224 59 184 104 144 59, 7 2\n"
        "0 3, 1 255, 2 10 10, 3 0 0, 4 0, 5 1, "
        "6 6 10 10 109 10 109 39 38 39 38 109 10 109, 7 1\n"
        "0 3, 1 255, 2 0 0, 3 0 0, 4 0, 5 1, 6 4 0 0 20 0 0 30 0 0, 7 3\n",
        encoding="ascii",
    )
    return book, region
