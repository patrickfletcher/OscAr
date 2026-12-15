"""Generate the matching binary acquisition file for a lab trial or test."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import openpyxl  # type: ignore[import-untyped]
import xlwt  # type: ignore[import-untyped]


def make_original(folder: Path) -> Path:
    """Read the manufactured starter and write its original-style counterpart."""
    destination = folder / "original.xls"
    if destination.exists():
        raise FileExistsError(destination)
    book = xlwt.Workbook()
    sheet = book.add_sheet("Recording")
    sheet.write(0, 0, "Wavelength Names:\tblue")
    for j, label in enumerate(
        ("Time (min)", "R1 W1 Avg", "R1 R1", "R2 W1 Avg", "R2 R1")
    ):
        sheet.write(1, j, label)
    source = openpyxl.load_workbook(
        folder / "recording.xlsx", read_only=True, data_only=True
    )
    try:
        for i, row in enumerate(
            source["Recording"].iter_rows(min_row=2, values_only=True), 2
        ):
            t, periodic, control = row
            values = (
                (t, "Switch")
                if periodic is None
                else (t, 25 + periodic, periodic, 25 + control, control)
            )
            for j, value in enumerate(values):
                sheet.write(i, j, value)
    finally:
        source.close()
    with TemporaryDirectory(dir=folder) as tmp:
        staged = Path(tmp) / destination.name
        book.save(str(staged))
        staged.rename(destination)
    return destination


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    make_original(parser.parse_args().folder)
