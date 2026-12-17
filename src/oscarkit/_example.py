"""Create the installed starter with writable, manufactured inputs."""

import csv
from importlib.resources import files
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from oscarkit._files import rename_new


def create_example(destination: Path | str) -> Path:
    """Create matching Excel and CSV files with a runnable measurement script."""
    try:
        import openpyxl  # type: ignore[import-untyped]
    except ImportError as exc:
        raise ImportError(
            "Install oscarkit[excel] to create the Excel starter."
        ) from exc
    dest = Path(destination)
    if dest.exists():
        raise FileExistsError(f"Choose a new example folder: {dest}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=dest.parent, prefix=".example-") as temporary:
        stage = Path(temporary) / "example"
        stage.mkdir()
        pulse = (0, 1, 4, 6, 7, 5, 3, 1)
        noise = np.random.default_rng(73).integers(-4, 5, size=37)
        rows: list[tuple[object, ...]] = [("Time (min)", "R1 R1", "R2 R1")]
        for i, perturbation in enumerate(noise):
            time = (i + 1) / 4
            if i == 12:
                rows.append((time,))
            rows.append((time, pulse[i % len(pulse)], float(i + perturbation) / 128))
        book = openpyxl.Workbook()
        try:
            sheet = book.active
            sheet.title = "Recording"
            for row in rows:
                sheet.append(row)
            book.save(stage / "recording.xlsx")
        finally:
            book.close()
        with (stage / "recording.csv").open(
            "w", encoding="utf-8", newline=""
        ) as stream:
            csv.writer(stream).writerows(rows)
        resources = files("oscarkit").joinpath("example")
        for name in ("mapping.toml", "settings.toml", "measure.py"):
            (stage / name).write_bytes(resources.joinpath(name).read_bytes())
        rename_new(stage, dest)
    return dest
