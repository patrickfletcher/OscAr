"""Measure both starter ROIs with the same settings and export the result."""

import argparse
from pathlib import Path

from oscarkit import (
    Draft,
    export_results,
    load_settings,
    read_csv,
    read_workbook,
)
from oscarkit.io import load_column_mapping


def measure(path: Path) -> Path:
    """Measure the recording using the two TOML files beside this script."""
    folder = Path(__file__).resolve().parent
    mapping = load_column_mapping(folder / "mapping.toml")
    settings = load_settings(folder / "settings.toml")
    reader = read_csv if path.suffix.lower() == ".csv" else read_workbook
    rec = reader(folder / path, mapping, recording_id=path.stem).recording
    draft = Draft.start(rec, settings)
    results = []
    for selected, window, roi, spec in draft.planned():
        measured = selected.measure(window.window_id, roi.roi_id, spec.key)
        if measured.result is not None:
            results.append(measured.result)
    return export_results(results, folder / "exports")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path, default=Path("recording.xlsx"), nargs="?")
    print(measure(parser.parse_args().file))  # noqa: T201
