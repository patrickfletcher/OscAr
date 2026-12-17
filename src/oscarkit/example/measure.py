"""Measure both starter regions with the same settings and export the result."""

import argparse
from pathlib import Path

from oscarkit import (
    analyze,
    build_observation,
    export_results,
    load_settings,
    read_csv,
    read_workbook,
)
from oscarkit.io import load_column_mapping
from oscarkit.model import FromChannel, ReadoutSpec


def measure(path: Path) -> Path:
    """Measure the recording using the two TOML files beside this script."""
    folder = Path(__file__).resolve().parent
    mapping = load_column_mapping(folder / "mapping.toml")
    settings = load_settings(folder / "settings.toml").for_readout("ratio")
    reader = read_csv if path.suffix.lower() == ".csv" else read_workbook
    rec = reader(folder / path, mapping, recording_id=path.stem).recording
    readout = ReadoutSpec(
        key="ratio", label="Ratio", expr=FromChannel("ratio"), unit="ratio"
    )
    results = [
        analyze(build_observation(rec, None, roi, readout), settings)
        for roi in ("R1", "R2")
    ]
    return export_results(results, folder / "exports")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path, default=Path("recording.xlsx"), nargs="?")
    print(measure(parser.parse_args().file))  # noqa: T201
