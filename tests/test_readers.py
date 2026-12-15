"""Genuine Excel files and CSV exercise original cell addresses and clocks."""

import hashlib
import pickle
from pathlib import Path

import numpy as np
import openpyxl  # type: ignore[import-untyped]
import pytest
import xlwt  # type: ignore[import-untyped]

from oscarkit import analyze, build_observation, read_csv, read_workbook
from oscarkit.io import AmbiguousRowsError, ColumnMapping, MetaFluorOptions, ReaderError
from oscarkit.model import FromChannel, ReadoutSpec, Window
from oscarkit.settings import AnalysisSettings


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


def test_binary_acquisition_source_rows_ambiguity_and_reset(tmp_path: Path) -> None:
    path = tmp_path / "acquisition.xls"
    rows: list[list[object]] = [
        ["Wavelength Names:\tblue\tgreen"],
        ["Region 1: Location: (0, 3), Size: (4, 4)"],
        ["Time (min)", "R1 W1 Avg", "R1 R1", "aux"],
        [6, 5, 2],
        [0, "Clock reset to 0"],
        [0, "begin"],
        [0.25, 10, 2],
        [0.5, 3],
        [0.5, 12, 4],
        [0.75],
        [0.75, 9, 4],
        [1, 12],
        [1.1, "A"],
        [1.11, "B"],
        [1.25, None, 6],
        [2.5, 20, 7],
    ]
    write_book(path, {"Notes": [["Notes"]], "Table": rows})
    with pytest.raises(AmbiguousRowsError) as error:
        read_workbook(path, recording_id="trial")
    assert [(r.row, r.cells[1]) for r in error.value.candidates] == [(8, 3), (12, 12)]
    options = MetaFluorOptions(numeric_marker="mark", row_roles={12: "sample"})
    imported = read_workbook(path, options, recording_id="trial")
    rec = imported.recording
    assert rec.source.sha256 == hashlib.sha256(path.read_bytes()).hexdigest()
    assert rec.source.sheet == "Table"
    assert rec.source.reader == "xlrd"
    assert rec.source.header_row == 3
    assert rec.source.reset_row == 5
    assert rec.source.wavelengths == ("blue", "green")
    assert len(rec.source.region_headers) == 1
    assert rec.source.sample_rows == (7, 9, 11, 12, 15, 16)
    assert rec.timebase.elapsed_zero_s == 0
    assert rec.timebase.origin == "clock_reset"
    np.testing.assert_array_equal(rec.timebase.time_s, [15, 30, 45, 60, 75, 150])
    np.testing.assert_array_equal(
        rec.channel_values("R1", "R1"), [2, 4, 4, np.nan, 6, 7]
    )
    assert [m.source_row for m in rec.marks] == [6, 8, 10, 13, 14]
    assert [m.time_s for m in rec.marks] == pytest.approx([0, 30, 45, 66, 66.6])
    assert [m.label for m in rec.marks] == ["begin", "3.0", "", "A", "B"]
    selection = ColumnMapping(
        header=True,
        time_column="Time (min)",
        time_unit="min",
        channels={"ratio": {"R1": "R1 R1"}},
        numeric_marker="mark",
        row_roles={12: "sample"},
    )
    picked = read_workbook(
        path, selection, sheet="Table", recording_id="trial"
    ).recording
    assert picked.marks == rec.marks
    np.testing.assert_array_equal(
        picked.channel_values("ratio", "R1"), rec.channel_values("R1", "R1")
    )
    assert {i.kind for i in imported.issues} == {
        "odd_trailing_step",
        "clock_reset",
        "unmapped_column",
    }
    restored = pickle.loads(pickle.dumps(rec))
    for array in (restored.timebase.time_s, restored.channel_values("R1", "R1")):
        with pytest.raises(ValueError, match="WRITEABLE"):
            array.setflags(write=True)


@pytest.mark.parametrize("header", [True, False])
def test_edited_ratio_and_csv_keep_first_frame_and_marks(
    tmp_path: Path, *, header: bool
) -> None:
    path = tmp_path / "edited.xlsx"
    rows: list[list[object]] = [[0.25, 2], [0.30], [0.50, 4], [0.55], [0.75, 6]]
    if header:
        rows.insert(0, ["Time (min)", "R4 R1"])
    write_book(path, {"Data": rows})
    mapping = ColumnMapping(
        header=header,
        time_column="Time (min)" if header else 1,
        time_unit="min",
        channels={"R1": {"R4": "R4 R1" if header else 2}},
        time_only="mark",
        row_roles={4 + int(header): "sample"},
    )
    if header:
        with pytest.raises(AmbiguousRowsError) as exc:
            read_workbook(path, recording_id="trial")
        assert [r.row for r in exc.value.candidates] == [3, 5]
    else:
        with pytest.raises(ReaderError, match="mapping"):
            read_workbook(path, recording_id="trial")
    csv_path = path.with_suffix(".csv")
    csv_path.write_text(
        "\n".join(";".join(str(c).replace(".", ",") for c in row) for row in rows)
    )
    for result in (
        read_workbook(path, mapping, recording_id="trial"),
        read_csv(csv_path, mapping, decimal=",", delimiter=";", recording_id="trial"),
    ):
        rec = result.recording
        np.testing.assert_allclose(rec.timebase.time_s, [15, 30, 33, 45])
        np.testing.assert_array_equal(rec.channel_values("R1", "R4"), [2, 4, np.nan, 6])
        assert rec.timebase.elapsed_zero_s == 15
        assert [(m.time_s, m.label) for m in rec.marks] == [(18, "")]
        assert rec.marks[0].time_s - rec.timebase.elapsed_zero_s == 3
        assert rec.columns[0].source_column == 2


def test_sheet_selection_partial_signal_and_invalid_axes(tmp_path: Path) -> None:
    path = tmp_path / "sheets.xlsx"
    labels: list[object] = ["Time (s)", "R2 R1", "R3 R1"]
    write_book(
        path,
        {
            "A": [labels, [2, 9, 8], [3, "missing", 4]],
            "B": [labels, [5, 4, 3], [4, 2, 2]],
        },
    )
    with pytest.raises(ReaderError, match="Select a sheet"):
        read_workbook(path, recording_id="a")
    a = read_workbook(path, sheet="A", recording_id="a")
    assert [(i.kind, i.row, i.column) for i in a.issues] == [
        ("nonnumeric_signal", 3, 2)
    ]
    assert np.isnan(a.recording.channel_values("R1", "R2")[1])
    with pytest.raises(ReaderError, match="row 3"):
        read_workbook(path, sheet="B", recording_id="b")


def test_sole_ratio_without_region_label(tmp_path: Path) -> None:
    path = tmp_path / "ratio.xlsx"
    write_book(path, {"Data": [["Time (s)", "Ratio"], [2, 7], [3, 8]]})
    result = read_workbook(path, recording_id="example")
    np.testing.assert_array_equal(
        result.recording.channel_values("ratio", "R1"), [7, 8]
    )
    assert [i.kind for i in result.issues] == ["local_roi"]


def test_peak_uses_the_same_recording_from_both_excel_layouts(tmp_path: Path) -> None:
    raw = tmp_path / "original.xls"
    edit = tmp_path / "edited.xlsx"
    pulse = [0, 1, 4, 6, 7, 5, 3, 1]
    acquisition: list[list[object]] = [["Time (min)", "R1 W1 Avg", "R1 R1"]]
    edited: list[list[object]] = [["Time (min)", "R1 R1"]]
    for i in range(37):
        t, y = (i + 1) / 4, pulse[i % 8]
        if i == 12:
            acquisition.append([t, "switch"])
            edited.append([t])
        acquisition.append([t, 20 + y, y])
        edited.append([t, y])
    write_book(raw, {"Data": acquisition})
    write_book(edit, {"Data": edited})
    events = []
    for path in (raw, edit):
        rec = read_workbook(
            path, MetaFluorOptions(time_only="mark"), recording_id="trial"
        ).recording
        readout = ReadoutSpec(
            key="ratio", label="Ratio", expr=FromChannel("R1"), unit="ratio"
        )
        window = Window(window_id="whole", start_s=15.0, end_s=555.0)
        result = analyze(
            build_observation(rec, window, "R1", readout), AnalysisSettings()
        )
        assert result.peak.n_cycles == 3
        assert result.peak.timing.period_mean_s == pytest.approx(120.0)
        assert rec.marks[0].time_s == 195.0
        events.append(result.peak.events)
    assert events[0] == events[1]
