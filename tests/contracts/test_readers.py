"""Genuine Excel files and CSV exercise original cell addresses and clocks."""

import hashlib
import json
import pickle
from pathlib import Path
from typing import cast

import numpy as np
import pytest
from tests.workbooks import write_book

from oscarkit import (
    Draft,
    LayoutOptions,
    Project,
    Recording,
    build_observation,
    read_csv,
    read_workbook,
)
from oscarkit.io import (
    AmbiguousRowsError,
    ColumnMapping,
    MetaFluorOptions,
    ReaderError,
    classify_row,
    column_mapping,
)
from oscarkit.model import FromChannel, ReadoutSpec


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
    selection = json.loads(result.recording.source.options_json)["column_selection"]
    assert selection["local_roi_ids"] == ["R1"]


def test_named_regions_stay_with_their_samples_when_columns_move(
    tmp_path: Path,
) -> None:
    path = tmp_path / "regions.xlsx"
    named = ColumnMapping(
        header=True,
        time_column="Time (s)",
        time_unit="s",
        channels={"ratio": {"R1": "R1 R1", "R2": "R2 R1"}},
    )
    automatic = MetaFluorOptions(channel_keys={"R1": "ratio"})
    readout = ReadoutSpec(
        key="ratio", label="Ratio", expr=FromChannel("ratio"), unit="ratio"
    )
    originals: list[list[object]] = [
        ["Time (s)", "R1 R1", "R2 R1"],
        [15, 1, 8],
        [30, 2, 9],
    ]
    for order in ((0, 1, 2), (0, 2, 1)):
        write_book(path, {"Data": [[row[i] for i in order] for row in originals]})
        for mapping in (named, automatic):
            rec = read_workbook(path, mapping, recording_id="example").recording
            options = json.loads(rec.source.options_json)
            assert options["channels"]["ratio"]["R2"] == order.index(2) + 1
            obs = build_observation(rec, None, "R2", readout)
            assert obs.key.roi_id == "R2"
            np.testing.assert_array_equal(obs.values, [8, 9])
            selection = options["column_selection"]
            if mapping is named:
                assert selection == {
                    "mode": "explicit",
                    "time_column": "Time (s)",
                    "channels": named.channels,
                }
            else:
                assert selection == {
                    "mode": "metafluor",
                    "channel_keys": {"R1": "ratio"},
                    "local_roi_ids": [],
                }

    bad_headers = (["Time (s)", "R1 R1", "R3 R1"], ["Time (s)", "R1 R1", "R1 R1"])
    for header in bad_headers:
        write_book(path, {"Data": [list(header), *originals[1:]]})
        with pytest.raises(ReaderError):
            read_workbook(path, named, recording_id="example")
    with pytest.raises(ReaderError, match="more than one"):
        read_workbook(path, automatic, recording_id="example")


def test_positional_mapping_records_the_limits_of_region_identity(
    tmp_path: Path,
) -> None:
    path = tmp_path / "unnamed.xlsx"
    mapping = ColumnMapping(
        header=False,
        time_column=1,
        time_unit="s",
        channels={"ratio": {"R1": 2, "R2": 3}},
    )
    write_book(path, {"Data": [[15, 1, 8], [30, 2, 9]]})
    original = read_workbook(path, mapping, recording_id="example").recording
    write_book(path, {"Data": [[15, 8, 1], [30, 9, 2]]})
    changed = read_workbook(path, mapping, recording_id="example").recording
    assert original.source.sha256 != changed.source.sha256
    assert original.source.options_json == changed.source.options_json
    selection = json.loads(changed.source.options_json)["column_selection"]
    assert selection == {
        "mode": "explicit",
        "time_column": 1,
        "channels": mapping.channels,
    }
    np.testing.assert_array_equal(original.channel_values("ratio", "R2"), [8, 9])
    np.testing.assert_array_equal(changed.channel_values("ratio", "R2"), [1, 2])


def test_array_and_mapped_recordings_keep_the_declared_interval(tmp_path: Path) -> None:
    # The observed steps are 2 s and 4 s. Their tied mode has no inferred interval.
    path = tmp_path / "trace.csv"
    path.write_text("time,light\n10,3\n12,4\n16,8\n", encoding="utf8")
    mapping = ColumnMapping(
        header=True,
        time_column="time",
        time_unit="s",
        channels={"light": {"R1": "light"}},
    )
    mapped = read_csv(
        path, mapping, recording_id="table", sampling_interval_s=2.5
    ).recording
    array = Recording.from_arrays(
        [10, 12, 16],
        {"light": {"R1": [3, 4, 8]}},
        recording_id="array",
        sampling_interval_s=cast(float, np.float32(2.5)),
    )
    inferred = read_csv(path, mapping, recording_id="table").recording
    draft = Draft.start(mapped)
    assert (
        draft.reimport_recording(inferred).recording.timebase.sampling_interval_s == 2.5
    )
    assert (
        draft.reimport_recording(
            inferred, use_inferred_interval=True, region_mapping={"R1": "R1"}
        ).recording.timebase.sampling_interval_s
        is None
    )
    with pytest.raises(ValueError, match="declared sampling interval"):
        Recording.from_arrays(
            [0, 1],
            {"c": {"R": [0, 1]}},
            recording_id="bad",
            sampling_interval_s=cast(float, np.bool_(True)),
        )
    for rec in (mapped, array):
        assert rec.timebase.sampling_interval_s == 2.5
        assert rec.timebase.declared_interval_s == 2.5
        assert rec.observation("R1", "light", window=(11, 16)).values.tolist() == [4, 8]
        saved = Project.create(tmp_path / rec.recording_id, Draft.start(rec))
        assert Project.open(saved.path).draft.recording == rec
    assert array.source.sample_rows == ()
    (choice,) = mapped.source.selection.columns
    assert (mapped.source.selection.time_column, choice.requested, choice.column) == (
        "time",
        "light",
        2,
    )
    assert mapped.source.sample_rows == (2, 3, 4)


def test_row_roles_use_explicit_choice_before_sheet_conventions() -> None:
    # Row 8 overrides the sheet convention for a numeric mark.
    opts = LayoutOptions(
        time_only="sample", numeric_marker="mark", row_roles={8: "sample"}
    )
    assert (
        classify_row(opts, 8, [1], coincides=False, marker_column=True, numeric=True)
        == "sample"
    )
    assert (
        classify_row(opts, 9, [1], coincides=False, marker_column=True, numeric=True)
        == "mark"
    )
    assert (
        classify_row(opts, 10, [], coincides=True, marker_column=True, numeric=False)
        == "mark"
    )


def test_recognized_csv_replays_as_an_explicit_mapping(tmp_path: Path) -> None:
    path = tmp_path / "named.csv"
    path.write_text("Time (s),R2 R1\n2,7\n5,10\n", encoding="utf8")
    auto = read_csv(
        path, LayoutOptions(channel_keys={"R1": "ratio"}), recording_id="table"
    ).recording
    explicit = read_csv(path, column_mapping(auto), recording_id="table").recording
    assert explicit.columns == auto.columns
    assert explicit.source.sample_rows == (2, 3)
    assert explicit.channel_values("ratio", "R2").tolist() == [7, 10]


def test_coincident_text_mark_and_ambiguous_clock_header(tmp_path: Path) -> None:
    # Row 3 is a text mark. The blank row at 1 s is the only sample at that time.
    path = tmp_path / "rows.csv"
    path.write_text(
        "Time (s),R1 W1,R2 W1,Time (s)\n0,1,2,\n1,phase,,\n1,,,\n2,3,4,\n",
        encoding="utf8",
    )
    auto = read_csv(
        path,
        LayoutOptions(time_only="sample", numeric_marker="sample"),
        recording_id="table",
    ).recording
    assert auto.source.sample_rows == (2, 4, 5)
    assert [(m.source_row, m.label) for m in auto.marks] == [(3, "phase")]
    assert column_mapping(auto).time_column == 1
    other = read_csv(path, column_mapping(auto), recording_id="table").recording
    assert other.columns == auto.columns
    assert other.marks == auto.marks
