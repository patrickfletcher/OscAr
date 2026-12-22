"""Genuine Excel files and CSV exercise original cell addresses and clocks."""

import csv
import hashlib
import json
import pickle
from dataclasses import replace
from pathlib import Path
from typing import cast

import numpy as np
import pytest
from tests.workbooks import write_book

from oscarkit import (
    DataError,
    Draft,
    LayoutOptions,
    Project,
    Recording,
    RoiBounds,
    build_observation,
    read_csv,
    read_workbook,
    resolve_roi_bounds,
)
from oscarkit.io import (
    AmbiguousRowsError,
    ColumnMapping,
    ImportResult,
    ReaderError,
    classify_row,
    column_mapping,
    load_column_mapping,
    reimport_channel_keys,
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
    options = LayoutOptions(numeric_marker="mark", row_roles={12: "sample"})
    imported = read_workbook(path, options, recording_id="trial")
    rec = imported.recording
    assert rec.source.sha256 == hashlib.sha256(path.read_bytes()).hexdigest()
    assert rec.source.sheet == "Table"
    assert rec.source.reader == "xlrd"
    assert rec.source.header_row == 3
    assert rec.source.reset_row == 5
    assert rec.source.wavelengths == ("blue", "green")
    assert len(rec.source.roi_headers) == 1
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
    assert picked.source.selection.layout == "explicit"
    assert picked.source.attributes == rec.source.attributes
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


@pytest.mark.parametrize("suffix", [".csv", ".xlsx"])
def test_only_acquisition_headings_make_a_partial_row_ambiguous(
    tmp_path: Path, suffix: str
) -> None:
    # Row 3 has a value for the first signal only. In an acquisition export
    # the same cell can also contain a numeric mark. The file type is incidental.
    path = tmp_path / ("traces" + suffix)
    read = read_csv if suffix == ".csv" else read_workbook

    def write(left: str, right: str) -> None:
        rows: list[list[object]] = [
            ["Time (s)", left, right],
            [0, 1, 9],
            [2, 5, None],
            [4, 7, 8],
        ]
        if suffix == ".csv":
            with path.open("w", encoding="utf8", newline="") as stream:
                csv.writer(stream).writerows(rows)
        else:
            write_book(path, {"Traces": rows})

    write("Left", "Right")
    mapping = ColumnMapping(
        header=True,
        time_column="Time (s)",
        time_unit="s",
        channels={"light": {"A": "Left", "B": "Right"}},
    )
    ordinary = read(path, mapping, recording_id="trial").recording
    assert ordinary.source.sample_rows == (2, 3, 4)
    assert not ordinary.marks
    np.testing.assert_array_equal(ordinary.channel_values("light", "A"), [1, 5, 7])
    np.testing.assert_array_equal(ordinary.channel_values("light", "B"), [9, np.nan, 8])

    write("R1 W1", "R2 W1")
    with pytest.raises(AmbiguousRowsError) as error:
        read(path, recording_id="trial")
    assert [row.row for row in error.value.candidates] == [3]
    result = read(
        path, LayoutOptions(numeric_marker="mark"), recording_id="trial"
    ).recording
    assert result.source.selection.layout == "metafluor"
    assert result.source.sample_rows == (2, 4)
    assert [(m.source_row, m.time_s) for m in result.marks] == [(3, 2)]
    replay = read(path, column_mapping(result), recording_id="trial").recording
    assert replay.marks == result.marks
    assert replay.columns == result.columns


@pytest.mark.parametrize("suffix", [".xls", ".xlsx"])
def test_boxes_follow_named_signals_across_save_and_reimport(
    tmp_path: Path, suffix: str
) -> None:
    # The first signal belongs to the last box. R7 has two channels.
    # R3 has no signal and the area of R7 does not define its outline.
    path = tmp_path / ("boxes" + suffix)
    headers = [
        ["Region 3: [Location: (0, 2), Size: (4, 3)]"],
        ["Region 1: [Location: (8, 9), Size: (3, 5)]"],
        ["Region 7: [Location: (27, 0), Size: (13, 21), Area: 103]"],
    ]

    def read(order: tuple[int, ...]) -> Recording:
        data: list[list[object]] = [
            ["Time (s)", "R7 W1 Avg", "R1 W1 Avg", "R7 R1", "R1 R1"],
            [0, 1, 2, 3, 4],
            [1, 5, 6, 7, 8],
        ]
        rows: list[list[object]] = [list(row) for row in headers]
        rows.extend([[row[i] for i in order] for row in data])
        write_book(path, {"Signals": rows})
        return read_workbook(path, recording_id="test").recording

    rec = read((0, 1, 2, 3, 4))
    seven = RoiBounds(
        roi_id="R7", source_roi_id="R7", x_px=27, y_px=0, width_px=13, height_px=21
    )
    one = RoiBounds(
        roi_id="R1", source_roi_id="R1", x_px=8, y_px=9, width_px=3, height_px=5
    )
    assert resolve_roi_bounds(rec) == (seven, one)
    explicit = ColumnMapping(
        header=True, time_column=1, time_unit="s", channels={"signal": {"Left": 4}}
    )
    named = read_workbook(path, explicit, recording_id="mapped").recording
    assert resolve_roi_bounds(named) == (replace(seven, roi_id="Left"),)
    project = Project.create(tmp_path / "saved", Draft.start(rec))
    path.unlink()
    reopened = Project.open(project.path).draft
    assert resolve_roi_bounds(reopened.recording) == (seven, one)
    headers[1] = ["Region 1: Location: (11, 9), Size: (3, 5)"]
    moved = read((0, 4, 3, 2, 1))
    updated = reopened.reimport_recording(moved)
    assert resolve_roi_bounds(updated.recording) == (replace(one, x_px=11), seven)
    assert updated.recording.channel_values("R1", "R7").tolist() == [3, 7]
    assert len(updated.windows) == 1


@pytest.mark.parametrize(
    "header",
    [
        "Region 1: missing\nRegion 2: [Location: (10, 20), Size: (50, 30)]",
        "Region 1: Location: (1, 2), Size: missing, Location: (10, 20), Size: (5, 6)",
        "Region 1: Location: (1, 2), Size: (3, 4), Location: (5, 6), Size: (7, 8)",
    ],
)
def test_merged_headers_never_supply_a_box(tmp_path: Path, header: str) -> None:
    # Each cell above has either multiple ROI numbers or multiple locations.
    path = tmp_path / "merged.xlsx"
    write_book(path, {"Signals": [[header], ["Time (s)", "R1 R1"], [0, 1], [1, 2]]})
    rec = read_workbook(path, recording_id="trial").recording
    assert not resolve_roi_bounds(rec)
    assert rec.source.sample_rows == (3, 4)


def test_missing_or_conflicting_geometry_does_not_locate_an_roi(tmp_path: Path) -> None:
    # A local R1 and a box numbered 1 give no evidence of a match.
    path = tmp_path / "local.xlsx"
    line = "Region 1: Location: (1, 2), Size: (3, 4)"
    write_book(path, {"Signals": [[line], ["Time (s)", "Ratio"], [0, 1], [1, 2]]})
    local = read_workbook(path, recording_id="trial").recording
    assert not resolve_roi_bounds(local)

    # Headers must supply a unique positive box, and all channels must agree.
    rows: list[list[object]] = [
        [line],
        ["Region 2: Location: (5, 6), Size: (3, 4)"],
        ["Region 3: Location: (7, 8), Size: (0, 1)"],
        ["Region 4: missing"],
        ["Region 5: Location: (0, 1), Size: (2, 3)"],
        ["Region 5: Location: (0, 2), Size: (2, 3)"],
        ["Time (s)", "R1 W1", "R1 W2", "R2 W2", "R3 W1", "R4 W1", "R5 W1"],
        [0, 1, 2, 3, 4, 5, 6],
        [1, 2, 3, 4, 5, 6, 7],
    ]
    write_book(path, {"Signals": rows})
    recognized = read_workbook(path, recording_id="trial").recording
    assert [b.roi_id for b in resolve_roi_bounds(recognized)] == ["R1", "R2"]
    for channels in (
        {"A": {"left": 2}, "B": {"left": 4}},
        {"A": {"left": 2, "right": 3}},
    ):
        mapping = ColumnMapping(
            header=True, time_column=1, time_unit="s", channels=channels
        )
        rec = read_workbook(path, mapping, recording_id="trial").recording
        assert not resolve_roi_bounds(rec)
        assert rec.source.sample_rows == (8, 9)


def test_channel_alias_renames_a_sole_ratio_column(tmp_path: Path) -> None:
    path = tmp_path / "solo.csv"
    path.write_text("Time (s),Ratio\n0,1\n1,2\n2,3\n", encoding="utf8")
    options = LayoutOptions(channel_keys={"ratio": "signal"})
    rec = read_csv(path, options, recording_id="solo").recording
    assert [c.channel for c in rec.columns] == ["signal"]
    assert reimport_channel_keys(rec) == {"ratio": "signal"}


def test_clock_reset_follows_the_time_column(tmp_path: Path) -> None:
    # Expected rows follow from the time column alone. A fall to near zero
    # restarts the clock, and a note that mentions a reset is only a mark.
    path = tmp_path / "acquisition.csv"

    def read(
        *rows: tuple[object, ...],
        header: tuple[str, ...] = ("Time (s)", "R1 W1", "R2 W1"),
    ) -> ImportResult:
        table = [header, *rows]
        path.write_text("\n".join(",".join(map(str, r)) for r in table) + "\n")
        return read_csv(path, LayoutOptions(), recording_id="trial")

    head = ((0, 8, 9), (1, 9, 10), (2, 10, 11))
    note = read(*head, (2, "No clock reset", ""), (3, 9, 9), (4, 9, 9), (5, 9, 9))
    np.testing.assert_array_equal(note.recording.timebase.time_s, [0, 1, 2, 3, 4, 5])
    assert [(m.time_s, m.label) for m in note.recording.marks] == [
        (2, "No clock reset")
    ]
    assert note.recording.source.reset_row is None
    assert "clock_reset" not in {i.kind for i in note.issues}
    after = ((0.5, 9, 9), (1.5, 9, 9), (2.5, 9, 9))
    for rows in ((*head, (0, "Clock reset to 0", ""), *after), (*head, *after)):
        restarted = read(*rows)
        rec = restarted.recording
        np.testing.assert_array_equal(rec.timebase.time_s, [0.5, 1.5, 2.5])
        assert rec.source.reset_row == 5
        assert rec.marks == ()
        assert "clock_reset" in {i.kind for i in restarted.issues}
    # A one-signal log reads text as a missing value. Its restart row still
    # records the reset, and a row at the fall with a value is still asked about.
    single = read(
        (0, 8),
        (1, 9),
        (0, "Clock reset to 0"),
        (0.5, 9),
        (1.5, 9),
        header=("Time (s)", "R1 W1"),
    ).recording
    np.testing.assert_array_equal(single.timebase.time_s, [0.5, 1.5])
    with pytest.raises(AmbiguousRowsError) as asked:
        read(*head, (0.5, 7, ""), (1.5, 9, 9))
    assert [r.row for r in asked.value.candidates] == [5]
    with pytest.raises(ReaderError, match="decreases at row 6"):
        read(*head, (3, 10, 11), (2.5, 9, 9))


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
    # The kept samples have no most common step, so the test declares 15 s.
    for result in (
        read_workbook(path, mapping, recording_id="trial", sampling_interval_s=15),
        read_csv(
            csv_path,
            mapping,
            decimal=",",
            delimiter=";",
            recording_id="trial",
            sampling_interval_s=15,
        ),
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


def test_sole_ratio_without_roi_label(tmp_path: Path) -> None:
    path = tmp_path / "ratio.xlsx"
    write_book(path, {"Data": [["Time (s)", "Ratio"], [2, 7], [3, 8]]})
    result = read_workbook(path, recording_id="example")
    np.testing.assert_array_equal(
        result.recording.channel_values("ratio", "R1"), [7, 8]
    )
    assert [(i.kind, i.row, i.column) for i in result.issues] == [("local_roi", 1, 2)]
    selection = json.loads(result.recording.source.options_json)["column_selection"]
    assert selection["local_roi_ids"] == ["R1"]


def test_named_rois_stay_with_their_samples_when_columns_move(
    tmp_path: Path,
) -> None:
    path = tmp_path / "rois.xlsx"
    named = ColumnMapping(
        header=True,
        time_column="Time (s)",
        time_unit="s",
        channels={"ratio": {"R1": "R1 R1", "R2": "R2 R1"}},
    )
    automatic = LayoutOptions(channel_keys={"R1": "ratio"})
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


def test_positional_mapping_records_the_limits_of_roi_identity(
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
    # The observed steps are 2 s and 4 s. No step is most common.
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
    with pytest.raises(DataError, match="Declare the sampling interval"):
        read_csv(path, mapping, recording_id="table")
    regular = tmp_path / "regular.csv"
    regular.write_text("time,light\n10,3\n12,4\n14,8\n", encoding="utf8")
    inferred = read_csv(regular, mapping, recording_id="table").recording
    draft = Draft.start(mapped)
    # Re-import preserves the decision. A shorter source needs a trim first.
    with pytest.raises(DataError, match="inside the recording"):
        draft.reimport_recording(inferred, roi_mapping={"R1": "R1"})
    draft = draft.set_window(replace(draft.windows[0], end_s=14))
    # Inference counts steps at 0.0001 min, so 2 s steps give 0.0333 min.
    for use_inferred, interval in ((False, 2.5), (True, 0.0333 * 60)):
        replaced = draft.reimport_recording(
            inferred, use_inferred_interval=use_inferred, roi_mapping={"R1": "R1"}
        )
        assert replaced.recording.timebase.sampling_interval_s == interval
        assert replaced.windows == draft.windows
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


def test_mapping_file_rejects_an_unknown_row_role(tmp_path: Path) -> None:
    table = tmp_path / "trace.csv"
    table.write_text("0,1\n1,2\n", encoding="utf8")
    mapping = tmp_path / "mapping.toml"
    mapping.write_text(
        'header = false\ntime_column = 1\ntime_unit = "s"\n'
        'channels.ratio.R1 = 2\nrow_roles.1 = "signal"\n',
        encoding="utf8",
    )
    with pytest.raises(ReaderError, match="Row roles"):
        read_csv(table, load_column_mapping(mapping), recording_id="trace")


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
