"""Compare the measured pulses from two manufactured acquisition layouts."""

from pathlib import Path

import pytest
from tests.workbooks import write_book

from oscarkit import analyze, build_observation, read_workbook
from oscarkit.io import MetaFluorOptions
from oscarkit.model import FromChannel, ReadoutSpec, Window
from oscarkit.settings import AnalysisSettings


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
        assert result.peak.timing.crossing_to_crossing_mean_s == pytest.approx(120.0)
        assert rec.marks[0].time_s == 195.0
        trimmed = Window(window_id="trim", start_s=180.0, end_s=240.0)
        mask = rec.timebase.time_s == 195.0
        obs = build_observation(rec, trimmed, "R1", readout, excluded=mask)
        assert obs.sample_offset == 11
        assert obs.excluded.tolist() == [False, True, False, False, False]
        with pytest.raises(ValueError, match="full-recording"):
            build_observation(rec, trimmed, "R1", readout, excluded=obs.excluded)
        events.append(result.peak.events)
    assert events[0] == events[1]
