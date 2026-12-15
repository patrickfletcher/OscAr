"""Compare the headless detector and native sample selection with the reference."""

import json
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pytest

from oscarkit import analyze, infer_cadence
from oscarkit.model import Observation, window_slice
from oscarkit.settings import (
    AnalysisSettings,
    DetectorInputSettings,
    PeakSettings,
    SupportSettings,
)

REFERENCE = json.loads(
    (Path(__file__).parent / "fixtures" / "peak_reference.json").read_text(
        encoding="utf-8"
    )
)


def test_analyze_reproduces_every_saved_peak_field() -> None:
    configured = REFERENCE["settings"]
    detector = configured["detector_input"].copy()
    assert detector.pop("smoothing") == "off"
    assert configured["baseline"] == {
        "method": "polynomial",
        "degree": 0,
        "correction": "subtract",
        "scope": "window",
    }
    assert configured["support"] == "longest_continuous"
    settings = AnalysisSettings(
        baseline="constant_subtract",
        peak=PeakSettings(**configured["peak"]),
        detector_input=DetectorInputSettings(**detector),
        max_gap_intervals=configured["maximum_gap_intervals"],
        minimum_intervals=configured["minimum_intervals"],
    )
    time = np.asarray(REFERENCE["time_s"])
    for case in REFERENCE["cases"]:
        expected = case["expected"]
        signal = REFERENCE["signals"][case["signal"]]
        values = np.asarray(signal["values"])
        selected = window_slice(time, *case["bounds_s"])
        obs = Observation.from_arrays(
            time[selected],
            values[selected],
            cadence_s=infer_cadence(time),
            sample_offset=selected.start,
            unit=REFERENCE["signal_unit"],
        )
        peak = analyze(obs, settings).peak
        assert list(peak.sample_slice or ()) == expected["sample_slice"]
        for key in ("status", "n_events", "n_cycles", "cycle_status", "span_status"):
            assert getattr(peak, key) == expected[key]
        for key in (
            "analyzed_duration_s",
            "cycle_period_mean_s",
            "height_mean",
            "half_height_span_fraction",
        ):
            actual = getattr(peak, key)
            if expected[key] is None:
                assert actual is None
            else:
                assert actual == pytest.approx(expected[key], rel=1e-12, abs=1e-12)
        timing = expected["timing"]
        for key in (
            "landmark",
            "n_intervals",
            "longest_run",
            "status",
            "cadence_supported",
        ):
            assert getattr(peak.timing, key) == timing[key]
        for key, atol in (("period_mean_s", 1e-9), ("frequency_hz", 1e-15)):
            if timing[key] is None:
                assert getattr(peak.timing, key) is None
            else:
                assert getattr(peak.timing, key) == pytest.approx(
                    timing[key], rel=1e-12, abs=atol
                )
        for event, wanted in zip(peak.events, expected["events"], strict=True):
            fields = asdict(event)
            for key, value in wanted.items():
                if isinstance(value, float):
                    assert fields[key] == pytest.approx(value, rel=1e-12, abs=1e-9)
                else:
                    assert fields[key] == value
        known = {
            i for i in signal["component_maxima"] if selected.start <= i < selected.stop
        }
        found = {
            e.sample_index
            for e in peak.events
            if e.kind == "maximum" and not e.censored
        }
        assert sorted(known - found) == expected["missed_maxima"]
        assert sorted(found - known) == expected["extra_maxima"]


def test_reference_uses_original_samples_and_recording_cadence() -> None:
    times = np.asarray(REFERENCE["time_s"])
    assert infer_cadence(times) == REFERENCE["sampling_interval_s"]
    for case in REFERENCE["cases"]:
        expected = case["expected"]
        selected = window_slice(times, *case["bounds_s"])
        assert selected == slice(*expected["sample_slice"])
        assert (
            times[selected][-1] - times[selected][0] == expected["analyzed_duration_s"]
        )
        for event in expected["events"]:
            i = event["sample_index"]
            assert selected.start <= i < selected.stop
            if event["kind"] in {"minimum", "maximum"}:
                assert event["time_s"] == times[i]
            else:
                assert times[i - 1] <= event["time_s"] <= times[i]
                assert event["confirmed_s"] == times[i]


def test_periodic_reference_against_the_constructed_pulse() -> None:
    signal = REFERENCE["signals"]["periodic"]
    values = np.asarray(signal["values"])
    times = np.asarray(REFERENCE["time_s"])
    cases = {case["name"]: case["expected"] for case in REFERENCE["cases"]}
    full = cases["full_periodic"]
    short = cases["short_periodic"]
    peaks = np.asarray(signal["component_maxima"])
    # Convert the reference's two-minute input period to both package units.
    period_min = 2.0
    period_s = period_min * 60.0
    frequency_hz = (1.0 / period_min) / 60.0
    np.testing.assert_array_equal(values[peaks], np.max(values))
    np.testing.assert_array_equal(np.diff(times[peaks]), period_s)
    measured = {
        e["sample_index"]
        for e in full["events"]
        if e["kind"] == "maximum" and not e["censored"]
    }
    assert set(peaks) - measured == set(full["missed_maxima"]) == {len(times) - 1}
    assert measured - set(peaks) == set(full["extra_maxima"]) == set()
    assert full["n_cycles"] == 3
    assert full["timing"]["n_intervals"] == 2
    assert full["timing"]["cadence_supported"] is True
    assert full["timing"]["period_mean_s"] == pytest.approx(period_s, abs=1e-9)
    assert full["timing"]["frequency_hz"] == pytest.approx(frequency_hz, abs=1e-15)

    # Rising from 1 to 4 and falling from 5 to 3 bracket the half-height, 3.5.
    rise_s = 15.0 * (1 + (3.5 - 1) / (4 - 1))
    fall_s = 15.0 * (5 + (5 - 3.5) / (5 - 3))
    for expected in (full, short):
        assert expected["cycle_period_mean_s"] == period_s
        assert expected["height_mean"] == np.ptp(values)
        assert expected["half_height_span_fraction"] == pytest.approx(
            (fall_s - rise_s) / period_s, abs=1e-12
        )
    assert short["n_cycles"] == 1
    assert short["timing"]["n_intervals"] == 0
    assert short["timing"]["cadence_supported"] is False
    assert short["timing"]["period_mean_s"] is None
    assert short["timing"]["status"] == "too_few_intervals"


def test_control_range_is_below_the_shared_floor() -> None:
    values = REFERENCE["signals"]["drift_noise"]["values"]
    assert 0 < np.ptp(values) < REFERENCE["settings"]["detector_input"]["minimum_range"]
    control = next(c for c in REFERENCE["cases"] if c["name"] == "full_control")
    expected = control["expected"]
    assert expected["status"] == "below_minimum_range"
    assert (
        expected["events"]
        == expected["missed_maxima"]
        == expected["extra_maxima"]
        == []
    )
    assert expected["n_events"] == expected["n_cycles"] == 0
    assert expected["cycle_status"] == "no_complete_cycles"
    assert expected["height_mean"] is None
    assert expected["timing"]["status"] == "no_crossings"
    assert expected["timing"]["frequency_hz"] is None


@pytest.mark.parametrize(
    ("start", "stop", "support", "peak_indices", "segment_ids"),
    [
        pytest.param(0, 5, SupportSettings(), [2], [0], id="first-stretch"),
        pytest.param(5, 10, SupportSettings(), [7], [0], id="second-stretch"),
        pytest.param(0, 10, SupportSettings(), [2], [0], id="default-longest-stretch"),
        pytest.param(
            0,
            10,
            SupportSettings(policy="all_segments"),
            [2, 7],
            [0, 1],
            id="all-stretches",
        ),
    ],
)
def test_two_pulses_separated_by_a_gap(
    start: int,
    stop: int,
    support: SupportSettings,
    peak_indices: list[int],
    segment_ids: list[int],
) -> None:
    """Each observed stretch has one complete pulse and one rising crossing."""
    time_s = [0, 15, 30, 45, 60, 150, 165, 180, 195, 210]
    values = [4, 0, 4, 0, 4] * 2
    observation = Observation.from_arrays(
        time_s[start:stop], values[start:stop], cadence_s=15, sample_offset=start
    )
    settings = AnalysisSettings(
        baseline="constant_subtract",
        detector_input=DetectorInputSettings(minimum_range=0.5),
        support=support,
    )
    peak = analyze(observation, settings).peak
    maxima = [
        event.sample_index
        for event in peak.events
        if event.kind == "maximum" and not event.censored
    ]
    assert maxima == peak_indices
    assert [s.sample_slice for s in peak.segments] == [
        (i - 2, i + 3) for i in peak_indices
    ]
    assert peak.reference_segment == 0
    assert peak.sample_slice == peak.segments[0].sample_slice
    assert peak.analyzed_duration_s == 60.0 * len(peak_indices)
    assert peak.n_cycles == len(peak_indices)
    for cycle, i, segment in zip(peak.cycles, peak_indices, segment_ids, strict=True):
        assert (cycle.start_s, cycle.peak_s, cycle.end_s) == (
            time_s[i - 1],
            time_s[i],
            time_s[i + 1],
        )
        assert (cycle.segment, cycle.cycle) == (segment, 0)
        assert cycle.height == pytest.approx(4, rel=0, abs=1e-12)
        assert all(e.segment == segment for e in peak.segments[segment].events)
    assert peak.timing.landmark == "up"
    assert peak.timing.n_intervals == 0
    assert peak.timing.period_mean_s is None
