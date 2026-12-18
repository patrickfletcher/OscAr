"""Compare the headless detector and native sample selection with the reference."""

import json
from pathlib import Path

import numpy as np
import pytest

from oscarkit import analyze, infer_sampling_interval
from oscarkit.model import Observation, window_slice
from oscarkit.settings import (
    BaselineSettings,
    DetectorInputSettings,
    PeakSettings,
    PolynomialFit,
    ReadoutSettings,
    SamplingSettings,
    SupportSettings,
)

REFERENCE = json.loads(
    Path(__file__).with_name("peak_reference.json").read_text(encoding="utf-8")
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
    settings = ReadoutSettings(
        baseline=BaselineSettings(fit=PolynomialFit(), correction="subtract"),
        peak=PeakSettings(
            reversal_fraction=configured["peak"]["reversal_fraction"],
            minimum_reversal=configured["peak"]["minimum_reversal"],
            span_level=configured["peak"]["active_level"],
        ),
        detector_input=DetectorInputSettings(**detector),
        sampling=SamplingSettings(
            max_gap_intervals=configured["maximum_gap_intervals"]
        ),
        support=SupportSettings(minimum_intervals=configured["minimum_intervals"]),
    )
    time = np.asarray(REFERENCE["time_s"])
    interval = infer_sampling_interval(time)
    assert interval is not None
    for case in REFERENCE["cases"]:
        expected = case["expected"]
        signal = REFERENCE["signals"][case["signal"]]
        values = np.asarray(signal["values"])
        selected = window_slice(time, *case["bounds_s"])
        obs = Observation.from_arrays(
            time[selected],
            values[selected],
            sampling_interval_s=interval,
            sample_offset=selected.start,
            unit=REFERENCE["signal_unit"],
        )
        peak = analyze(obs, settings).peak
        assert list(peak.sample_slice or ()) == expected["sample_slice"]
        for key in ("status", "n_events", "n_cycles", "cycle_status", "span_status"):
            assert getattr(peak, key) == expected[key]
        for key, actual in (
            ("analyzed_duration_s", peak.analyzed_duration_s),
            ("cycle_period_mean_s", peak.trough_to_trough_mean_s),
            ("height_mean", peak.amplitude_mean),
            ("half_height_span_fraction", peak.up_to_down_fraction_mean),
        ):
            if expected[key] is None:
                assert actual is None
            else:
                assert actual == pytest.approx(expected[key], rel=1e-12, abs=1e-12)
        timing = expected["timing"]
        for key, timing_field in (
            ("landmark", peak.timing.crossing),
            ("n_intervals", peak.timing.n_intervals),
            ("longest_run", peak.timing.longest_run),
            ("status", peak.timing.status),
            ("cadence_supported", peak.timing.enough_adjacent_intervals),
        ):
            assert timing_field == timing[key]
        for key, measured, atol in (
            ("period_mean_s", peak.timing.crossing_to_crossing_mean_s, 1e-9),
            ("frequency_hz", peak.timing.frequency_hz, 1e-15),
        ):
            if timing[key] is None:
                assert measured is None
            else:
                assert measured == pytest.approx(timing[key], rel=1e-12, abs=atol)
        for event, wanted in zip(peak.events, expected["events"], strict=True):
            for key, value in wanted.items():
                field = getattr(event, "sample" if key == "sample_index" else key)
                if isinstance(value, float):
                    assert field == pytest.approx(value, rel=1e-12, abs=1e-9)
                else:
                    assert field == value
        known = {
            i for i in signal["component_maxima"] if selected.start <= i < selected.stop
        }
        found = {
            e.sample for e in peak.events if e.kind == "maximum" and not e.censored
        }
        assert sorted(known - found) == expected["missed_maxima"]
        assert sorted(found - known) == expected["extra_maxima"]


def test_reference_uses_original_samples_and_recording_sampling_interval() -> None:
    times = np.asarray(REFERENCE["time_s"])
    assert infer_sampling_interval(times) == REFERENCE["sampling_interval_s"]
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
