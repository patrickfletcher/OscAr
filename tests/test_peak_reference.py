"""Check the manufactured inputs and their reference before porting the detector."""

import json
from pathlib import Path

import numpy as np
import pytest

from oscarkit import infer_cadence
from oscarkit.model import window_slice

REFERENCE = json.loads(
    (Path(__file__).parent / "fixtures" / "peak_reference.json").read_text(
        encoding="utf-8"
    )
)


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
