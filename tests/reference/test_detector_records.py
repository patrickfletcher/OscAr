"""Compare both detectors with the nine independent, manufactured captures."""

import json
from collections import Counter
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from oscarkit import Status, detect_peaks, detect_plateaus, prepare_detector_input
from oscarkit._agreement import event_spectrum_agreement
from oscarkit._spectrum import SpectrumResult
from oscarkit.model import Observation, window_slice
from oscarkit.results import DetectorEvent, DetectorResult
from oscarkit.settings import (
    BaselineSettings,
    DetectorInputSettings,
    FrequencyBand,
    PeakSettings,
    PlateauSettings,
    PolynomialFit,
    ReadoutSettings,
    SamplingSettings,
    SpectrumSettings,
    SupportSettings,
)

CASES = (
    "full_periodic",
    "short_periodic",
    "full_control",
    "square_wave",
    "constant_high",
    "censored_first_state",
    "acquisition_gap",
    "excluded_run_unbridged",
    "excluded_run_bridged",
)
STATES = {"active": "high", "silent": "low", "unknown": "unknown"}


def _shared(fields: dict[str, Any]) -> DetectorInputSettings:
    return DetectorInputSettings(
        range_percentiles=fields["threshold_percentiles"],
        minimum_range=fields["minimum_amplitude"],
        interpolate_crossings=fields["interpolate"],
    )


def _rows(result: DetectorResult, offset: int) -> dict[str, list[dict[str, Any]]]:
    # The capture's indices are relative to the window. OscarKit uses the recording.
    def event_row(e: DetectorEvent) -> dict[str, Any]:
        return {
            "detector": e.detector,
            "segment_id": e.segment,
            "kind": e.kind,
            "sample_index": e.sample - offset,
            "time_s": e.time_s,
            "value": e.value,
            "confirmed_time_s": e.confirmed_s,
            "censored": e.censored,
            "cycle_id": e.cycle,
            "threshold_value": e.threshold,
        }

    return {
        "segment": [
            {
                "detector": result.detector,
                "segment_id": s.segment,
                "start_index": s.start - offset,
                "stop_index": s.stop - offset,
                "start_time_s": s.start_s,
                "end_time_s": s.end_s,
                "status": s.status,
                "lower_value": s.lower,
                "upper_value": s.upper,
                "up_threshold": s.up_threshold,
                "down_threshold": s.down_threshold,
                "reversal_threshold": s.reversal_threshold,
                "initial_state": s.initial_state,
                "filter_interval_s": s.filter_grid.interval_s
                if s.filter_grid
                else None,
            }
            for s in result.segments
        ],
        "event": [event_row(e) for e in result.events],
        "point": [event_row(e) for e in result.extrema],
        "cycle": [
            {
                "detector": c.detector,
                "segment_id": c.segment,
                "cycle_id": c.cycle,
                "start_time_s": c.start_s,
                "end_time_s": c.end_s,
                "peak_time_s": c.peak_s,
                "baseline": c.trough_level,
                "peak_value": c.peak_value,
                "amplitude": c.amplitude,
                "period_s": c.trough_to_trough_s
                if c.detector == "peak"
                else c.up_to_up_s,
                "up_time_s": c.up_s,
                "down_time_s": c.down_s,
                "active_duration_s": c.up_to_down_s,
                "silent_duration_s": c.outside_span_s
                if c.detector == "peak"
                else c.down_to_up_s,
                "active_fraction": c.up_to_down_fraction,
                "max_slope": c.max_slope,
                "min_slope": c.min_slope,
                "status": c.status,
            }
            for c in result.cycles
        ],
        "interval": [
            {
                "detector": result.detector,
                "segment_id": s.segment,
                "state": s.state,
                "start_time_s": s.start_s,
                "end_time_s": s.end_s,
                "left_censored": s.left_censored,
                "right_censored": s.right_censored,
            }
            for s in result.states
        ],
    }


def _compare_records(
    case: str,
    result: DetectorResult,
    records: list[dict[str, Any]],
    offset: int,
    signal_range: float,
) -> None:
    captured = [r for r in records if r["detector"] == result.detector]
    cycles = Counter(r["segment_id"] for r in captured if r["record_type"] == "cycle")
    rows = _rows(result, offset)
    assert set(rows) >= {r["record_type"] for r in captured}
    for kind, actual_rows in rows.items():
        wanted_rows = [r for r in captured if r["record_type"] == kind]
        for row, wanted in zip(actual_rows, wanted_rows, strict=True):
            wanted = wanted.copy()
            del wanted["record_type"]
            if kind == "segment":
                state = wanted["initial_state"]
                if result.detector == "peak":
                    assert state == "unknown"
                wanted["initial_state"] = (
                    STATES[state] if result.detector == "plateau" else None
                )
                if wanted["status"] == "below_minimum_amplitude":
                    wanted["status"] = Status.BELOW_MINIMUM_RANGE
                elif wanted["status"] == "ok" and not cycles[wanted["segment_id"]]:
                    wanted["status"] = Status.NO_COMPLETE_CYCLES
            elif kind == "interval":
                wanted["state"] = STATES[wanted["state"]]
            elif kind == "cycle" and wanted["status"] == "active_duration_unavailable":
                wanted["status"] = Status.NO_CROSSINGS
            assert row.keys() == wanted.keys()
            for name, expected in wanted.items():
                value = row[name]
                if case == "constant_high" and name in ("lower_value", "upper_value"):
                    # The exact residual of 4 minus its mean is 0. The prototype's
                    # constant polynomial fit leaves one floating-point spacing.
                    assert expected == np.spacing(4.0)
                    assert value == 0.0
                elif expected is None or isinstance(expected, (bool, str, int)):
                    assert value == expected, (kind, name)
                else:
                    if name.endswith("_s"):
                        atol, rtol = 1e-9, 1e-12
                    elif name == "active_fraction":
                        atol, rtol = 1e-12, 1e-9
                    else:
                        atol, rtol = 1e-12 * signal_range, 1e-9
                    assert value is not None
                    assert abs(value - expected) <= atol + rtol * abs(expected), (
                        kind,
                        name,
                        value,
                        expected,
                    )


@pytest.mark.parametrize("case", CASES)
def test_captured_detector_records(case: str) -> None:
    fixture = json.loads(
        Path(__file__).with_name(f"{case}.json").read_text(encoding="utf-8")
    )
    source, config, expected = (
        fixture["inputs"],
        fixture["settings"],
        fixture["expected"],
    )
    time, raw = np.array(source["time_s"]), np.array(source["values"], dtype=float)
    selected = window_slice(time, *source["bounds_s"])
    assert [selected.start, selected.stop] == expected["sample_slice"]
    mask = np.array(source["sample_exclusions"], dtype=bool)[selected]
    obs = Observation.from_arrays(
        time[selected],
        raw[selected],
        excluded=mask,
        sampling_interval_s=source["sampling_interval_s"],
        sample_offset=selected.start,
    )
    event_config = config["events"]
    peak, plateau, prep = (
        event_config["peak"],
        event_config["plateau"],
        event_config["preprocessing"],
    )
    assert prep["lowpass_cutoff_hz"] is None
    assert not prep["spectrum_guided_lowpass"]
    assert config["baseline"]["method"] == "polynomial"
    settings = ReadoutSettings(
        baseline=BaselineSettings(
            fit=PolynomialFit(degree=config["baseline"]["degree"]),
            correction=config["baseline"]["correction"],
            split="when_excluded",
        ),
        spectrum=SpectrumSettings(
            target_hz=next(
                (b["low_hz"], b["high_hz"])
                for b in config["spectral"]["bands"]
                if b["key"] == "target"
            ),
            bands=tuple(
                FrequencyBand(name=b["key"], low_hz=b["low_hz"], high_hz=b["high_hz"])
                for b in config["spectral"]["bands"]
            ),
            detrend=config["spectral"]["post_correction_detrend"],
            minimum_cycles=config["spectral"]["exploratory_minimum_cycles"],
            limited_cycles=config["spectral"]["limited_minimum_cycles"],
            strong_cycles=config["spectral"]["strong_minimum_cycles"],
            minimum_samples_per_cycle=config["oscillation"][
                "minimum_samples_per_cycle"
            ],
        ),
        sampling=SamplingSettings(
            max_gap_intervals=prep["maximum_gap_intervals"],
            bridge_max_s=config["maximum_processing_bridge_s"],
        ),
        support=replace(
            {
                "longest_continuous": SupportSettings(policy="longest_segment"),
                "all_observed_segments": SupportSettings(policy="all_segments"),
            }[config["oscillation"]["support_policy"]],
            minimum_intervals=config["oscillation"]["minimum_intervals"],
        ),
        detector_input=_shared(peak),
        peak=PeakSettings(
            reversal_fraction=peak["reversal_fraction"],
            minimum_reversal=peak["minimum_reversal"],
            span_level=peak["active_fraction"],
        ),
        plateau=PlateauSettings(
            threshold_method=plateau["threshold_method"],
            up_threshold=plateau["up_threshold"],
            down_threshold=plateau["down_threshold"],
        ),
    )
    prepared = prepare_detector_input(obs, settings)
    support = prepared.support
    captured_support = expected["analysis_support"]
    for actual, key in (
        (support.n_selected, "n_points"),
        (support.n_usable, "total_finite_points"),
        (support.n_segments, "segment_count"),
        (support.observed_duration_s, "duration_s"),
    ):
        assert actual == pytest.approx(captured_support[key])
    _compare_spectrum(
        prepared.spectrum, expected["spectral"], expected["oscillation"]["summary"]
    )
    # The prototype stored independent floors. Each comparison uses that detector's
    # own captured settings on the very same prepared samples.
    results = (
        detect_peaks(prepared),
        detect_plateaus(prepared, replace(settings, detector_input=_shared(plateau))),
    )
    records = expected["events"]["records"]
    captured_input = np.asarray(expected["events"]["detection_signal"], dtype=float)
    finite = np.isfinite(captured_input)
    signal_range = float(np.ptp(captured_input[finite]))
    np.testing.assert_array_equal(np.isfinite(prepared.values), finite)
    if case == "constant_high":
        np.testing.assert_array_equal(captured_input, np.spacing(4.0))
        np.testing.assert_array_equal(prepared.values, 0.0)
    else:
        np.testing.assert_allclose(
            prepared.values, captured_input, rtol=1e-9, atol=1e-12 * signal_range
        )
    for result in results:
        _compare_records(case, result, records, selected.start, signal_range)
        _compare_summaries(result, prepared.spectrum, expected)

        for segment in result.segments:
            window = slice(
                segment.start - selected.start, segment.stop - selected.start
            )
            expected_samples = np.flatnonzero(finite[window]) + segment.start
            samples = [i for start, stop in segment.runs for i in range(start, stop)]
            np.testing.assert_array_equal(samples, expected_samples)

    # Multi-segment support and preparation labels in the capture can imply an
    # exclusion or spectral guide even on an unfiltered acquisition gap.
    assert prepared.status is Status.OK
    assert (
        prepared.settings.support.policy
        == {
            "selected_longest_continuous": "longest_segment",
            "observed_segments_with_explicit_exclusions": "all_segments",
        }[expected["analysis_support"]["status"]]
    )
    assert sum(
        s.last_excluded - s.first_excluded + 1 for s in prepared.excluded_spans
    ) == int(mask.sum())
    assert expected["oscillation"]["summary"]["preparation_status"] in (
        "unfiltered",
        "per_segment_spectral_guides",
    )
    assert all(s.filter_grid is None for s in prepared.segments)


def _compare_spectrum(
    result: SpectrumResult, captured: dict[str, Any], summary: dict[str, Any]
) -> None:
    # These densities and integrated powers were computed by the independent capture.
    grid = captured["regularized"]
    assert result.n_grid == grid["analyzed_n_points"]
    if captured["spectrum"] is None:
        assert result.status is result.adaptive.status is Status.TOO_FEW_SAMPLES
        return
    assert result.status is Status.OK
    assert (result.n_filled, result.n_inserted, result.n_timestamp_adjusted) == (
        grid["resampled_point_count"],
        grid["inserted_point_count"],
        grid["timestamp_adjusted_point_count"],
    )
    expected_psd = captured["spectrum"]["psd_density"]
    np.testing.assert_allclose(
        result.psd, expected_psd, rtol=1e-9, atol=1e-12 * max(expected_psd)
    )
    np.testing.assert_allclose(
        result.frequency_hz,
        captured["spectrum"]["frequencies_hz"],
        rtol=1e-12,
        atol=1e-15,
    )
    for band in result.bands:
        wanted = captured["band_powers"][band.name]
        assert band.power == (
            None
            if wanted["reportable_power"] is None
            else pytest.approx(wanted["reportable_power"], rel=1e-9)
        )
        assert band.cycles_at_lower_edge == pytest.approx(
            wanted["cycles_at_lower_edge"]
        )
        if band.name in captured["peaks"]:
            assert band.peak.frequency_hz == (
                None
                if captured["peaks"][band.name]["frequency_hz"] is None
                else pytest.approx(
                    captured["peaks"][band.name]["frequency_hz"], abs=1e-15
                )
            )
    assert result.relative_primary_power == pytest.approx(
        captured["primary_fraction_of_0p2_2_cpm"]
    )
    peak = result.adaptive
    assert peak.frequency_hz == (
        None
        if summary["spectral_frequency_hz"] is None
        else pytest.approx(summary["spectral_frequency_hz"], abs=1e-15)
    )
    assert peak.power == pytest.approx(summary["spectral_total_power"], rel=1e-9)
    assert (
        peak.status
        == {"unique_peak": Status.OK, "zero_or_unavailable_power": Status.ZERO_POWER}[
            summary["spectral_status"]
        ]
    )
    assert peak.near_edge == (
        summary["spectral_peak_boundary"] if peak.frequency_hz is not None else None
    )


def _compare_summaries(
    result: DetectorResult, spectrum: SpectrumResult, expected: dict[str, Any]
) -> None:
    # The capture computed each statistic independently in the prototype.
    prefix = result.detector + "_"
    features = expected["events"]["summary_features"]
    summary = result.summary
    cycle = (
        summary.trough_to_trough
        if result.detector == "peak"
        else summary.cycle_up_to_up
    )
    for name, value in {
        "period_mean_s": cycle.mean_s,
        "period_sd_s": cycle.sd_s,
        "period_cv": cycle.cv,
        "active_duration_mean_s": summary.up_to_down_mean_s,
        "silent_duration_mean_s": summary.outside_span_mean_s
        if result.detector == "peak"
        else summary.down_to_up_mean_s,
        "max_slope_mean": summary.max_slope_mean,
        "min_slope_mean": summary.min_slope_mean,
        "observed_active_fraction": summary.states.high_state_occupancy,
    }.items():
        wanted = features[prefix + name]
        assert value == (
            None if wanted is None else pytest.approx(wanted, rel=1e-9, abs=1e-12)
        )
    osc = expected["oscillation"]["summary"]
    timing = result.timing
    agreement = event_spectrum_agreement(result, spectrum)
    for name, value in {
        "period_time_s": timing.crossing_to_crossing_mean_s,
        "period_sd_s": timing.crossing_to_crossing_sd_s,
        "period_cv": timing.crossing_to_crossing_cv,
        "rising_period_s": timing.up_to_up.mean_s if timing.up_to_up else None,
        "falling_period_s": timing.down_to_down.mean_s if timing.down_to_down else None,
        "amplitude_median": summary.amplitude_median,
        "spectral_reference_period_s": agreement.reference_crossing_to_crossing_mean_s,
        "spectral_difference_cells": agreement.fundamental_difference_cells,
        "spectral_error_cells": agreement.smallest_error_cells,
    }.items():
        wanted = osc[prefix + name]
        assert value == (
            None if wanted is None else pytest.approx(wanted, rel=1e-9, abs=1e-12)
        )
    if result.detector == "plateau":
        states = summary.states
        for name, value in {
            "known_state_duration_s": states.known_duration_s,
            "unknown_state_duration_s": states.unknown_duration_s,
            "complete_high_intervals": states.n_complete_high,
            "complete_low_intervals": states.n_complete_low,
            "high_width_mean_s": states.high_width_mean_s,
            "low_width_mean_s": states.low_width_mean_s,
            "high_fraction_lower": states.high_state_occupancy_lower,
            "high_fraction_upper": states.high_state_occupancy_upper,
            "duration_weighted_cycle_fraction": summary.up_to_down_fraction_weighted,
        }.items():
            wanted = osc[prefix + name]
            assert value == (
                None if wanted is None else pytest.approx(wanted, rel=1e-9, abs=1e-12)
            )
