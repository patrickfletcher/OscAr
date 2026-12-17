"""Loss of timing support, original indices, and peak threshold conventions."""

import numpy as np
import pytest

from oscarkit import Status, analyze, estimate_spectrum
from oscarkit.model import Observation
from oscarkit.settings import (
    DetectorInputSettings,
    PeakSettings,
    ReadoutSettings,
    SupportSettings,
)


@pytest.mark.parametrize(
    ("values", "interval", "status"),
    [
        ([np.nan, np.nan], 1.0, "no_samples"),
        ([1.0], 1.0, "too_few_samples"),
        ([1.0, 2.0], None, "unknown_sampling_interval"),
    ],
)
def test_unavailable_counts(
    values: list[float], interval: float | None, status: str
) -> None:
    result = analyze(
        Observation.from_arrays(
            np.arange(len(values)), values, sampling_interval_s=interval
        ),
        ReadoutSettings(),
    ).peak
    assert result.status == status
    assert result.n_events is None
    assert result.timing.crossing_to_crossing_mean_s is None


def test_longest_segment_and_original_indices_respect_missing_samples_and_gaps() -> (
    None
):
    times = [0, 1, 2, 6, 7, 8, 9, 10, 11, 12]
    values = [0, 1, 0, 0, 4, 0, 4, 0, 2, np.nan]
    excluded = np.zeros(len(times), dtype=bool)
    excluded[8] = True
    obs = Observation.from_arrays(
        times, values, excluded=excluded, sampling_interval_s=1.0, sample_offset=20
    )
    result = analyze(obs, ReadoutSettings())
    assert result.peak.sample_slice == (23, 28)
    assert result.peak.events[1].sample == 24
    assert np.isnan(result.detector_values[8])
    tie = Observation.from_arrays([0, 1, 5, 6], [0, 2, 0, 2], sampling_interval_s=1)
    assert analyze(tie, ReadoutSettings()).peak.sample_slice == (0, 2)


def test_exact_reversal_does_not_confirm_and_flat_top_keeps_first_maximum() -> None:
    obs = Observation.from_arrays(
        [0, 1, 2, 3, 4], [0, 1, 2, 2, 0], sampling_interval_s=1
    )
    result = analyze(obs, ReadoutSettings(peak=PeakSettings(reversal_fraction=0.5)))
    assert [(e.kind, e.sample, e.confirmed_s) for e in result.peak.events] == [
        ("minimum", 0, 2.0),
        ("maximum", 2, 4.0),
        ("minimum", 4, None),
    ]
    flat = analyze(
        obs, ReadoutSettings(detector_input=DetectorInputSettings(minimum_range=2.0))
    )
    assert flat.peak.n_events == 0
    assert flat.peak.status == "below_minimum_range"


def test_literal_zero_and_resolvable_peaks_at_two_signal_scales() -> None:
    time = np.arange(14.0)
    pulse = time % 2
    offset = 128.0
    raw = offset + 4 * np.spacing(offset) * pulse
    obs = Observation.from_arrays(time, raw, sampling_interval_s=1)
    assert analyze(obs).peak.n_cycles == 5
    literal = ReadoutSettings(detector_input=DetectorInputSettings(minimum_range=0.0))
    assert analyze(obs, literal).peak.n_cycles == 5
    larger = offset + 64 * np.spacing(offset) * pulse
    separated = Observation.from_arrays(
        np.r_[time, time + 50], np.r_[larger, 1e-24 * pulse], sampling_interval_s=1
    )
    result = analyze(
        separated, ReadoutSettings(support=SupportSettings(policy="all_segments"))
    )
    assert [len(s.cycles) for s in result.peak.segments] == [5, 5]


def test_physical_range_floor_and_reversal_answer_different_questions() -> None:
    # A large excursion qualifies the segment. Smaller reversals still need
    # their own criterion if the researcher wants to suppress them.
    time = np.arange(17.0)
    y = np.array([0, 10, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 10, 0])
    obs = Observation.from_arrays(time, y, sampling_interval_s=1)
    qualified = analyze(
        obs,
        ReadoutSettings(
            detector_input=DetectorInputSettings(minimum_range=2),
            peak=PeakSettings(reversal_fraction=0.05),
        ),
    )
    quieter = analyze(
        obs,
        ReadoutSettings(
            detector_input=DetectorInputSettings(minimum_range=2),
            peak=PeakSettings(reversal_fraction=0.05, minimum_reversal=2),
        ),
    )
    assert qualified.peak.n_cycles is not None
    assert qualified.peak.n_cycles > 2
    assert quieter.peak.n_cycles == 0


def test_fixed_lowpass_at_its_cutoff_has_half_amplitude_and_no_phase_shift() -> None:
    t = np.arange(1024.0)
    pulse = 4 * np.cos(2 * np.pi * t / 32)
    obs = Observation.from_arrays(
        t, 100 + pulse, sampling_interval_s=1, sample_offset=10
    )
    settings = ReadoutSettings(
        detector_input=DetectorInputSettings(lowpass_cutoff_hz=1 / 32)
    )
    out = analyze(obs, settings)
    # Compare steady-state gain after the finite-record edge transient decays.
    interior = slice(256, 768)
    np.testing.assert_allclose(
        out.detector_values[interior], 100 + pulse[interior] / 2, atol=1e-10, rtol=0
    )
    maxima = [
        e for e in out.peak.events if e.kind == "maximum" and 256 <= e.time_s < 768
    ]
    assert len(maxima) == 16
    assert all(e.sample == int(e.time_s) + 10 and e.time_s % 32 == 0 for e in maxima)
    np.testing.assert_allclose([e.value for e in maxima], 102, atol=1e-10, rtol=0)
    assert estimate_spectrum(obs, settings) == estimate_spectrum(obs)
    np.testing.assert_array_equal(out.baseline.corrected, obs.values)


def test_detector_filtering_keeps_native_gaps_and_partial_results() -> None:
    t = np.r_[np.arange(32.0), np.arange(50.0, 57.0)]
    y = 5 + np.sin(t)
    mask = t == 15
    obs = Observation.from_arrays(t, y, excluded=mask, sampling_interval_s=1)
    settings = ReadoutSettings(
        bridge_max_s=2,
        support=SupportSettings(policy="all_segments"),
        detector_input=DetectorInputSettings(lowpass_cutoff_hz=0.1),
    )
    out = analyze(obs, settings)
    first, short = out.peak.segments
    assert first.runs == ((0, 15), (16, 32))
    assert first.filter_grid is not None
    assert (first.filter_grid.n_grid, first.filter_grid.interval_s) == (32, 1)
    assert np.isnan(out.detector_values[15])
    assert np.isfinite(out.detector_values[16:32]).all()
    assert short.filter_grid is not None
    assert short.filter_grid.status is Status.FILTER_UNSUPPORTED
    assert short.filter_grid.detail is not None
    assert "7 points" in short.filter_grid.detail
    assert np.isnan(out.detector_values[32:]).all()
    # Only the first segment supplied detector input.
    assert out.peak.status is first.status
    assert out.peak.n_unanalyzed_segments == 1


def test_cutoff_checks_both_the_recording_and_endpoint_grid_nyquist() -> None:
    t = np.arange(22.0) * 1.02
    obs = Observation.from_arrays(t, np.cos(t), sampling_interval_s=1)
    for cutoff in (0.495, 0.5):
        settings = ReadoutSettings(
            detector_input=DetectorInputSettings(lowpass_cutoff_hz=cutoff)
        )
        out = analyze(obs, settings)
        assert out.peak.status == "filter_unsupported"
        assert out.peak.n_cycles is None
        assert out.peak.timing.crossing_to_crossing_mean_s is None
        assert np.isnan(out.detector_values).all()
        grid = out.peak.segments[0].filter_grid
        assert grid is not None
        assert grid.status is Status.FILTER_UNSUPPORTED
        assert grid.detail is not None
        assert "Nyquist" in grid.detail
        assert grid.interval_s == pytest.approx(1.02)
    unknown = Observation.from_arrays(t, np.cos(t), sampling_interval_s=None)
    assert np.isnan(analyze(unknown, settings).detector_values).all()
    with pytest.raises(ValueError, match="cutoff"):
        DetectorInputSettings(lowpass_cutoff_hz=0)


def test_falling_edge_timing_and_sampled_crossings() -> None:
    values = np.tile([0, 1, 2, 3, 5, 7, 4, 1], 6)
    time = np.arange(len(values), dtype=float)
    obs = Observation.from_arrays(time, values, sampling_interval_s=1)
    settings = ReadoutSettings(
        detector_input=DetectorInputSettings(interpolate_crossings=False)
    )
    peak = analyze(obs, settings).peak
    assert peak.timing.crossing == "down"
    assert peak.timing.crossing_to_crossing_mean_s == 8.0
    assert len(peak.timing.intervals) == peak.timing.n_intervals
    for entry in peak.timing.intervals:
        assert entry.start_s == peak.cycles[entry.first_cycle].down_s
        assert entry.end_s == peak.cycles[entry.second_cycle].down_s
    for event in peak.events:
        if event.kind in {"up", "down"}:
            assert event.time_s == time[event.sample]
            assert event.value == values[event.sample]


def test_wholly_excluded_observation_has_an_unavailable_count() -> None:
    obs = Observation.from_arrays(
        [0, 1], [2, 3], excluded=[True, True], sampling_interval_s=1
    )
    peak = analyze(obs, ReadoutSettings()).peak
    assert peak.status == "all_excluded"
    assert peak.n_cycles is None
    assert peak.timing.n_intervals is None


def test_each_segment_chooses_an_edge_and_the_combined_timing_pools_slopes() -> None:
    # The longer segment has two fast rises. The shorter one has three fast falls.
    first = [6, 0, 6, 4, 2, 0, 6, 4, 2, 0, 6] + [6] * 10
    second = [6, 0, 2, 4, 6, 0, 2, 4, 6, 0, 2, 4, 6, 0, 6]
    times = np.r_[np.arange(len(first)), 30 + np.arange(len(second))]
    obs = Observation.from_arrays(times, first + second, sampling_interval_s=1)
    settings = ReadoutSettings(
        support=SupportSettings(policy="all_segments"), minimum_intervals=3
    )
    peak = analyze(obs, settings).peak
    assert peak.reference_segment == 0
    assert [s.timing.crossing for s in peak.segments] == ["up", "down"]
    assert peak.timing.crossing == "down"
    assert peak.timing.n_intervals == 3
    assert peak.timing.longest_run == 2
    assert peak.timing.period_supported is False
    assert peak.timing.crossing_to_crossing_mean_s == 4.0
    supported = [i for i in peak.timing.intervals if i.status is Status.OK]
    assert [(i.segment, i.first_cycle, i.second_cycle) for i in supported] == [
        (0, 0, 1),
        (1, 0, 1),
        (1, 1, 2),
    ]
    (separate,) = [
        i for i in peak.timing.intervals if i.status is Status.SEPARATE_CYCLE_RUNS
    ]
    assert (
        separate.segment,
        separate.first_cycle,
        separate.second_cycle,
        separate.duration_s,
    ) == (0, 1, 0, None)
    for interval in supported:
        cycles = peak.segments[interval.segment].cycles
        assert (interval.start_s, interval.end_s) == (
            cycles[interval.first_cycle].down_s,
            cycles[interval.second_cycle].down_s,
        )


def test_missing_and_excluded_samples_isolate_quiet_and_active_segments() -> None:
    values = [1, np.nan] + [0] * 8 + [999, 4, 0, 4, 0, 4]
    obs = Observation.from_arrays(
        np.arange(16),
        values,
        excluded=np.arange(16) == 10,
        sampling_interval_s=1,
        sample_offset=9,
    )
    peak = analyze(
        obs, ReadoutSettings(support=SupportSettings(policy="all_segments"))
    ).peak
    assert [
        (s.sample_slice, s.status, s.analyzed_duration_s) for s in peak.segments
    ] == [
        ((9, 10), "too_few_samples", None),
        ((11, 19), "below_minimum_range", 7.0),
        ((20, 25), "ok", 4.0),
    ]
    assert peak.reference_segment == 1
    assert peak.status is Status.OK
    assert peak.n_unanalyzed_segments == 1
    assert peak.sample_slice == (11, 19)
    assert peak.n_cycles == 1
    assert peak.analyzed_duration_s == 11.0
    assert [
        e.sample for e in peak.events if e.kind == "maximum" and not e.censored
    ] == [22]


def test_only_isolated_samples_cannot_supply_a_count_or_duration() -> None:
    obs = Observation.from_arrays([1, 5, 9], [0, 4, 0], sampling_interval_s=1)
    peak = analyze(
        obs, ReadoutSettings(support=SupportSettings(policy="all_segments"))
    ).peak
    assert [seg.sample_slice for seg in peak.segments] == [(0, 1), (1, 2), (2, 3)]
    assert peak.status == "too_few_samples"
    assert peak.analyzed_duration_s is None
    assert peak.n_cycles is None
    assert peak.n_unanalyzed_segments is None
    assert peak.timing.n_intervals is None


def test_bridge_preserves_native_peaks_and_rejects_the_crossing_cycle() -> None:
    times = np.arange(24) * 15.0
    values = np.tile([4.0, 0.0], 12)
    mask = np.arange(24) == 10
    for artifact in (1e4, -9e3):
        values[mask] = artifact
        obs = Observation.from_arrays(
            times, values, excluded=mask, sampling_interval_s=15, sample_offset=40
        )
        peak = analyze(obs, ReadoutSettings(bridge_max_s=30)).peak
        (span,) = peak.excluded_spans
        assert (span.first_excluded, span.last_excluded) == (50, 50)
        assert (span.start_s, span.end_s, span.bridgeable) == (
            135,
            165,
            True,
        )
        (segment,) = peak.segments
        assert segment.runs == ((40, 50), (51, 64))
        assert peak.analyzed_duration_s == 315.0
        np.testing.assert_array_equal(
            [c.peak_s for c in peak.cycles], times[[2, 4, 6, 8, 14, 16, 18, 20]]
        )
        (rejected,) = segment.rejected_cycles
        assert (rejected.start_s, rejected.end_s) == (135, 195)
        assert all(e.sample != 50 and e.cycle != rejected.cycle for e in peak.events)
        assert peak.timing.n_intervals == 6
        assert peak.timing.longest_run == 3
        for interval in peak.timing.intervals:
            if interval.status == Status.OK:
                assert interval.start_s is not None
                assert interval.end_s is not None
                assert interval.end_s <= 135 or interval.start_s >= 165
            else:
                assert interval.status is Status.CROSSES_EXCLUSION
                assert interval.duration_s is None


def test_gap_and_bridge_apply_their_own_time_tolerances() -> None:
    # At a 1 s interval, 0.5 microseconds fits the segment allowance (1
    # microsecond) but exceeds the bridge allowance (0.06 microseconds).
    time = [0.0, 1.0, 2.5000005, 3.5000005]
    values = [0, 1, 2, 3]
    settings = ReadoutSettings(
        bridge_max_s=3, support=SupportSettings(policy="all_segments")
    )
    whole = Observation.from_arrays(time, values, sampling_interval_s=1)
    assert analyze(whole, settings).peak.sample_slice == (0, 4)
    masked = Observation.from_arrays(
        time, values, sampling_interval_s=1, excluded=[False, True, False, False]
    )
    peak = analyze(masked, settings).peak
    assert [s.sample_slice for s in peak.segments] == [(0, 1), (2, 4)]
    assert not peak.excluded_spans[0].bridgeable


@pytest.mark.parametrize(
    ("times", "values", "mask", "width"),
    [
        ([0, 1, 2, 3, 4], [0, 4, 0, 4, 0], [False, False, True, False, False], 1.9),
        ([0, 1, 8, 9, 10], [0, 4, 0, 4, 0], [False, False, True, False, False], 20),
        ([0, 1, 2, 3, 4], [0, 4, np.nan, 4, 0], [False] * 5, 20),
        ([0, 1, 2, 3, 4], [0, 4, 0, np.nan, 0], [False, False, True, False, False], 20),
    ],
)
def test_wide_missing_and_delayed_runs_do_not_bridge(
    times: list[float], values: list[float], mask: list[bool], width: float
) -> None:
    obs = Observation.from_arrays(times, values, excluded=mask, sampling_interval_s=1)
    peak = analyze(
        obs,
        ReadoutSettings(
            bridge_max_s=width, support=SupportSettings(policy="all_segments")
        ),
    ).peak
    assert len(peak.segments) == 2
    assert not any(f.bridgeable for f in peak.excluded_spans)


@pytest.mark.parametrize(
    ("start", "stop", "support", "peak_indices", "segment_ids"),
    [
        pytest.param(0, 5, SupportSettings(), [2], [0], id="first-segment"),
        pytest.param(5, 10, SupportSettings(), [7], [0], id="second-segment"),
        pytest.param(0, 10, SupportSettings(), [2], [0], id="default-longest-segment"),
        pytest.param(
            0,
            10,
            SupportSettings(policy="all_segments"),
            [2, 7],
            [0, 1],
            id="all-segments",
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
    """Each segment has one complete pulse and one rising crossing."""
    time_s = [0, 15, 30, 45, 60, 150, 165, 180, 195, 210]
    values = [4, 0, 4, 0, 4] * 2
    observation = Observation.from_arrays(
        time_s[start:stop],
        values[start:stop],
        sampling_interval_s=15,
        sample_offset=start,
    )
    settings = ReadoutSettings(
        baseline="constant_subtract",
        detector_input=DetectorInputSettings(minimum_range=0.5),
        support=support,
    )
    peak = analyze(observation, settings).peak
    maxima = [
        event.sample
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
        assert cycle.amplitude == pytest.approx(4, rel=0, abs=1e-12)
        assert all(e.segment == segment for e in peak.segments[segment].events)
    assert peak.timing.crossing == "up"
    assert peak.timing.n_intervals == 0
    assert peak.timing.crossing_to_crossing_mean_s is None
