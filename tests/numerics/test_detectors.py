"""Known landmark times, state durations and support on hand-counted traces."""

from dataclasses import replace

import numpy as np
import pytest

from oscarkit import (
    Status,
    analyze,
    detect_peaks,
    detect_plateaus,
    prepare_detector_input,
)
from oscarkit.model import Observation
from oscarkit.settings import (
    DetectorInputSettings,
    PlateauSettings,
    ReadoutSettings,
    SupportSettings,
)


def test_square_wave_records_on_the_original_clock() -> None:
    # Each step moves 4 units in 1 s. The thresholds are 3 and 1 units.
    time = np.arange(9.0)
    obs = Observation.from_arrays(
        time, [0, 0, 4, 4, 0, 0, 4, 4, 0], sampling_interval_s=1, sample_offset=20
    )
    settings = ReadoutSettings(
        plateau=PlateauSettings(up_threshold=0.75, down_threshold=0.25)
    )
    result = analyze(obs, settings).plateau
    (segment,) = result.segments
    assert (segment.start, segment.stop, segment.runs, segment.initial_state) == (
        20,
        29,
        ((20, 29),),
        "low",
    )
    assert (
        segment.lower,
        segment.upper,
        segment.up_threshold,
        segment.down_threshold,
    ) == (0, 4, 3, 1)
    assert [
        (e.kind, e.sample, e.time_s, e.confirmed_s, e.threshold) for e in result.events
    ] == [
        ("up", 22, 1.75, 2, 3),
        ("down", 24, 3.75, 4, 1),
        ("up", 26, 5.75, 6, 3),
        ("down", 28, 7.75, 8, 1),
    ]
    assert [(s.state, s.start_s, s.end_s) for s in result.states] == [
        ("low", 0, 1.75),
        ("high", 1.75, 3.75),
        ("low", 3.75, 5.75),
        ("high", 5.75, 7.75),
        ("low", 7.75, 8),
    ]
    (cycle,) = result.cycles
    assert (
        cycle.up_to_up_s,
        cycle.up_to_down_s,
        cycle.down_to_up_s,
        cycle.up_to_down_fraction,
    ) == (4, 2, 2, 0.5)
    assert (
        cycle.peak_value,
        cycle.trough_level,
        cycle.amplitude,
        cycle.max_slope,
        cycle.min_slope,
    ) == (4, 0, 4, 4, -4)
    assert [(e.kind, e.sample, e.confirmed_s) for e in result.extrema] == [
        ("maximum", 22, 5.75),
        ("minimum", 24, 5.75),
    ]
    assert (result.n_events, result.n_cycles) == (4, 1)


def test_constant_high_state_and_floor_on_reused_input() -> None:
    # A constant level above both absolute thresholds has 6 s of high time.
    obs = Observation.from_arrays([0, 2, 4, 6], [4] * 4, sampling_interval_s=2)
    settings = ReadoutSettings(
        plateau=PlateauSettings(
            threshold_method="absolute", up_threshold=3, down_threshold=2
        )
    )
    prepared = prepare_detector_input(obs, settings)
    plateau = detect_plateaus(prepared)
    (state,) = plateau.states
    assert (
        state.state,
        state.start_s,
        state.end_s,
        state.left_censored,
        state.right_censored,
    ) == ("high", 0, 6, True, True)
    assert (plateau.analyzed_duration_s, plateau.n_events, plateau.n_cycles) == (
        6,
        0,
        0,
    )
    for changed in (
        replace(settings, detector_input=DetectorInputSettings(minimum_range=1)),
        replace(settings, plateau=PlateauSettings()),
    ):
        limited = detect_plateaus(prepared, changed)
        assert limited.status is Status.BELOW_MINIMUM_RANGE
        assert (limited.segments[0].lower, limited.segments[0].upper) == (4, 4)
        assert limited.states == ()
        assert limited.n_events == 0


def test_unknown_first_state_and_repeated_threshold_values() -> None:
    # The first 2 is strictly between 1 and 3. Reaching either threshold
    # once changes state. Staying there adds no transition.
    values = [2, 3, 3, 4, 1, 1, 3, 3, 1, 1, 3]
    obs = Observation.from_arrays(np.arange(len(values)), values, sampling_interval_s=1)
    settings = ReadoutSettings(
        plateau=PlateauSettings(
            threshold_method="absolute", up_threshold=3, down_threshold=1
        )
    )
    plateau = detect_plateaus(obs, settings)
    assert [(e.kind, e.time_s, e.censored) for e in plateau.events] == [
        ("up", 1, True),
        ("down", 4, False),
        ("up", 6, False),
        ("down", 8, False),
        ("up", 10, False),
    ]
    assert [
        (s.state, s.left_censored, s.right_censored) for s in plateau.states[:2]
    ] == [("unknown", True, True), ("high", True, False)]
    assert [(c.start_s, c.end_s) for c in plateau.cycles] == [(6, 10)]
    # A single common threshold also needs a strict approach from the other side.
    tied = Observation.from_arrays(
        np.arange(9), [0, 1, 1, 2, 1, 1, 0, 1, 1], sampling_interval_s=1
    )
    equal = replace(
        settings,
        plateau=PlateauSettings(
            threshold_method="absolute", up_threshold=1, down_threshold=1
        ),
    )
    assert [(e.kind, e.time_s) for e in detect_plateaus(tied, equal).events] == [
        ("up", 1),
        ("down", 4),
        ("up", 7),
    ]


def test_acquisition_gap_ends_states_and_cycles() -> None:
    # Each side contains a rise and no fall. The 7 s gap supplies no state time.
    obs = Observation.from_arrays(
        [0, 1, 2, 3, 10, 11, 12, 13], [0, 0, 4, 4] * 2, sampling_interval_s=1
    )
    result = detect_plateaus(
        obs, ReadoutSettings(support=SupportSettings(policy="all_segments"))
    )
    assert [(e.segment, e.time_s) for e in result.events] == [(0, 1.5), (1, 11.5)]
    assert (result.n_cycles, result.analyzed_duration_s) == (0, 6)
    assert result.states[1].end_s == 3
    assert result.states[1].right_censored
    assert result.states[2].start_s == 10
    assert result.states[2].left_censored


def test_bridge_clips_high_state_and_rejects_its_cycle() -> None:
    # The 3 s exclusion between retained neighbours 3 and 6 splits a high
    # state, but the two rising crossings still define a rejected cycle.
    obs = Observation.from_arrays(
        np.arange(11),
        [0, 0, 4, 4, 99, 99, 4, 0, 0, 4, 4],
        sampling_interval_s=1,
        excluded=[False] * 4 + [True] * 2 + [False] * 5,
    )
    result = detect_plateaus(obs, ReadoutSettings(bridge_max_s=3))
    (segment,) = result.segments
    assert segment.runs == ((0, 4), (6, 11))
    high = [s for s in result.states if s.state == "high"]
    assert (high[0].start_s, high[0].end_s, high[0].right_censored) == (1.5, 3, True)
    assert (high[1].start_s, high[1].end_s, high[1].left_censored) == (6, 6.6, True)
    (rejected,) = segment.rejected_cycles
    assert (rejected.start_s, rejected.end_s, rejected.status) == (
        1.5,
        8.5,
        Status.CROSSES_EXCLUSION,
    )
    assert (
        result.n_cycles,
        result.n_events,
        result.analyzed_duration_s,
        result.extrema,
    ) == (0, 3, 7, ())


def test_peak_time_outside_span_and_time_to_next_rise() -> None:
    # Troughs at 1, 3 and 8 s bound unequal pulses. The first spans 1.5 to 2.5 s,
    # leaving 1 s inside its troughs. Its next rising crossing is at 5.5 s.
    obs = Observation.from_arrays(
        np.arange(10), [4, 0, 4, 0, 0, 0, 4, 4, 0, 4], sampling_interval_s=1
    )
    first, last = detect_peaks(obs).cycles
    assert (
        first.trough_to_trough_s,
        first.up_to_down_s,
        first.outside_span_s,
        first.down_to_up_s,
    ) == (2, 1, 1, 3)
    assert first.down_to_up_status is Status.OK
    assert (last.outside_span_s, last.down_to_up_s, last.down_to_up_status) == (
        3,
        None,
        Status.TOO_FEW_INTERVALS,
    )


def test_crossing_at_bridge_edge_needs_a_native_slope_pair() -> None:
    # The rising crossing is exactly at 2 s. Its predecessor at 1 s was
    # excluded. The cycle itself lies entirely on retained samples.
    obs = Observation.from_arrays(
        np.arange(7),
        [0, 99, 2, 4, 0, 0, 4],
        sampling_interval_s=1,
        excluded=[False, True, False, False, False, False, False],
    )
    plateau = detect_plateaus(
        obs,
        ReadoutSettings(
            bridge_max_s=2,
            plateau=PlateauSettings(
                threshold_method="absolute", up_threshold=2, down_threshold=1
            ),
        ),
    )
    (cycle,) = plateau.cycles
    assert (cycle.up_s, cycle.down_s) == (2, 3.75)
    assert plateau.segments[0].timing == plateau.timing
    assert (plateau.timing.crossing, plateau.timing.status) == (
        None,
        Status.NO_CROSSINGS,
    )


def test_equal_slopes_on_the_seconds_clock_choose_rising() -> None:
    # Every adjacent pair changes by exactly 4 units in 1 s. Converting
    # these times to minutes first rounds some steps in opposite directions.
    obs = Observation.from_arrays(np.arange(1, 9), [0, 4] * 4, sampling_interval_s=1)
    result = analyze(obs)
    for detector, count in ((result.peak, 1), (result.plateau, 2)):
        timing = detector.timing
        assert (
            timing.crossing,
            timing.crossing_to_crossing_mean_s,
            timing.n_intervals,
        ) == ("up", 2, count)


def test_threshold_changes_reuse_prepared_samples(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # A one-sided time gap makes the longer, second segment the only input.
    # A floor above its entire filtered range must give zero events.
    t = np.r_[0.0, 1.0, np.arange(10.0, 74.0)]
    obs = Observation.from_arrays(t, np.sin(t), sampling_interval_s=1)
    settings = ReadoutSettings(
        detector_input=DetectorInputSettings(lowpass_cutoff_hz=0.1)
    )
    direct = analyze(obs, settings)
    assert np.isnan(direct.prepared.values[:2]).all()
    assert np.isfinite(direct.prepared.values[2:]).all()
    assert not direct.prepared.values.flags.writeable

    def unexpected_filter(*args: object) -> None:
        pytest.fail("Detecting on prepared input ran the filter again.")

    monkeypatch.setattr("oscarkit._detect.fixed_lowpass", unexpected_filter)
    assert detect_peaks(direct.prepared) == direct.peak
    assert detect_plateaus(direct.prepared) == direct.plateau
    changed = replace(
        settings, detector_input=replace(settings.detector_input, minimum_range=10)
    )
    for measured in (
        detect_peaks(direct.prepared, changed),
        detect_plateaus(direct.prepared, changed),
    ):
        assert measured.n_events == 0
        assert (
            measured.key,
            measured.unit,
            measured.sampling_interval_s,
            measured.settings,
        ) == (
            obs.key,
            obs.unit,
            1,
            changed,
        )
    with pytest.raises(ValueError, match="Prepare detector input"):
        detect_peaks(direct.prepared, ReadoutSettings())


@pytest.mark.parametrize(
    ("times", "status"),
    [
        ([0, 1, 3], Status.UNKNOWN_SAMPLING_INTERVAL),
        ([9], Status.TOO_FEW_SAMPLES),
    ],
)
@pytest.mark.parametrize(
    "support", [SupportSettings(), SupportSettings(policy="all_segments")]
)
def test_unavailable_segments_keep_their_native_bounds(
    times: list[int], status: Status, support: SupportSettings
) -> None:
    # Having the native indices does not require knowing the sampling interval.
    obs = Observation.from_arrays(
        times, np.arange(len(times)), sample_offset=10, sampling_interval_s=None
    )
    result = analyze(obs, ReadoutSettings(support=support))
    assert np.isnan(result.prepared.values).all()
    for detector in (result.peak, result.plateau):
        (segment,) = detector.segments
        assert segment.runs == ((10, 10 + len(times)),)
        assert (segment.start_s, segment.end_s, segment.status) == (
            times[0],
            times[-1],
            status,
        )
        assert (segment.lower, segment.upper, detector.n_events) == (None, None, None)
