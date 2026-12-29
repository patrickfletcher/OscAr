"""Hand-counted sample, crossing, plateau-state and harmonic summaries."""

from dataclasses import replace

import numpy as np
import pytest

from oscarkit import Status, analyze
from oscarkit._agreement import event_spectrum_agreement
from oscarkit.model import Observation
from oscarkit.settings import (
    BaselineSettings,
    DetectorInputSettings,
    PlateauSettings,
    PolynomialFit,
    ReadoutSettings,
    SamplingSettings,
    SpectrumSettings,
    SupportSettings,
)


def test_sample_levels_use_retained_native_values() -> None:
    # Native times have steps 1,1,2,1,1,1. The reference contains [2,4,6].
    obs = Observation.from_arrays(
        [0, 1, 2, 4, 5, 6, 7],
        [2, 4, 6, 100, np.nan, 8, 10],
        sampling_interval_s=1,
        excluded=[False, False, False, True, False, False, False],
    )
    result = analyze(
        obs,
        ReadoutSettings(
            baseline=BaselineSettings(fit=PolynomialFit(), correction="subtract"),
            sampling=SamplingSettings(step_tolerance_s=0.5),
        ),
    )
    s = result.samples
    assert (s.n_missing, s.n_excluded_finite, s.n_observed, s.n_samples) == (1, 1, 5, 7)
    assert (
        s.median_step_s,
        s.n_irregular_steps,
        s.largest_step_s,
        s.max_step_deviation_s,
    ) == (1, 1, 2, 1)
    assert (s.raw_start, s.raw_end, s.raw_mean, s.raw_median) == (2, 10, 6, 6)
    assert (s.baseline_min, s.baseline_mean, s.baseline_max, s.n_fit_support) == (
        6,
        6,
        6,
        5,
    )
    assert s.baseline_rmse == pytest.approx(np.sqrt(8))
    assert s.spread_p95_p5 == pytest.approx(7.2)
    assert s.signal_range == 8
    assert s.reference_spread_p95_p5 == pytest.approx(3.6)
    assert s.reference_rms_variation == pytest.approx(np.sqrt(8 / 3))


def test_plateau_widths_and_landmarks_have_their_own_denominators() -> None:
    # Rises at 1,5,11,19 and falls at 3,8,13,22 s. Censored end
    # states count towards occupancy. Threshold crossings use the sample time.
    t = np.arange(25.0)
    x = np.zeros_like(t)
    for start, stop in [(1, 3), (5, 8), (11, 13), (19, 22)]:
        x[start:stop] = 2
    r = analyze(
        Observation.from_arrays(t, x, sampling_interval_s=1),
        ReadoutSettings(
            plateau=PlateauSettings(
                threshold_method="absolute", up_threshold=1, down_threshold=1
            ),
            detector_input=DetectorInputSettings(interpolate_crossings=False),
        ),
    ).plateau
    states = r.summary.states
    assert states.high_state_occupancy == pytest.approx(10 / 24)
    assert (states.known_duration_s, states.unknown_duration_s) == (24, 0)
    assert (
        states.high_state_occupancy_upper
        == states.high_state_occupancy_lower
        == states.high_state_occupancy
    )
    assert (states.n_complete_high, states.n_complete_low) == (4, 3)
    assert states.high_width_mean_s == 2.5
    assert states.low_width_mean_s == pytest.approx((2 + 3 + 6) / 3)
    # All three plateau cycles end at the next rise. Only two pairs of
    # adjacent complete cycles supply a rising- or falling-crossing interval.
    assert r.summary.cycle_up_to_up.n == 3
    assert r.summary.cycle_up_to_up.mean_s == 6
    assert r.summary.cycle_up_to_up.sd_s == 2
    assert r.timing.up_to_up is not None
    assert (r.timing.up_to_up.n, r.timing.up_to_up.mean_s) == (2, 5)
    assert r.timing.up_to_up.sd_s == pytest.approx(np.sqrt(2))
    # Cycle durations [4, 6, 8] s and rising intervals [4, 6] s give
    # different sample standard deviations and means.
    assert r.summary.cycle_up_to_up.cv == pytest.approx(2 / 6)
    assert r.timing.up_to_up.cv == pytest.approx(np.sqrt(2) / 5)
    assert r.timing.down_to_down is not None
    assert r.timing.down_to_down.mean_s == 5
    assert r.summary.up_to_down_fraction_weighted == pytest.approx(7 / 18)


def test_harmonics_use_the_reference_duration_and_crossings() -> None:
    # The longer segment repeats every 8 s, the second every 4 s. Their
    # pooled spacing differs. A reference peak at 2/8 Hz matches harmonic 2.
    t = np.arange(65.0)
    obs = Observation.from_arrays(
        np.r_[t, t[:33] + 100],
        np.r_[np.cos(2 * np.pi * t / 8), np.cos(2 * np.pi * t[:33] / 4)],
        sampling_interval_s=1,
    )
    result = analyze(
        obs, ReadoutSettings(support=SupportSettings(policy="all_segments"))
    )
    frequency = 0.25
    ref = replace(
        result.spectrum,
        adaptive=replace(result.spectrum.adaptive, frequency_hz=frequency),
    )
    a = event_spectrum_agreement(result.peak, ref)
    assert a.reference_crossing_to_crossing_mean_s == pytest.approx(8)
    assert a.matched_harmonic == 2
    assert a.agrees
    assert [h.error_cells for h in a.errors] == pytest.approx([8, 0, 8])
    off = replace(ref, adaptive=replace(ref.adaptive, frequency_hz=frequency + 1 / 64))
    a = event_spectrum_agreement(result.peak, off)
    assert a.smallest_error_cells == pytest.approx(1)
    assert a.agrees is False
    assert a.matched_harmonic is None
    assert result.peak.summary.states.occupancy_status is Status.NOT_APPLICABLE


def test_frequency_qualification_needs_a_nonempty_search_range() -> None:
    # The trace has a measured 8 s interval. Even the top of the target
    # admits fewer than two cycles in the 64 s native span.
    t = np.arange(65.0)
    r = analyze(
        Observation.from_arrays(t, np.cos(2 * np.pi * t / 8), sampling_interval_s=1),
        ReadoutSettings(spectrum=SpectrumSettings(target_hz=(0.001, 0.01))),
    )
    assert r.peak.timing.frequency_hz == pytest.approx(0.125)
    assert r.spectrum.adaptive.status is Status.EMPTY_SEARCH_RANGE
    assert r.peak.timing.frequency_in_search is None
    assert r.peak.timing == r.peak.segments[0].timing


def test_failed_filter_time_is_outside_plateau_occupancy_bounds() -> None:
    # A 64 s constant high segment can be filtered. A separate 3 s segment
    # cannot supply the filter edges. All 64 analyzed seconds are known high.
    time = np.r_[np.arange(65.0), np.arange(4.0) + 100]
    r = analyze(
        Observation.from_arrays(time, np.ones_like(time), sampling_interval_s=1),
        ReadoutSettings(
            support=SupportSettings(policy="all_segments"),
            detector_input=DetectorInputSettings(lowpass_cutoff_hz=0.2),
            plateau=PlateauSettings(
                threshold_method="absolute", up_threshold=0.5, down_threshold=0.5
            ),
        ),
    )
    states = r.plateau.summary.states
    assert r.plateau.analyzed_duration_s == states.known_duration_s == 64
    assert states.high_state_occupancy_lower == states.high_state_occupancy_upper == 1
    assert states.unknown_duration_s == 0
    single = analyze(Observation.from_arrays([0], [1], sampling_interval_s=1))
    assert single.samples.n_irregular_steps is None
    assert single.samples.sampling_status is Status.TOO_FEW_SAMPLES
