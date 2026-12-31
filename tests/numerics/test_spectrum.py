"""Independent frequency, power and support controls for the headless spectrum."""

import numpy as np
import pytest

from oscarkit import Recording, Status, analyze, estimate_spectrum
from oscarkit.model import Observation
from oscarkit.settings import (
    AnchoredButterworthFit,
    BaselineSettings,
    DetectorInputSettings,
    FrequencyBand,
    PolynomialFit,
    ReadoutSettings,
    SamplingSettings,
    SpectrumSettings,
    SupportSettings,
)


def test_inferred_one_second_clock_retains_broadband_power() -> None:
    # Parseval's identity for the native samples under a periodic Hann taper.
    # A slightly wrong step interpolates most of the noise and loses power.
    t = np.arange(600.0)
    y = np.random.default_rng(2026).normal(size=t.size)
    taper = 0.5 - 0.5 * np.cos(2 * np.pi * t / t.size)
    expected = np.sum((taper * y) ** 2) / np.sum(taper**2)
    rec = Recording.from_arrays(t, {"light": {"R1": y}}, recording_id="noise")
    out = estimate_spectrum(rec.observation("R1", "light"), detrend="none")
    assert out.total_power == pytest.approx(expected, rel=2e-14)
    assert (out.n_native, out.n_grid, out.n_filled) == (600, 600, 0)
    assert out.frequency_hz[-1] == 0.5


def test_export_rounding_keeps_native_values_on_all_processing_grids() -> None:
    # These are the same ticks exported to four decimal places in minutes.
    # The last timestamp falls 2 ms short. All 600 values still belong.
    ticks = np.arange(600.0)
    rounded = np.round(ticks / 60, 4) * 60
    y = np.random.default_rng(2026).normal(size=ticks.size)
    rec = Recording.from_arrays(rounded, {"light": {"R1": y}}, recording_id="rounded")
    obs = rec.observation("R1", "light")
    exact = Observation.from_arrays(ticks, y, sampling_interval_s=1)
    settings = ReadoutSettings(
        detector_input=DetectorInputSettings(lowpass_cutoff_hz=0.2)
    )
    result, reference = analyze(obs, settings), analyze(exact, settings)
    np.testing.assert_array_equal(obs.time_s, rounded)
    np.testing.assert_array_equal(result.spectrum.psd, reference.spectrum.psd)
    np.testing.assert_array_equal(result.prepared.values, reference.prepared.values)
    spec = result.spectrum
    assert (spec.n_grid, spec.n_filled, spec.unused_tail_s) == (600, 0, 0)
    assert (spec.window_coverage, spec.unanalyzed_duration_s) == (1, 0)
    assert spec.native_duration_s == pytest.approx(598.998)
    assert spec.support_duration_s == 599
    fit = AnchoredButterworthFit(transition_hz=0.05, max_interpolation_gap_s=2)
    filtered = analyze(obs, ReadoutSettings(baseline=BaselineSettings(fit=fit)))
    assert filtered.baseline.pieces[0].n_grid == 600


def test_short_window_uses_the_full_recordings_export_precision() -> None:
    # The longer of two possible steps occurs just once in this window.
    # A fit to the first ten timestamps alone would lose the last sample.
    t = np.round(1.003 * np.arange(600) / 60, 4) * 60
    rec = Recording.from_arrays(t, {"light": {"R1": t}}, recording_id="rounded")
    out = estimate_spectrum(rec.observation("R1", "light", window=(t[0], t[9])))
    assert out.sampling_interval_s == 1.003
    assert (out.status, out.n_grid, out.n_filled) == (Status.OK, 10, 0)


@pytest.mark.parametrize("step", [1.0, 0.1])
def test_two_cycle_bin_survives_a_shift_of_the_clock(step: float) -> None:
    # 64 steps fit exactly two cycles. A rounded start can shorten the
    # recorded span by a few ms without losing any samples.
    ticks = np.arange(65)
    y = np.cos(2 * np.pi * ticks / 32)
    for start in (0, 1, 96):
        t = (ticks + start) * step
        if step == 1:
            t = np.round(t / 60, 4) * 60
        rec = Recording.from_arrays(t, {"light": {"R1": y}}, recording_id="clock")
        out = estimate_spectrum(rec.observation("R1", "light"))
        assert out.adaptive.frequency_hz == 2 / (64 * step)


@pytest.mark.parametrize("scale", [1.0, 1e-24])
def test_harmonic_and_hann_normalization(scale: float) -> None:
    # Integer cycles, with the two lobes well separated even under a Hann window.
    t = np.arange(256.0) * 0.5
    signal = scale * (2 * np.sin(2 * np.pi * t / 16) + 3 * np.cos(2 * np.pi * t / 8))
    obs = Observation.from_arrays(t, signal, sampling_interval_s=0.5, unit="ratio")
    settings = ReadoutSettings(detector_input=DetectorInputSettings(minimum_range=100))
    assert analyze(obs, settings).peak.n_cycles == 0
    out = estimate_spectrum(obs, settings, detrend="none")
    assert out.status == "ok"
    assert (out.n_native, out.n_grid, out.nfft, out.n_filled) == (256, 256, 2048, 0)
    assert out.frequency_hz[np.argmax(out.psd)] == 1 / 8
    assert out.total_power == pytest.approx(6.5 * scale**2, rel=1e-12, abs=0)
    assert out.psd_unit == "ratio^2/Hz"
    assert out.bin_spacing_hz == 1 / 1024
    assert out.resolution_hz == pytest.approx(1 / 127.5)
    with pytest.raises(ValueError, match="WRITEABLE"):
        out.psd.setflags(write=True)


def test_power_at_dc_and_nyquist_and_parseval_for_a_short_nonperiodic_signal() -> None:
    t = np.arange(73.0)
    window = 0.5 - 0.5 * np.cos(2 * np.pi * t / len(t))
    for y in (np.ones_like(t) * 0.1, (-1.0) ** t, (t / 12) ** 2 + np.cos(t)):
        obs = Observation.from_arrays(t, y, sampling_interval_s=1)
        out = estimate_spectrum(obs, detrend="none")
        expected = np.sum(window**2 * y**2) / np.sum(window**2)
        assert out.total_power == pytest.approx(expected, rel=2e-14)
        assert out.frequency_hz[0] == 0
        assert out.frequency_hz[-1] == 0.5
    const = Observation.from_arrays(t, np.full_like(t, 0.1), sampling_interval_s=1)
    assert estimate_spectrum(const).total_power == 0.0
    line = Observation.from_arrays(t, 1e8 + t / 4, sampling_interval_s=1)
    assert estimate_spectrum(line, detrend="linear").total_power == pytest.approx(
        0.0, abs=1e-26
    )
    long = Observation.from_arrays(
        np.arange(2200.0), np.ones(2200), sampling_interval_s=1
    )
    assert estimate_spectrum(long).nfft == 4096


def test_no_join_across_gaps_and_no_spurious_observations_in_a_bridge() -> None:
    t = np.arange(32.0)
    y = 30 + t + np.sin(t)
    mask = t == 14
    obs = Observation.from_arrays(
        t, y, excluded=mask, sampling_interval_s=1, sample_offset=40
    )
    settings = ReadoutSettings(support=SupportSettings(policy="all_segments"))
    ref = estimate_spectrum(obs, settings)
    assert ref.segment == analyze(obs, settings).peak.reference_segment == 1
    assert ref.sample_slice == (55, 72)
    assert estimate_spectrum(obs, settings, segment=0).sample_slice == (40, 54)
    bridged = estimate_spectrum(
        obs, ReadoutSettings(sampling=SamplingSettings(bridge_max_s=2))
    )
    assert bridged.observed_slices == ((40, 54), (55, 72))
    assert (bridged.n_filled, bridged.n_native, bridged.n_grid) == (1, 31, 32)
    y[14] = np.nan
    missing = Observation.from_arrays(t, y, sampling_interval_s=1, sample_offset=40)
    assert estimate_spectrum(
        missing, ReadoutSettings(sampling=SamplingSettings(bridge_max_s=2))
    ).sample_slice == (
        55,
        72,
    )
    broken = Observation.from_arrays(
        np.r_[t, 60 + t], np.r_[y * 0, y * 0], sampling_interval_s=1
    )
    assert estimate_spectrum(broken).sample_slice == (15, 32)


def test_irregular_clock_and_partial_tail_are_measured_in_seconds() -> None:
    t = np.r_[np.arange(12.0), 12.2, 13.3, 14.5]
    obs = Observation.from_arrays(t, 5 + 2 * t, sampling_interval_s=1)
    out = estimate_spectrum(obs, detrend="none")
    assert (out.n_native, out.n_grid, out.n_filled) == (15, 15, 3)
    assert out.unused_tail_s == 0.5
    assert out.support_duration_s == 14
    np.testing.assert_allclose(
        out.psd,
        estimate_spectrum(
            Observation.from_arrays(
                np.arange(15.0), 5 + 2 * np.arange(15.0), sampling_interval_s=1
            ),
            detrend="none",
        ).psd,
        rtol=1e-12,
        atol=1e-15,
    )


def test_unavailable_spectrum_and_fractional_units() -> None:
    t = np.arange(20.0)

    def status(obs: Observation) -> str:
        out = estimate_spectrum(obs)
        assert out.total_power is None
        assert out.psd.size == 0
        return out.status

    assert (
        status(Observation.from_arrays(t[:9], t[:9], sampling_interval_s=1))
        == "too_few_samples"
    )
    short_grid = estimate_spectrum(
        Observation.from_arrays(t / 8, t, sampling_interval_s=1)
    )
    assert short_grid.status is Status.TOO_FEW_SAMPLES
    assert short_grid.detail is not None
    assert "3 points" in short_grid.detail
    assert short_grid.total_power is None
    assert short_grid.psd.size == 0
    band = short_grid.band_power(0.1, 0.2)
    assert band.status is short_grid.status
    assert band.detail == short_grid.detail
    settings = ReadoutSettings(
        baseline=BaselineSettings(fit=PolynomialFit(), correction="fractional")
    )
    zero = Observation.from_arrays(t, t * 0, sampling_interval_s=1)
    assert estimate_spectrum(zero, settings).status == "upstream_unavailable"
    obs = Observation.from_arrays(t, 2 + (t % 2), sampling_interval_s=1)
    out = estimate_spectrum(obs, settings)
    assert out.psd_unit == "1/Hz"
    assert out.total_power == pytest.approx(0.04)
    with pytest.raises(ValueError, match="segment"):
        estimate_spectrum(obs, segment=1)


def test_band_integral_includes_partial_bins_even_without_a_bin_center() -> None:
    t = np.arange(256.0)
    obs = Observation.from_arrays(
        t, np.cos(2 * np.pi * t / 8), sampling_interval_s=1, unit="counts"
    )
    spectrum = estimate_spectrum(obs)
    df = spectrum.bin_spacing_hz
    assert df is not None
    i = int(np.argmax(spectrum.psd))
    center = spectrum.frequency_hz[i]
    # The edge lies 1/2 bin above the maximum. These bounds straddle that edge.
    band = spectrum.band_power(center + df / 4, center + 3 * df / 4)
    assert band.status == "ok"
    assert band.unit == "counts^2"
    assert band.power == pytest.approx(df / 4 * (spectrum.psd[i] + spectrum.psd[i + 1]))
    full = spectrum.band_power(0.08, 0.18)
    first, second = spectrum.band_power(0.08, 0.1201), spectrum.band_power(0.1201, 0.18)
    assert first.power is not None
    assert second.power is not None
    assert full.power == pytest.approx(first.power + second.power)
    assert full.power == pytest.approx(0.5, rel=1e-5)


def test_unrepresentable_density_keeps_its_grid_and_reason() -> None:
    # A finite alternating signal of this size has power above float64's range.
    time = np.arange(16.0)
    obs = Observation.from_arrays(time, (-1.0) ** time * 1e200, sampling_interval_s=1)
    spectrum = estimate_spectrum(obs, detrend="none")
    assert spectrum.status is Status.NUMERICAL_LIMIT
    assert spectrum.detail is not None
    assert "nonfinite" in spectrum.detail
    assert spectrum.n_grid == 16
    assert spectrum.total_power is None


def test_unrepresentable_grid_reports_the_same_limit_at_each_step() -> None:
    # An 11 s span at 1e-19 s per point needs more than 2**63 float64 samples.
    time = np.arange(12.0)
    obs = Observation.from_arrays(time, time, sampling_interval_s=1e-19)
    settings = ReadoutSettings(
        sampling=SamplingSettings(max_gap_intervals=2e19),
        detector_input=DetectorInputSettings(lowpass_cutoff_hz=0.1),
    )
    spectrum = estimate_spectrum(obs, settings)
    assert spectrum.status is Status.NUMERICAL_LIMIT
    assert spectrum.psd.size == 0
    peak = analyze(obs, settings).peak
    (segment,) = peak.segments
    assert segment.filter_grid is not None
    assert segment.filter_grid.status is Status.NUMERICAL_LIMIT
    assert segment.status is peak.status is peak.timing.status is Status.NUMERICAL_LIMIT
    assert peak.n_events is None

    baseline = BaselineSettings(
        fit=AnchoredButterworthFit(transition_hz=0.1, max_interpolation_gap_s=1),
        correction="subtract",
    )
    result = analyze(
        obs,
        ReadoutSettings(
            baseline=baseline, sampling=SamplingSettings(max_gap_intervals=2e19)
        ),
    )
    assert result.baseline.status is Status.NUMERICAL_LIMIT
    assert result.baseline.pieces[0].status is Status.NUMERICAL_LIMIT
    assert result.peak.status is Status.UPSTREAM_UNAVAILABLE


def test_band_support_includes_exact_limits_and_preserves_measured_zero() -> None:
    t = np.arange(33.0)
    flat = estimate_spectrum(
        Observation.from_arrays(t, np.zeros_like(t), sampling_interval_s=1, unit="1")
    )
    eligible = flat.band_power(1 / 16, 0.5)
    assert (eligible.status, eligible.power, eligible.unit) == ("ok", 0.0, "1")
    assert (
        eligible.cycles_at_lower_edge,
        eligible.samples_per_cycle_at_upper_edge,
    ) == (2, 2)
    short = flat.band_power(np.nextafter(1 / 16, 0.0), 0.5)
    assert (short.status, short.power) == ("insufficient_duration", None)
    nyquist = flat.band_power(1 / 16, np.nextafter(0.5, 1.0))
    assert (nyquist.status, nyquist.power) == ("band_exceeds_nyquist", None)
    for lo, hi in [(0.0, 0.1), (0.1, 0.1), (0.1, np.inf), (np.nan, 0.5)]:
        with pytest.raises(ValueError, match="edges"):
            flat.band_power(lo, hi)
    with pytest.raises(ValueError, match="cycle"):
        flat.band_power(1 / 16, 0.5, minimum_cycles=0)
    unavailable = estimate_spectrum(
        Observation.from_arrays([0, 1], [5, 5], sampling_interval_s=1)
    ).band_power(0.1, 0.3)
    assert (unavailable.status, unavailable.power) == ("too_few_samples", None)


def test_named_bands_and_guidance_use_the_unsmoothed_segment() -> None:
    # A 16 s sinusoid peaks at 1/16 Hz. Identical primary and denominator
    # ranges have a power ratio of one. The guide cap is half the Nyquist.
    from dataclasses import replace

    from oscarkit import find_support

    t = np.arange(256.0)
    x = np.sin(2 * np.pi * t / 16)
    band = FrequencyBand(name="pulse", low_hz=1 / 32, high_hz=1 / 8)
    settings = ReadoutSettings(
        spectrum=SpectrumSettings(
            target_hz=(1 / 32, 1 / 8), bands=(band,), primary_band="pulse"
        ),
        detector_input=DetectorInputSettings(
            spectrum_guided=True, guide_multiplier=10, guide_nyquist_fraction=0.5
        ),
    )
    obs = Observation.from_arrays(t, x, sampling_interval_s=1.0)
    result = analyze(obs, settings)
    assert estimate_spectrum(find_support(obs, settings)) == result.spectrum
    assert result.spectrum.adaptive.frequency_hz == 1 / 16
    assert result.spectrum.relative_primary_power == 1
    assert result.spectrum.bands[0].support_tier == "strong"
    assert result.peak.segments[0].cutoff_hz == 0.25
    # The reference near-zero tolerance is absolute in signal units.
    tiny = analyze(
        Observation.from_arrays(t, x * 1e-24, sampling_interval_s=1), settings
    )
    assert (
        tiny.spectrum.adaptive.status
        is tiny.peak.segments[0].guide_status
        is Status.ZERO_POWER
    )
    assert tiny.peak.segments[0].smoothing == "off"
    assert np.array_equal(tiny.prepared.values, x * 1e-24)
    # Each segment has its own guide, including the unfiltered flat second segment.
    from oscarkit.settings import SupportSettings

    pieces = Observation.from_arrays(
        np.r_[t, t + 300], np.r_[x, np.zeros_like(x)], sampling_interval_s=1
    )
    both = analyze(
        pieces, replace(settings, support=SupportSettings(policy="all_segments"))
    )
    assert [s.smoothing for s in both.peak.segments] == ["spectrum_guided", "off"]
    assert both.peak.segments[1].guide_status is Status.ZERO_POWER


def test_a_range_between_bin_centers_has_no_frequencies() -> None:
    # Bins lie every 1/2048 Hz, at 0.09961 and 0.10010 Hz around this range.
    # The range still holds part of the sine's power in the second bin's cell.
    t = np.arange(256.0)
    band = FrequencyBand(name="narrow", low_hz=0.09998, high_hz=0.1)
    spectrum = SpectrumSettings(
        target_hz=(0.09998, 0.1), bands=(band,), primary_band="narrow"
    )
    obs = Observation.from_arrays(t, np.sin(2 * np.pi * 0.1 * t), sampling_interval_s=1)
    result = estimate_spectrum(obs, ReadoutSettings(spectrum=spectrum))
    assert result.adaptive.status is Status.NO_FREQUENCIES_IN_BAND
    assert result.bands[0].peak is not None
    assert result.bands[0].peak.status is Status.NO_FREQUENCIES_IN_BAND
    assert result.adaptive.power is not None
    assert result.adaptive.power > 0


def test_noise_can_supply_a_spectral_guide() -> None:
    # Fixed independent noise control in the decision register. Count complete cycles.
    t = np.arange(256) * 0.5
    obs = Observation.from_arrays(
        t, np.random.default_rng(2026).normal(size=256), sampling_interval_s=0.5
    )
    spectrum = SpectrumSettings(target_hz=(2 / 60, 10 / 60))
    off = analyze(obs, ReadoutSettings(spectrum=spectrum))
    guided = analyze(
        obs,
        ReadoutSettings(
            spectrum=spectrum,
            detector_input=DetectorInputSettings(spectrum_guided=True),
        ),
    )
    assert guided.spectrum == off.spectrum
    assert guided.spectrum.adaptive.frequency_hz == 93 / 1024
    assert (off.peak.n_cycles, guided.peak.n_cycles) == (18, 10)


def test_direct_and_named_bands_respect_the_same_target() -> None:
    # The requested band lies below Nyquist (0.5 Hz) but above the target.
    t = np.arange(97.0)
    band = FrequencyBand(name="fast", low_hz=0.12, high_hz=0.2)
    settings = ReadoutSettings(
        spectrum=SpectrumSettings(target_hz=(0.01, 0.1), bands=(band,))
    )
    spectrum = estimate_spectrum(
        Observation.from_arrays(t, t, sampling_interval_s=1), settings
    )
    direct = spectrum.band_power(band.low_hz, band.high_hz)
    assert direct.status is spectrum.bands[0].status is Status.BAND_EXCEEDS_NYQUIST
    assert direct.power is spectrum.bands[0].power is None


def test_longest_segment_reports_partition_before_selection() -> None:
    # A central exclusion bisects 25 samples into two equal 12-sample runs.
    time = np.arange(25.0) * 15.0
    obs = Observation.from_arrays(
        time, time, sampling_interval_s=15, excluded=(time == 180)
    )
    support = analyze(obs).support
    assert (support.n_segments, len(support.segments)) == (2, 1)
    assert (support.n_usable, support.n_selected) == (24, 12)
    assert support.segments[0].runs == ((0, 12),)


def test_adaptive_search_includes_exact_two_cycle_lower_edge() -> None:
    # 64 steps of 6 s give exactly 384 s. Two cycles occupy FFT bin 64.
    # Subtracting these two endpoints in minutes rounds the span downward.
    time = 125.0 + 6.0 * np.arange(65)
    frequency = 2 / 384
    values = np.cos(2 * np.pi * (time - time[0]) * frequency)
    result = analyze(
        Observation.from_arrays(time, values, sampling_interval_s=6),
        ReadoutSettings(detector_input=DetectorInputSettings(spectrum_guided=True)),
    )
    assert result.spectrum.adaptive.low_hz == frequency
    assert result.spectrum.adaptive.frequency_hz == frequency
    assert result.peak.segments[0].cutoff_hz == 4 * frequency
    minutes = time / 60
    assert 2 / (minutes[-1] - minutes[0]) > 60 * frequency
