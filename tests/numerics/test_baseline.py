"""Check the fitted baseline and both correction coordinates against known signals."""

from typing import Literal

import numpy as np
import pytest

from oscarkit import Status, analyze, fit_baseline
from oscarkit.model import Observation
from oscarkit.settings import (
    AnchoredButterworthFit,
    BaselineSettings,
    DetectorInputSettings,
    PolynomialFit,
    ReadoutSettings,
)


@pytest.mark.parametrize("degree", [0, 1, 2])
@pytest.mark.parametrize("correction", ["subtract", "fractional"])
def test_known_baseline_and_residual(
    degree: int, correction: Literal["subtract", "fractional"]
) -> None:
    x = np.arange(-2.0, 3.0)
    expected_baseline = (
        20 + (2 * x if degree >= 1 else 0 * x) + (x**2 if degree == 2 else 0)
    )
    # This residual is orthogonal to 1, x and x squared, so the fit is known.
    residual = np.array([1.0, -4.0, 6.0, -4.0, 1.0])
    time = 1e9 + 3 * x
    obs = Observation.from_arrays(
        time,
        expected_baseline + residual,
        sampling_interval_s=3,
        unit="ratio",
        sample_offset=10,
    )
    baseline_settings = BaselineSettings(
        fit=PolynomialFit(degree=degree), correction=correction
    )
    result = analyze(obs, ReadoutSettings(baseline=baseline_settings))
    baseline = result.baseline
    assert baseline.fitted is not None
    np.testing.assert_allclose(baseline.fitted, expected_baseline, atol=1e-12, rtol=0)
    expected = residual if correction == "subtract" else residual / expected_baseline
    np.testing.assert_allclose(result.detector_values, expected, atol=1e-12, rtol=0)
    assert baseline.unit == ("ratio" if correction == "subtract" else "1")
    assert baseline.status == "ok"
    (piece,) = baseline.pieces
    assert piece.sample_slice == (10, 15)
    assert piece.n_support == 5
    assert piece.rmse == pytest.approx(np.sqrt(14.0))
    assert piece.center_s is not None
    assert piece.scale_s is not None
    predicted = np.polyval(piece.coefficients, (time - piece.center_s) / piece.scale_s)
    np.testing.assert_allclose(predicted, baseline.fitted, atol=1e-12)
    with pytest.raises(ValueError, match="WRITEABLE"):
        baseline.corrected.setflags(write=True)


def test_invalid_fractional_divisors_only_remove_the_affected_samples() -> None:
    x = np.arange(-2.0, 3.0)
    residual = np.array([1.0, -4.0, 6.0, -4.0, 1.0])
    obs = Observation.from_arrays(x, x + residual, sampling_interval_s=1)
    baseline_settings = BaselineSettings(
        fit=PolynomialFit(degree=1), correction="fractional"
    )
    out = analyze(obs, ReadoutSettings(baseline=baseline_settings))
    assert out.baseline.status is Status.OK
    assert out.baseline.n_zero_denominator == 1
    np.testing.assert_allclose(
        out.detector_values, [-0.5, 4, np.nan, -4, 0.5], atol=1e-12
    )
    assert out.peak.sample_slice == (0, 2)
    for level in (0.0, 1e-12, -1e-12):
        flat = Observation.from_arrays(x, np.full(5, level), sampling_interval_s=1)
        out = analyze(flat, ReadoutSettings(baseline=baseline_settings))
        assert out.baseline.status == "zero_denominator"
        assert out.baseline.n_zero_denominator == 5
        assert out.peak.n_cycles is None
        assert out.peak.status == "upstream_unavailable"


def test_fit_uses_only_retained_samples_without_a_sampling_interval() -> None:
    baseline_settings = BaselineSettings(
        fit=PolynomialFit(degree=1), correction="subtract"
    )
    for artifact in (100.0, -900.0):
        obs = Observation.from_arrays(
            [5, 7, 11, 15, 20],
            [12, artifact, np.nan, 32, 42],
            excluded=[False, True, False, False, False],
            sampling_interval_s=None,
        )
        fit = fit_baseline(obs, baseline_settings)
        assert fit.pieces[0].n_support == 3
        np.testing.assert_allclose(fit.corrected, [0, np.nan, np.nan, 0, 0], atol=1e-12)
    short = Observation.from_arrays([1], [8], sampling_interval_s=1)
    failed = fit_baseline(short, baseline_settings)
    assert (failed.status, failed.n_unfitted) == ("fit_failed", 1)
    assert failed.pieces[0].status == "too_few_samples"
    assert np.isnan(failed.corrected[0])
    raw = fit_baseline(short, BaselineSettings(fit=PolynomialFit(degree=1)))
    assert raw.status == "fit_failed"
    assert raw.corrected[0] == 8


@pytest.mark.parametrize("mode", ["subtract", "fractional"])
@pytest.mark.parametrize("factor", [1e-6, 1.0, 1e9])
def test_exact_quadratic_counts_zero_with_an_explicit_positive_floor(
    mode: Literal["subtract", "fractional"], factor: float
) -> None:
    time = np.arange(24.0)
    x = time - 12
    values = 1 + x / 8 + x * x / 16  # All native samples are exactly representable.
    obs = Observation.from_arrays(time, values * factor, sampling_interval_s=1)
    baseline_settings = BaselineSettings(fit=PolynomialFit(degree=2), correction=mode)
    unthresholded = analyze(obs, ReadoutSettings(baseline=baseline_settings))
    floor = 1e-12 * factor if mode == "subtract" else 1e-12
    result = analyze(
        obs,
        ReadoutSettings(
            baseline=baseline_settings,
            detector_input=DetectorInputSettings(minimum_range=floor),
        ),
    )
    np.testing.assert_array_equal(result.detector_values, unthresholded.detector_values)
    assert np.ptp(result.detector_values) <= floor
    assert result.peak.n_cycles == result.peak.n_events == 0
    assert result.peak.status == "below_minimum_range"
    assert result.peak.timing.crossing_to_crossing_mean_s is None


@pytest.mark.parametrize(
    ("bridge_max_s", "expected", "n_fits"),
    [(0.0, [2.0, 2.0, np.nan, 8.0, 8.0], 2), (2.0, [5.0, 5.0, np.nan, 5.0, 5.0], 1)],
)
def test_fit_pieces_follow_only_marked_bridgeable_exclusions(
    bridge_max_s: float, expected: list[float], n_fits: int
) -> None:
    settings = BaselineSettings(
        fit=PolynomialFit(), correction="subtract", split="when_excluded"
    )
    obs = Observation.from_arrays(
        [0, 1, 2, 3, 4],
        [2, 2, 999, 8, 8],
        sampling_interval_s=1,
        excluded=[False, False, True, False, False],
    )
    fit = fit_baseline(obs, settings, bridge_max_s=bridge_max_s)
    assert fit.fitted is not None
    np.testing.assert_allclose(fit.fitted, expected)
    assert len(fit.pieces) == n_fits
    assert sum(p.n_support for p in fit.pieces) == 4
    np.testing.assert_allclose(fit.corrected, obs.values - expected)


def test_unsupported_baseline_piece_does_not_erase_another_fit() -> None:
    obs = Observation.from_arrays([0, 1, 10], [5, 7, 900], sampling_interval_s=1)
    separate = BaselineSettings(
        fit=PolynomialFit(degree=1), correction="subtract", split="at_breaks"
    )
    result = analyze(obs, ReadoutSettings(baseline=separate))
    assert result.baseline.status is Status.OK
    assert result.baseline.n_unfitted == 1
    assert [p.status for p in result.baseline.pieces] == ["ok", "too_few_samples"]
    np.testing.assert_allclose(result.detector_values, [0, 0, np.nan], atol=1e-12)
    assert result.peak.sample_slice == (0, 2)
    whole = BaselineSettings(
        fit=PolynomialFit(degree=1), correction="subtract", split="when_excluded"
    )
    assert fit_baseline(obs, whole).pieces[0].n_support == 3


@pytest.mark.parametrize("frequency", [1 / 128, 1 / 32, 1 / 8])
def test_filtered_baseline_gain_and_phase(frequency: float) -> None:
    time = np.arange(2048.0)
    x = (time - time.mean()) / 512
    pulse = 10 * np.sin(2 * np.pi * frequency * time)
    quadratic = 100 + 0.5 * x + x**2
    obs = Observation.from_arrays(time, quadratic + pulse, sampling_interval_s=1)
    cutoff = 1 / 32
    anchored = AnchoredButterworthFit(transition_hz=cutoff, max_interpolation_gap_s=1)
    fit = fit_baseline(obs, BaselineSettings(fit=anchored, correction="subtract"))
    assert fit.status == "ok"
    assert fit.fitted is not None
    assert fit.pieces[0].n_grid == len(time)
    # The digital Butterworth frequency ratio uses the bilinear transform.
    # Two passes square its amplitude response and cancel the phase shift.
    warped = np.tan(np.pi * frequency) / np.tan(np.pi * cutoff)
    gain = 1 / (1 + warped ** (2 * anchored.order))
    interior = slice(256, -256)
    np.testing.assert_allclose(
        fit.fitted[interior],
        (quadratic + gain * pulse)[interior],
        atol=1e-8,
        rtol=0,
    )
    np.testing.assert_allclose(
        fit.corrected[interior], (1 - gain) * pulse[interior], atol=1e-8, rtol=0
    )


def test_filtered_quadratic_stays_on_its_native_clock() -> None:
    time = np.append(np.arange(20.0), 19.5)
    quadratic = 40 + time**2
    raw = quadratic.copy()
    raw[3] = np.nan
    raw[8] = -5000
    mask = np.arange(time.size) == 8
    obs = Observation.from_arrays(
        time + 1e8, raw, excluded=mask, sampling_interval_s=None, unit="counts"
    )
    anchored = AnchoredButterworthFit(
        transition_hz=0.1, grid_interval_s=1, max_interpolation_gap_s=2
    )
    settings = BaselineSettings(fit=anchored, correction="fractional")
    fit = fit_baseline(obs, settings)
    expected = np.where(mask | ~np.isfinite(raw), np.nan, quadratic)
    assert fit.status == "ok"
    assert fit.unit == "1"
    assert fit.fitted is not None
    np.testing.assert_allclose(fit.fitted, expected, atol=2e-12, rtol=0)
    np.testing.assert_allclose(
        fit.corrected, (raw - expected) / expected, atol=1e-12, rtol=0
    )
    (piece,) = fit.pieces
    assert (
        piece.n_support,
        piece.n_grid,
        piece.grid_interval_s,
        piece.unused_tail_s,
    ) == (19, 20, 1.0, 0.5)


@pytest.mark.parametrize(
    ("time", "interval", "anchored", "reason"),
    [
        (
            np.arange(6.0),
            1,
            AnchoredButterworthFit(transition_hz=0.1, max_interpolation_gap_s=1),
            "too_few_samples",
        ),
        (
            np.arange(10.0),
            1,
            AnchoredButterworthFit(
                transition_hz=0.1, grid_interval_s=2, max_interpolation_gap_s=1
            ),
            "too_few_samples",
        ),
        (
            np.arange(10.0),
            None,
            AnchoredButterworthFit(transition_hz=0.1, max_interpolation_gap_s=1),
            "unknown_sampling_interval",
        ),
        (
            np.arange(10.0),
            1,
            AnchoredButterworthFit(transition_hz=0.5, max_interpolation_gap_s=1),
            "filter_unsupported",
        ),
        (
            [0, 1, 2, 4, 5, 6, 7, 8],
            1,
            AnchoredButterworthFit(transition_hz=0.1, max_interpolation_gap_s=1),
            "gap_exceeds_limit",
        ),
        (
            np.arange(100.0),
            1,
            AnchoredButterworthFit(
                transition_hz=0.001, order=12, max_interpolation_gap_s=1
            ),
            "filter_unsupported",
        ),
    ],
)
def test_filtered_fit_reports_unsupported_measurements(
    time: list[float],
    interval: float | None,
    anchored: AnchoredButterworthFit,
    reason: str,
) -> None:
    obs = Observation.from_arrays(
        time, np.ones(len(time)), sampling_interval_s=interval
    )
    baseline_settings = BaselineSettings(fit=anchored, correction="subtract")
    out = analyze(obs, ReadoutSettings(baseline=baseline_settings))
    assert out.baseline.pieces[0].status == reason
    assert out.baseline.n_unfitted == len(time)
    assert np.isnan(out.detector_values).all()
    assert out.peak.status == "upstream_unavailable"
    assert out.peak.n_cycles is None
