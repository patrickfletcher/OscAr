"""Check the fitted trend and both correction coordinates against known signals."""

import csv
import json
from pathlib import Path
from typing import Literal

import numpy as np
import pytest

from oscarkit import analyze, export_results, fit_trend, load_settings
from oscarkit.model import Observation
from oscarkit.settings import (
    AnalysisSettings,
    AnchoredButterworthTrend,
    BaselineSettings,
    DetectorInputSettings,
    PolynomialTrend,
)


@pytest.mark.parametrize("degree", [0, 1, 2])
@pytest.mark.parametrize("correction", ["subtract", "fractional"])
def test_known_trend_and_residual(
    degree: int, correction: Literal["subtract", "fractional"]
) -> None:
    x = np.arange(-2.0, 3.0)
    trend = 20 + (2 * x if degree >= 1 else 0 * x) + (x**2 if degree == 2 else 0)
    # This residual is orthogonal to 1, x and x squared, so the fit is known.
    residual = np.array([1.0, -4.0, 6.0, -4.0, 1.0])
    time = 1e9 + 3 * x
    obs = Observation.from_arrays(
        time, trend + residual, cadence_s=3, unit="ratio", sample_offset=10
    )
    recipe = BaselineSettings(
        trend=PolynomialTrend(degree=degree), correction=correction
    )
    result = analyze(obs, AnalysisSettings(baseline=recipe))
    fitted = result.baseline
    assert fitted.trend is not None
    np.testing.assert_allclose(fitted.trend, trend, atol=1e-12, rtol=0)
    expected = residual if correction == "subtract" else residual / trend
    np.testing.assert_allclose(result.detector_values, expected, atol=1e-12, rtol=0)
    assert fitted.unit == ("ratio" if correction == "subtract" else "1")
    assert fitted.status == "ok"
    (piece,) = fitted.pieces
    assert piece.sample_slice == (10, 15)
    assert piece.n_support == 5
    assert piece.rmse == pytest.approx(np.sqrt(14.0))
    assert piece.center_s is not None
    assert piece.scale_s is not None
    predicted = np.polyval(piece.coefficients, (time - piece.center_s) / piece.scale_s)
    np.testing.assert_allclose(predicted, fitted.trend, atol=1e-12)
    with pytest.raises(ValueError, match="WRITEABLE"):
        fitted.corrected.setflags(write=True)


def test_invalid_fractional_divisors_only_remove_the_affected_samples() -> None:
    x = np.arange(-2.0, 3.0)
    residual = np.array([1.0, -4.0, 6.0, -4.0, 1.0])
    obs = Observation.from_arrays(x, x + residual, cadence_s=1)
    recipe = BaselineSettings(trend=PolynomialTrend(degree=1), correction="fractional")
    out = analyze(obs, AnalysisSettings(baseline=recipe))
    assert (out.baseline.status, out.baseline.n_zero_denominator) == ("partial", 1)
    np.testing.assert_allclose(
        out.detector_values, [-0.5, 4, np.nan, -4, 0.5], atol=1e-12
    )
    assert out.peak.sample_slice == (0, 2)
    for level in (0.0, 1e-12, -1e-12):
        flat = Observation.from_arrays(x, np.full(5, level), cadence_s=1)
        out = analyze(flat, AnalysisSettings(baseline=recipe))
        assert out.baseline.status == "zero_denominator"
        assert out.baseline.n_zero_denominator == 5
        assert out.peak.n_cycles is None
        assert out.peak.status == "upstream_unavailable"


def test_fit_uses_only_finite_unmasked_samples_even_without_a_known_cadence() -> None:
    recipe = BaselineSettings(trend=PolynomialTrend(degree=1), correction="subtract")
    for artifact in (100.0, -900.0):
        obs = Observation.from_arrays(
            [5, 7, 11, 15, 20],
            [12, artifact, np.nan, 32, 42],
            excluded=[False, True, False, False, False],
            cadence_s=None,
        )
        fit = fit_trend(obs, recipe)
        assert fit.pieces[0].n_support == 3
        np.testing.assert_allclose(fit.corrected, [0, np.nan, np.nan, 0, 0], atol=1e-12)
    short = Observation.from_arrays([1], [8], cadence_s=1)
    failed = fit_trend(short, recipe)
    assert (failed.status, failed.n_untrended) == ("fit_failed", 1)
    assert failed.pieces[0].status == "too_few_samples"
    assert np.isnan(failed.corrected[0])
    raw = fit_trend(short, BaselineSettings(trend=PolynomialTrend(degree=1)))
    assert raw.status == "fit_failed"
    assert raw.corrected[0] == 8


@pytest.mark.parametrize("mode", ["subtract", "fractional"])
@pytest.mark.parametrize("factor", [1e-6, 1.0, 1e9])
def test_exact_quadratic_counts_zero_under_the_default_floor(
    mode: Literal["subtract", "fractional"], factor: float
) -> None:
    time = np.arange(24.0)
    x = time - 12
    values = 1 + x / 8 + x * x / 16  # All native samples are exactly representable.
    obs = Observation.from_arrays(time, values * factor, cadence_s=1)
    recipe = BaselineSettings(trend=PolynomialTrend(degree=2), correction=mode)
    result = analyze(obs, AnalysisSettings(baseline=recipe))
    exact = analyze(
        obs,
        AnalysisSettings(
            baseline=recipe, detector_input=DetectorInputSettings(minimum_range=0)
        ),
    )
    np.testing.assert_array_equal(result.detector_values, exact.detector_values)
    (segment,) = result.peak.segments
    assert segment.effective_minimum_range is not None
    assert np.ptp(result.detector_values) <= segment.effective_minimum_range
    assert result.peak.n_cycles == result.peak.n_events == 0
    assert result.peak.status == "below_minimum_range"
    assert result.peak.timing.period_mean_s is None


def test_fractional_export_keeps_source_and_measurement_units(tmp_path: Path) -> None:
    recipe = tmp_path / "settings.toml"
    recipe.write_text(
        '[baseline]\ntrend = { method = "polynomial", degree = 0 }\n'
        'correction = "fractional"\n',
        encoding="utf-8",
    )
    obs = Observation.from_arrays(
        np.arange(5.0), [120, 80, 120, 80, 120], unit="counts", cadence_s=1
    )
    result = analyze(obs, load_settings(recipe))
    run = export_results(result, tmp_path)
    manifest = json.loads((run / "manifest.json").read_bytes())["observations"][0]
    assert (manifest["raw_unit"], manifest["unit"]) == ("counts", "1")
    assert manifest["baseline_level"] == 104
    assert manifest["baseline"]["pieces"][0]["n_support"] == 5
    assert manifest["settings"]["detector_input"]["minimum_range"] == "auto"
    assert (
        manifest["support_segments"][0]["effective_minimum_range"]
        == result.peak.segments[0].effective_minimum_range
    )
    with (run / "features.csv").open(newline="") as stream:
        (feature,) = csv.DictReader(stream)
    assert feature["unit"] == "1"
    assert float(feature["height_mean"]) == pytest.approx(40 / 104)
    with (run / "events.csv").open(newline="") as stream:
        assert all(row["unit"] == "1" for row in csv.DictReader(stream))


@pytest.mark.parametrize(
    ("bridge_max_s", "expected", "n_fits"),
    [(0.0, [2.0, 2.0, np.nan, 8.0, 8.0], 2), (2.0, [5.0, 5.0, np.nan, 5.0, 5.0], 1)],
)
def test_fit_pieces_follow_only_marked_bridgeable_exclusions(
    bridge_max_s: float, expected: list[float], n_fits: int
) -> None:
    settings = BaselineSettings(
        trend=PolynomialTrend(), correction="subtract", split="when_excluded"
    )
    obs = Observation.from_arrays(
        [0, 1, 2, 3, 4],
        [2, 2, 999, 8, 8],
        cadence_s=1,
        excluded=[False, False, True, False, False],
    )
    fit = fit_trend(obs, settings, bridge_max_s=bridge_max_s)
    assert fit.trend is not None
    np.testing.assert_allclose(fit.trend, expected)
    assert len(fit.pieces) == n_fits
    assert sum(p.n_support for p in fit.pieces) == 4
    np.testing.assert_allclose(fit.corrected, obs.values - expected)


def test_unsupported_trend_piece_does_not_erase_another_fit() -> None:
    obs = Observation.from_arrays([0, 1, 10], [5, 7, 900], cadence_s=1)
    separate = BaselineSettings(
        trend=PolynomialTrend(degree=1), correction="subtract", split="at_breaks"
    )
    result = analyze(obs, AnalysisSettings(baseline=separate))
    assert result.baseline.status == "partial"
    assert result.baseline.n_untrended == 1
    assert [p.status for p in result.baseline.pieces] == ["ok", "too_few_samples"]
    np.testing.assert_allclose(result.detector_values, [0, 0, np.nan], atol=1e-12)
    assert result.peak.sample_slice == (0, 2)
    whole = BaselineSettings(
        trend=PolynomialTrend(degree=1), correction="subtract", split="when_excluded"
    )
    assert fit_trend(obs, whole).pieces[0].n_support == 3


@pytest.mark.parametrize("frequency", [1 / 128, 1 / 32, 1 / 8])
def test_filtered_baseline_gain_and_phase(frequency: float) -> None:
    time = np.arange(2048.0)
    x = (time - time.mean()) / 512
    pulse = 10 * np.sin(2 * np.pi * frequency * time)
    quadratic = 100 + 0.5 * x + x**2
    obs = Observation.from_arrays(time, quadratic + pulse, cadence_s=1)
    cutoff = 1 / 32
    trend = AnchoredButterworthTrend(transition_hz=cutoff, max_interpolation_gap_s=1)
    fit = fit_trend(obs, BaselineSettings(trend=trend, correction="subtract"))
    assert fit.status == "ok"
    assert fit.trend is not None
    assert fit.pieces[0].n_grid == len(time)
    # The digital Butterworth frequency ratio uses the bilinear transform.
    # Two passes square its amplitude response and cancel the phase shift.
    warped = np.tan(np.pi * frequency) / np.tan(np.pi * cutoff)
    gain = 1 / (1 + warped ** (2 * trend.order))
    interior = slice(256, -256)
    np.testing.assert_allclose(
        fit.trend[interior],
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
        time + 1e8, raw, excluded=mask, cadence_s=None, unit="counts"
    )
    trend = AnchoredButterworthTrend(
        transition_hz=0.1, grid_interval_s=1, max_interpolation_gap_s=2
    )
    settings = BaselineSettings(trend=trend, correction="fractional")
    fit = fit_trend(obs, settings)
    expected = np.where(mask | ~np.isfinite(raw), np.nan, quadratic)
    assert fit.status == "ok"
    assert fit.unit == "1"
    assert fit.trend is not None
    np.testing.assert_allclose(fit.trend, expected, atol=2e-12, rtol=0)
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
    ("time", "cadence", "trend", "reason"),
    [
        (
            np.arange(6.0),
            1,
            AnchoredButterworthTrend(transition_hz=0.1, max_interpolation_gap_s=1),
            "too_few_samples",
        ),
        (
            np.arange(10.0),
            1,
            AnchoredButterworthTrend(
                transition_hz=0.1, grid_interval_s=2, max_interpolation_gap_s=1
            ),
            "too_few_grid_samples",
        ),
        (
            np.arange(10.0),
            None,
            AnchoredButterworthTrend(transition_hz=0.1, max_interpolation_gap_s=1),
            "unknown_sampling_interval",
        ),
        (
            np.arange(10.0),
            1,
            AnchoredButterworthTrend(transition_hz=0.5, max_interpolation_gap_s=1),
            "filter_unsupported",
        ),
        (
            [0, 1, 2, 4, 5, 6, 7, 8],
            1,
            AnchoredButterworthTrend(transition_hz=0.1, max_interpolation_gap_s=1),
            "gap_exceeds_limit",
        ),
        (
            np.arange(100.0),
            1,
            AnchoredButterworthTrend(
                transition_hz=0.001, order=12, max_interpolation_gap_s=1
            ),
            "filter_unsupported",
        ),
    ],
)
def test_filtered_fit_reports_unsupported_measurements(
    time: list[float],
    cadence: float | None,
    trend: AnchoredButterworthTrend,
    reason: str,
) -> None:
    obs = Observation.from_arrays(time, np.ones(len(time)), cadence_s=cadence)
    recipe = BaselineSettings(trend=trend, correction="subtract")
    out = analyze(obs, AnalysisSettings(baseline=recipe))
    assert out.baseline.pieces[0].status == reason
    assert out.baseline.n_untrended == len(time)
    assert np.isnan(out.detector_values).all()
    assert out.peak.status == "upstream_unavailable"
    assert out.peak.n_cycles is None


def test_filtered_recipe_and_grid_diagnostics_in_exports(tmp_path: Path) -> None:
    path = tmp_path / "settings.toml"
    path.write_text(
        '[baseline]\ncorrection = "subtract"\n[baseline.trend]\n'
        'method = "anchored_butterworth"\ntransition_hz = 0.1\n'
        "grid_interval_s = 1.0\nmax_interpolation_gap_s = 2\n",
        encoding="utf-8",
    )
    settings = load_settings(path)
    time = np.arange(30.0)
    obs = Observation.from_arrays(time, np.cos(time) + 5, unit="ratio", cadence_s=1)
    out = analyze(obs, settings)
    folder = export_results(out, tmp_path)
    row = json.loads((folder / "manifest.json").read_bytes())["observations"][0]
    assert row["baseline"]["rule"] == "trend.anchored_butterworth@1"
    assert row["baseline"]["pieces"][0]["n_grid"] == len(time)
    assert row["settings"]["baseline"]["trend"]["transition_hz"] == 0.1
    assert row["unit"] == row["raw_unit"] == "ratio"


def test_filter_rejects_an_invalid_recipe() -> None:
    with pytest.raises(ValueError, match="Nyquist"):
        AnchoredButterworthTrend(
            transition_hz=0.5, grid_interval_s=1, max_interpolation_gap_s=1
        )
    with pytest.raises(ValueError, match="positive and finite"):
        AnchoredButterworthTrend(transition_hz=0.1, max_interpolation_gap_s=np.nan)
    with pytest.raises(ValueError, match="positive integer"):
        AnchoredButterworthTrend(transition_hz=0.1, max_interpolation_gap_s=1, order=0)
