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


def test_exact_quadratic_residual_against_a_positive_detector_floor() -> None:
    time = np.arange(24.0)
    x = time - 12
    values = 1 + x / 8 + x * x / 16  # All native samples are exactly representable.
    obs = Observation.from_arrays(time, values, cadence_s=1)
    recipe = BaselineSettings(trend=PolynomialTrend(degree=2), correction="subtract")
    result = analyze(
        obs,
        AnalysisSettings(
            baseline=recipe, detector_input=DetectorInputSettings(minimum_range=1e-12)
        ),
    )
    np.testing.assert_allclose(result.detector_values, 0.0, atol=1e-13, rtol=0)
    assert result.peak.n_cycles == 0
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
