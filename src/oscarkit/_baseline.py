"""Fit trends on native samples and express a readout relative to its trend."""

from dataclasses import dataclass, field

import numpy as np
from numpy.typing import NDArray

from oscarkit.model import Observation
from oscarkit.settings import BaselineSettings

type Floats = NDArray[np.float64]

# In the input signal's units. This guards division, not biological signal size.
_DIVISOR_TOLERANCE = 1e-12


@dataclass(frozen=True, slots=True)
class TrendPiece:
    """One fit on retained samples within a half-open range of source indices.

    Coefficients are in descending powers of (time_s - center_s) / scale_s.
    The fitted trend and the root mean square residual use the input units.
    """

    sample_slice: tuple[int, int]
    n_support: int
    status: str
    center_s: float | None = None
    scale_s: float | None = None
    coefficients: tuple[float, ...] = ()
    rmse: float | None = None


@dataclass(frozen=True, slots=True)
class BaselineResult:
    """The fitted trend, measured signal, fit support and unavailable samples."""

    status: str
    unit: str
    pieces: tuple[TrendPiece, ...]
    n_untrended: int
    n_zero_denominator: int
    _trend: bytes | None = field(repr=False)
    _corrected: bytes = field(repr=False)

    @property
    def trend(self) -> Floats | None:
        """Return the fit in source units at retained samples, if requested."""
        return None if self._trend is None else np.frombuffer(self._trend, np.float64)

    @property
    def corrected(self) -> Floats:
        """Return the measured signal, with unavailable native samples marked NaN."""
        return np.frombuffer(self._corrected, dtype=np.float64)


def _fit_polynomial(
    time: Floats, signal: Floats, degree: int, bounds: tuple[int, int]
) -> tuple[TrendPiece, Floats | None]:
    n = len(time)
    if n <= degree:
        return TrendPiece(bounds, n, "too_few_samples"), None
    center = float(time[0] + np.mean(time - time[0]))
    if degree == 0:
        scale = 1.0
        coefficients = np.array([np.mean(signal)])
        fitted = np.full(n, coefficients[0])
    else:
        scale = float(np.max(np.abs(time - center)))
        scaled = (time - center) / scale
        try:
            # A large constant intensity should not set the precision of the slope.
            coefficients, _, rank, _ = np.linalg.lstsq(
                np.vander(scaled, degree + 1), signal - signal[0], rcond=None
            )
        except np.linalg.LinAlgError:
            return TrendPiece(bounds, n, "fit_failed"), None
        if rank != degree + 1:
            return TrendPiece(bounds, n, "fit_failed"), None
        coefficients[-1] += signal[0]
        fitted = np.polyval(coefficients, scaled)
    if not np.all(np.isfinite(fitted)):
        return TrendPiece(bounds, n, "fit_failed"), None
    residual = signal - fitted
    rmse = float(np.hypot.reduce(np.abs(residual) / np.sqrt(n)))
    if not np.isfinite(rmse):
        return TrendPiece(bounds, n, "fit_failed"), None
    piece = TrendPiece(
        bounds, n, "ok", center, scale, tuple(map(float, coefficients)), rmse
    )
    return piece, fitted


def fit_trend(observation: Observation, baseline: BaselineSettings) -> BaselineResult:
    """Estimate the trend on retained native samples and apply the chosen correction.

    Fractional change uses (signal - trend) / trend and has unit "1".
    A near-zero divisor removes only that sample from the corrected signal.
    """
    signal = observation.values
    retained = ~observation.excluded & np.isfinite(signal)
    indices = np.flatnonzero(retained)
    corrected = np.where(retained, signal, np.nan)
    unit = "1" if baseline.correction == "fractional" else observation.unit
    status = "ok"
    if not indices.size:
        if observation.exclusion_reason:
            status = "excluded"
        elif signal.size and observation.excluded.all():
            status = "all_excluded"
        else:
            status = "no_samples"
    if baseline.trend is None:
        return BaselineResult(status, unit, (), 0, 0, None, corrected.tobytes())

    trend = np.full_like(signal, np.nan)
    pieces: list[TrendPiece] = []
    if indices.size:
        bounds = (
            observation.sample_offset + int(indices[0]),
            observation.sample_offset + int(indices[-1]) + 1,
        )
        piece, fitted = _fit_polynomial(
            observation.time_s[indices], signal[indices], baseline.trend.degree, bounds
        )
        pieces.append(piece)
        if fitted is not None:
            trend[indices] = fitted
    untrended = int(np.count_nonzero(retained & ~np.isfinite(trend)))
    zero = 0
    if untrended:
        status = "fit_failed"
    if baseline.correction != "none":
        corrected = signal - trend
        if baseline.correction == "fractional":
            usable = np.isfinite(trend) & (np.abs(trend) > _DIVISOR_TOLERANCE)
            zero = int(np.count_nonzero(np.isfinite(trend) & ~usable))
            corrected = np.divide(
                corrected, trend, out=np.full_like(trend, np.nan), where=usable
            )
            if zero:
                status = "partial" if np.any(usable) else "zero_denominator"
    return BaselineResult(
        status,
        unit,
        tuple(pieces),
        untrended,
        zero,
        trend.tobytes(),
        corrected.tobytes(),
    )
