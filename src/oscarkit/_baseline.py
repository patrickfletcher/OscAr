"""Fit trends on native samples and express a readout relative to its trend."""

from dataclasses import dataclass, field, replace

import numpy as np
from numpy.typing import NDArray

from oscarkit._support import observed_blocks
from oscarkit.model import Observation
from oscarkit.settings import (
    AnchoredButterworthTrend,
    BaselineSettings,
    PolynomialTrend,
    validate_sampling,
)

type Floats = NDArray[np.float64]

# In the input signal's units. This guards division, not biological signal size.
_DIVISOR_TOLERANCE = 1e-12


@dataclass(frozen=True, slots=True)
class TrendPiece:
    """One fit on retained samples within a half-open range of source indices.

    Polynomial coefficients (the anchor for a filtered fit) are in descending
    powers of (time_s - center_s) / scale_s.
    The fitted trend and the root mean square residual use the input units.
    """

    sample_slice: tuple[int, int]
    n_support: int
    status: str
    center_s: float | None = None
    scale_s: float | None = None
    coefficients: tuple[float, ...] = ()
    rmse: float | None = None
    grid_interval_s: float | None = None
    n_grid: int | None = None
    unused_tail_s: float | None = None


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


def _lowpass_residual(
    residual: Floats, order: int, cycles_per_sample: float
) -> Floats | None:
    from scipy.signal import butter, filtfilt, freqz  # type: ignore[import-untyped]

    # Gustafsson uses direct-form coefficients. A low cutoff or high order
    # can make those coefficients inaccurate even when SciPy returns numbers.
    try:
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            b, a = butter(order, cycles_per_sample, fs=1.0)
            if not np.all(np.abs(np.roots(a)) < 1):
                return None
            _, response = freqz(b, a, worN=[0.0, cycles_per_sample], fs=1.0)
            if not np.allclose(
                np.abs(response), [1.0, np.sqrt(0.5)], rtol=1e-6, atol=0
            ):
                return None
            return np.asarray(filtfilt(b, a, residual, method="gust"), dtype=np.float64)
    except (ValueError, OverflowError, np.linalg.LinAlgError):
        return None


def _fit_anchored(
    time: Floats,
    signal: Floats,
    settings: AnchoredButterworthTrend,
    cadence: float | None,
    bounds: tuple[int, int],
) -> tuple[TrendPiece, Floats | None]:
    required = max(5, 2 * settings.order + 1)
    n = len(time)
    step = settings.grid_interval_s if settings.grid_interval_s is not None else cadence
    if n < required:
        return TrendPiece(bounds, n, "too_few_samples"), None
    if step is None:
        return TrendPiece(bounds, n, "unknown_sampling_interval"), None
    if settings.transition_hz >= 0.5 / step:
        return TrendPiece(bounds, n, "filter_unsupported", grid_interval_s=step), None
    if np.max(np.diff(time)) > settings.max_interpolation_gap_s + 6e-8:
        return TrendPiece(bounds, n, "gap_exceeds_limit", grid_interval_s=step), None
    elapsed = time - time[0]
    with np.errstate(over="ignore"):
        intervals = elapsed[-1] / step
    if intervals >= np.iinfo(np.intp).max // np.dtype(np.float64).itemsize:
        return TrendPiece(bounds, n, "filter_unsupported", grid_interval_s=step), None
    n_grid = int(np.floor(intervals + 1e-9)) + 1
    if n_grid < required:
        return TrendPiece(
            bounds, n, "too_few_grid_samples", grid_interval_s=step, n_grid=n_grid
        ), None
    anchor_piece, anchor = _fit_polynomial(time, signal, settings.anchor_degree, bounds)
    if anchor is None:
        return anchor_piece, None
    grid = np.arange(n_grid) * step
    residual = np.interp(grid, elapsed, signal - anchor)
    filtered = _lowpass_residual(
        residual, settings.order, settings.transition_hz * step
    )
    if filtered is None:
        return TrendPiece(
            bounds, n, "filter_unsupported", grid_interval_s=step, n_grid=n_grid
        ), None
    fitted = anchor + np.interp(elapsed, grid, filtered)
    rmse = float(np.hypot.reduce(np.abs(signal - fitted) / np.sqrt(n)))
    if not np.isfinite(rmse):
        return TrendPiece(
            bounds, n, "fit_failed", grid_interval_s=step, n_grid=n_grid
        ), None
    return replace(
        anchor_piece,
        rmse=rmse,
        grid_interval_s=step,
        n_grid=n_grid,
        unused_tail_s=max(0.0, float(elapsed[-1] - grid[-1])),
    ), fitted


def fit_trend(
    observation: Observation,
    baseline: BaselineSettings,
    *,
    max_gap_intervals: float = 1.5,
    bridge_max_s: float = 0.0,
) -> BaselineResult:
    """Estimate the trend on retained native samples and apply the chosen correction.

    Fractional change uses (signal - trend) / trend and has unit "1".
    A near-zero divisor removes only that sample from the corrected signal.
    """
    validate_sampling(max_gap_intervals, bridge_max_s)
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
    blocks = [indices] if indices.size else []
    split = baseline.split == "at_breaks" or (
        baseline.split == "when_excluded" and observation.excluded.any()
    )
    if split and indices.size:
        if observation.cadence_s is None:
            # A sample clock is needed to distinguish a delay from an ordinary step.
            blocks = []
            status = "unknown_sampling_interval"
        else:
            blocks, _ = observed_blocks(
                observation, signal, max_gap_intervals, bridge_max_s
            )
    for block in blocks:
        bounds = (
            observation.sample_offset + int(block[0]),
            observation.sample_offset + int(block[-1]) + 1,
        )
        t, y = observation.time_s[block], signal[block]
        if isinstance(baseline.trend, PolynomialTrend):
            piece, fitted = _fit_polynomial(t, y, baseline.trend.degree, bounds)
        else:
            piece, fitted = _fit_anchored(
                t, y, baseline.trend, observation.cadence_s, bounds
            )
        pieces.append(piece)
        if fitted is not None:
            trend[block] = fitted
    untrended = int(np.count_nonzero(retained & ~np.isfinite(trend)))
    zero = 0
    if untrended and status == "ok":
        status = "partial" if untrended < indices.size else "fit_failed"
        if status == "fit_failed" and len({piece.status for piece in pieces}) == 1:
            reason = pieces[0].status
            if reason in (
                "gap_exceeds_limit",
                "unknown_sampling_interval",
                "filter_unsupported",
            ):
                status = reason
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
