"""Fit baselines on native samples and express a readout relative to its baseline."""

from dataclasses import dataclass, field, replace

import numpy as np
from numpy.typing import NDArray

from oscarkit._filters import usable_lowpass
from oscarkit._rules import FRACTIONAL_DIVISOR_ATOL, GAP_ATOL_S, GRID_FLOOR_ATOL
from oscarkit._support import split_segments
from oscarkit.model import Observation
from oscarkit.results import Status
from oscarkit.settings import (
    AnchoredButterworthFit,
    BaselineSettings,
    PolynomialFit,
    validate_sampling,
)

type Floats = NDArray[np.float64]


@dataclass(frozen=True, slots=True)
class BaselinePiece:
    """One fit on retained samples within a half-open range of source indices.

    Polynomial coefficients (the anchor for a filtered fit) are in descending
    powers of (time_s - center_s) / scale_s.
    The fitted baseline and the root mean square residual use the input units.
    """

    sample_slice: tuple[int, int]
    n_support: int
    status: Status
    center_s: float | None = None
    scale_s: float | None = None
    coefficients: tuple[float, ...] = ()
    rmse: float | None = None
    grid_interval_s: float | None = None
    n_grid: int | None = None
    unused_tail_s: float | None = None
    anchor_rmse: float | None = None
    max_observed_gap_s: float | None = None
    max_chord_deviation: float | None = None
    min_abs_level: float | None = None
    detail: str | None = field(default=None, kw_only=True)


@dataclass(frozen=True, slots=True)
class BaselineResult:
    """The fitted baseline, measured signal, fit support and unavailable samples."""

    status: Status
    unit: str
    pieces: tuple[BaselinePiece, ...]
    n_unfitted: int
    n_zero_denominator: int
    _fitted: bytes | None = field(repr=False)
    _corrected: bytes = field(repr=False)

    @property
    def fitted(self) -> Floats | None:
        """Return the fitted baseline in source units at retained samples."""
        return None if self._fitted is None else np.frombuffer(self._fitted, np.float64)

    @property
    def corrected(self) -> Floats:
        """Return the measured signal, with unavailable native samples marked NaN."""
        return np.frombuffer(self._corrected, dtype=np.float64)


def _fit_polynomial(
    time: Floats, signal: Floats, degree: int, bounds: tuple[int, int]
) -> tuple[BaselinePiece, Floats | None]:
    n = len(time)
    if n <= degree:
        return BaselinePiece(bounds, n, Status.TOO_FEW_SAMPLES), None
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
            return BaselinePiece(bounds, n, Status.FIT_FAILED), None
        if rank != degree + 1:
            return BaselinePiece(bounds, n, Status.FIT_FAILED), None
        coefficients[-1] += signal[0]
        fitted = np.polyval(coefficients, scaled)
    if not np.all(np.isfinite(fitted)):
        return BaselinePiece(bounds, n, Status.FIT_FAILED), None
    residual = signal - fitted
    rmse = float(np.hypot.reduce(np.abs(residual) / np.sqrt(n)))
    if not np.isfinite(rmse):
        return BaselinePiece(bounds, n, Status.FIT_FAILED), None
    piece = BaselinePiece(
        bounds, n, Status.OK, center, scale, tuple(map(float, coefficients)), rmse
    )
    return piece, fitted


def _lowpass_residual(
    residual: Floats, order: int, cycles_per_sample: float
) -> Floats | None:
    from scipy.signal import butter, filtfilt  # type: ignore[import-untyped]

    # Gustafsson uses direct-form coefficients. A low cutoff or high order
    # can make those coefficients inaccurate even when SciPy returns numbers.
    try:
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            b, a = butter(order, cycles_per_sample, fs=1.0)
            if not usable_lowpass(b, a, cycles_per_sample):
                return None
            return np.asarray(filtfilt(b, a, residual, method="gust"), dtype=np.float64)
    except (ValueError, OverflowError, np.linalg.LinAlgError):
        return None


def _fit_anchored(
    time: Floats,
    signal: Floats,
    settings: AnchoredButterworthFit,
    interval: float | None,
    bounds: tuple[int, int],
) -> tuple[BaselinePiece, Floats | None]:
    required = max(5, 2 * settings.order + 1)
    n = len(time)
    step = (
        settings.grid_interval_s if settings.grid_interval_s is not None else interval
    )
    if n < required:
        return BaselinePiece(bounds, n, Status.TOO_FEW_SAMPLES), None
    if step is None:
        return BaselinePiece(bounds, n, Status.UNKNOWN_SAMPLING_INTERVAL), None
    if settings.transition_hz >= 0.5 / step:
        return BaselinePiece(
            bounds,
            n,
            Status.FILTER_UNSUPPORTED,
            grid_interval_s=step,
            detail="The cutoff reaches or exceeds the grid's Nyquist frequency.",
        ), None
    if np.max(np.diff(time)) > settings.max_interpolation_gap_s + GAP_ATOL_S:
        return BaselinePiece(
            bounds, n, Status.GAP_EXCEEDS_LIMIT, grid_interval_s=step
        ), None
    elapsed = time - time[0]
    with np.errstate(over="ignore"):
        intervals = elapsed[-1] / step
    if intervals >= np.iinfo(np.intp).max // np.dtype(np.float64).itemsize:
        return BaselinePiece(
            bounds,
            n,
            Status.NUMERICAL_LIMIT,
            grid_interval_s=step,
            detail="The baseline grid is too large to represent.",
        ), None
    n_grid = int(np.floor(intervals + GRID_FLOOR_ATOL)) + 1
    if n_grid < required:
        return BaselinePiece(
            bounds,
            n,
            Status.TOO_FEW_SAMPLES,
            grid_interval_s=step,
            n_grid=n_grid,
            detail=f"The baseline grid has {n_grid} points and needs {required}.",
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
        return BaselinePiece(
            bounds, n, Status.FILTER_UNSUPPORTED, grid_interval_s=step, n_grid=n_grid
        ), None
    fitted = anchor + np.interp(elapsed, grid, filtered)
    rmse = float(np.hypot.reduce(np.abs(signal - fitted) / np.sqrt(n)))
    if not np.isfinite(rmse):
        return BaselinePiece(
            bounds, n, Status.FIT_FAILED, grid_interval_s=step, n_grid=n_grid
        ), None
    return replace(
        anchor_piece,
        rmse=rmse,
        anchor_rmse=anchor_piece.rmse,
        max_observed_gap_s=float(np.max(np.diff(time))),
        max_chord_deviation=float(
            np.max(
                np.abs(
                    fitted
                    - (fitted[0] + elapsed / elapsed[-1] * (fitted[-1] - fitted[0]))
                )
            )
        ),
        min_abs_level=float(np.min(np.abs(fitted))),
        grid_interval_s=step,
        n_grid=n_grid,
        unused_tail_s=max(0.0, float(elapsed[-1] - grid[-1])),
    ), fitted


def fit_baseline(
    observation: Observation,
    baseline: BaselineSettings,
    *,
    max_gap_intervals: float = 1.5,
    bridge_max_s: float = 0.0,
) -> BaselineResult:
    """Fit the baseline on retained native samples and apply the chosen correction.

    Fractional change uses (signal - baseline) / baseline and has unit "1".
    A near-zero divisor removes only that sample from the corrected signal.
    """
    validate_sampling(max_gap_intervals, bridge_max_s)
    signal = observation.values
    retained = ~observation.excluded & np.isfinite(signal)
    indices = np.flatnonzero(retained)
    corrected = np.where(retained, signal, np.nan)
    unit = "1" if baseline.correction == "fractional" else observation.unit
    status = Status.OK
    if not indices.size:
        if signal.size and observation.excluded.all():
            status = Status.ALL_EXCLUDED
        else:
            status = Status.NO_SAMPLES
    if baseline.fit is None:
        return BaselineResult(status, unit, (), 0, 0, None, corrected.tobytes())

    curve = np.full_like(signal, np.nan)
    pieces: list[BaselinePiece] = []
    parts = [indices] if indices.size else []
    split = baseline.split == "at_breaks" or (
        baseline.split == "when_excluded" and observation.excluded.any()
    )
    if split and indices.size:
        if observation.sampling_interval_s is None:
            # A sample clock is needed to distinguish a delay from an ordinary step.
            parts = []
            status = Status.UNKNOWN_SAMPLING_INTERVAL
        else:
            parts, _ = split_segments(
                observation, signal, max_gap_intervals, bridge_max_s
            )
    for part in parts:
        bounds = (
            observation.sample_offset + int(part[0]),
            observation.sample_offset + int(part[-1]) + 1,
        )
        t, y = observation.time_s[part], signal[part]
        if isinstance(baseline.fit, PolynomialFit):
            piece, fitted = _fit_polynomial(t, y, baseline.fit.degree, bounds)
        else:
            piece, fitted = _fit_anchored(
                t, y, baseline.fit, observation.sampling_interval_s, bounds
            )
        pieces.append(piece)
        if fitted is not None:
            curve[part] = fitted
    unfitted = int(np.count_nonzero(retained & ~np.isfinite(curve)))
    zero = 0
    if unfitted and unfitted == indices.size and status is Status.OK:
        status = Status.FIT_FAILED
        if len({piece.status for piece in pieces}) == 1:
            reason = pieces[0].status
            if reason in (
                Status.GAP_EXCEEDS_LIMIT,
                Status.UNKNOWN_SAMPLING_INTERVAL,
                Status.FILTER_UNSUPPORTED,
                Status.NUMERICAL_LIMIT,
            ):
                status = reason
    if baseline.correction != "none":
        corrected = signal - curve
        if baseline.correction == "fractional":
            usable = np.isfinite(curve) & (np.abs(curve) > FRACTIONAL_DIVISOR_ATOL)
            zero = int(np.count_nonzero(np.isfinite(curve) & ~usable))
            corrected = np.divide(
                corrected, curve, out=np.full_like(curve, np.nan), where=usable
            )
            if zero and not np.any(usable):
                status = Status.ZERO_DENOMINATOR
    return BaselineResult(
        status,
        unit,
        tuple(pieces),
        unfitted,
        zero,
        curve.tobytes(),
        corrected.tobytes(),
    )
