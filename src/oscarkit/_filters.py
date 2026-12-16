"""Numerical checks for low-pass filters and fixed detector smoothing."""

from dataclasses import dataclass, field, replace

import numpy as np
from numpy.typing import NDArray

from oscarkit._rules import FILTER_GAIN_RTOL
from oscarkit.results import Status

type Floats = NDArray[np.float64]


def usable_lowpass(b: Floats, a: Floats, cutoff: float) -> bool:
    """Check stability and the single-pass gains at DC and the normalized cutoff."""
    from scipy.signal import freqz  # type: ignore[import-untyped]

    if not np.all(np.abs(np.roots(a)) < 1):
        return False
    _, response = freqz(b, a, worN=[0.0, cutoff], fs=1.0)
    return bool(
        np.allclose(
            np.abs(response), [1.0, np.sqrt(0.5)], rtol=FILTER_GAIN_RTOL, atol=0
        )
    )


@dataclass(frozen=True, slots=True)
class FilterGrid:
    """The grid used to smooth one selected stretch for the event detector."""

    status: Status
    n_grid: int = 0
    interval_s: float | None = None
    detail: str | None = field(default=None, kw_only=True)


def fixed_lowpass(
    time: Floats, values: Floats, cadence: float, cutoff: float
) -> tuple[FilterGrid, Floats | None]:
    """Smooth on an endpoint-preserving grid and return values at native times."""
    from scipy.signal import butter, sosfiltfilt

    if len(time) < 2:
        return FilterGrid(Status.TOO_FEW_SAMPLES), None
    elapsed = time - time[0]
    with np.errstate(over="ignore"):
        intervals = elapsed[-1] / cadence
    if intervals >= np.iinfo(np.intp).max // np.dtype(np.float64).itemsize:
        return FilterGrid(
            Status.NUMERICAL_LIMIT,
            detail="The detector grid is too large to represent.",
        ), None
    n = max(2, round(float(intervals)) + 1)
    step = float(elapsed[-1]) / (n - 1)
    grid_info = FilterGrid(Status.OK, n, step)
    if cutoff >= 0.5 / cadence or cutoff >= 0.5 / step:
        return replace(
            grid_info,
            status=Status.FILTER_UNSUPPORTED,
            detail="The cutoff is at or above the recording or grid Nyquist frequency.",
        ), None
    # One second-order Butterworth section uses nine reflected points per edge.
    padlen = 9
    if n <= padlen + 1:
        return replace(
            grid_info,
            status=Status.FILTER_UNSUPPORTED,
            detail=f"The filter grid has {n} points and needs at least {padlen + 2}.",
        ), None
    grid = np.linspace(0.0, elapsed[-1], n)
    normalized = cutoff * step
    try:
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            sos = butter(2, normalized, fs=1.0, output="sos")
            if not usable_lowpass(sos[0, :3], sos[0, 3:], normalized):
                return replace(grid_info, status=Status.FILTER_UNSUPPORTED), None
            centered = np.interp(grid, elapsed, values) - values[0]
            smoothed = sosfiltfilt(sos, centered, padlen=padlen) + values[0]
            fitted = np.interp(elapsed, grid, smoothed)
    except (ValueError, OverflowError, np.linalg.LinAlgError):
        return replace(grid_info, status=Status.FILTER_UNSUPPORTED), None
    if not np.all(np.isfinite(fitted)):
        return replace(
            grid_info,
            status=Status.FILTER_UNSUPPORTED,
            detail="The filter produced a nonfinite value.",
        ), None
    return grid_info, fitted
