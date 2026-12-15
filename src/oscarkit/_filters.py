"""Numerical checks for low-pass filters and fixed detector smoothing."""

from dataclasses import dataclass, replace

import numpy as np
from numpy.typing import NDArray

type Floats = NDArray[np.float64]


def usable_lowpass(b: Floats, a: Floats, cutoff: float) -> bool:
    """Check stability and the single-pass gains at DC and the normalized cutoff."""
    from scipy.signal import freqz  # type: ignore[import-untyped]

    if not np.all(np.abs(np.roots(a)) < 1):
        return False
    _, response = freqz(b, a, worN=[0.0, cutoff], fs=1.0)
    return bool(np.allclose(np.abs(response), [1.0, np.sqrt(0.5)], rtol=1e-6, atol=0))


@dataclass(frozen=True, slots=True)
class FilterGrid:
    """The grid used to smooth one selected stretch for the event detector."""

    status: str
    n_grid: int = 0
    interval_s: float | None = None


def fixed_lowpass(
    time: Floats, values: Floats, cadence: float, cutoff: float
) -> tuple[FilterGrid, Floats | None]:
    """Smooth on an endpoint-preserving grid and return values at native times."""
    from scipy.signal import butter, sosfiltfilt

    if len(time) < 2:
        return FilterGrid("too_few_samples"), None
    elapsed = time - time[0]
    with np.errstate(over="ignore"):
        intervals = elapsed[-1] / cadence
    if intervals >= np.iinfo(np.intp).max // np.dtype(np.float64).itemsize:
        return FilterGrid("grid_unsupported"), None
    n = max(2, round(float(intervals)) + 1)
    step = float(elapsed[-1]) / (n - 1)
    detail = FilterGrid("ok", n, step)
    if cutoff >= 0.5 / cadence or cutoff >= 0.5 / step:
        return replace(detail, status="cutoff_at_or_above_nyquist"), None
    # One second-order Butterworth section uses nine reflected points per edge.
    padlen = 9
    if n <= padlen + 1:
        return replace(detail, status="insufficient_filter_support"), None
    grid = np.linspace(0.0, elapsed[-1], n)
    normalized = cutoff * step
    try:
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            sos = butter(2, normalized, fs=1.0, output="sos")
            if not usable_lowpass(sos[0, :3], sos[0, 3:], normalized):
                return replace(detail, status="filter_unsupported"), None
            centered = np.interp(grid, elapsed, values) - values[0]
            smoothed = sosfiltfilt(sos, centered, padlen=padlen) + values[0]
            fitted = np.interp(elapsed, grid, smoothed)
    except (ValueError, OverflowError, np.linalg.LinAlgError):
        return replace(detail, status="filter_unsupported"), None
    if not np.all(np.isfinite(fitted)):
        return replace(detail, status="nonfinite_filter_output"), None
    return detail, fitted
