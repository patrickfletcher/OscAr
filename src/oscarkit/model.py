"""Recording times and exact window membership for imaging time series."""

import numpy as np
from numpy.typing import ArrayLike, NDArray


def _time_axis(time_s: ArrayLike) -> NDArray[np.float64]:
    times = np.asarray(time_s, dtype=np.float64)
    if times.ndim != 1 or not np.all(np.isfinite(times)):
        raise ValueError("Recording times must form a finite one-dimensional array.")
    if not np.all(times[1:] > times[:-1]):
        raise ValueError("Recording times must be strictly increasing.")
    return times


def infer_cadence(time_s: ArrayLike) -> float | None:
    """Return the recording's nominal sampling interval in seconds.

    Count steps on the full recording at the original precision of four decimal
    places in minutes. Discard steps that round to zero. A tie or an empty set
    of steps leaves the interval unknown.
    """
    times = _time_axis(time_s)
    steps_min = np.round(np.diff(times / 60.0), decimals=4)
    positive = steps_min[steps_min > 0]
    if not positive.size:
        return None
    values, counts = np.unique(positive, return_counts=True)
    modes = values[counts == counts.max()]
    return float(modes[0] * 60.0) if modes.size == 1 else None


def window_slice(time_s: ArrayLike, start_s: float, end_s: float) -> slice:
    """Return the original indices inside the closed interval in seconds.

    The returned Python slice has an exclusive stop. Both bounds must lie
    within the recording, span positive time and include at least one sample.
    An endpoint between samples keeps its exact position.
    """
    times = _time_axis(time_s)
    if not np.isfinite(start_s) or not np.isfinite(end_s) or start_s >= end_s:
        raise ValueError("Window bounds must be finite and start before they end.")
    if times.size == 0 or start_s < times[0] or end_s > times[-1]:
        raise ValueError("Window bounds must lie inside the recording.")
    first = int(np.searchsorted(times, start_s, side="left"))
    stop = int(np.searchsorted(times, end_s, side="right"))
    if first == stop:
        raise ValueError("The window contains no recorded sample.")
    return slice(first, stop)
