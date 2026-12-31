"""Infer the full recording's interval and recognize an aligned processing grid."""

from collections.abc import Iterator
from math import fsum, isfinite, ulp

import numpy as np
from numpy.typing import NDArray

from oscarkit._rules import CLOCK_ROUNDOFF_ULPS, STEP_GROUP_RTOL, sampling_tolerance_s

type Floats = NDArray[np.float64]


def _clock_precision(times: Floats, steps: Floats, interval: float) -> float:
    """Allow for subtraction at the source clock's magnitude and export rounding."""
    error = CLOCK_ROUNDOFF_ULPS * ulp(max(abs(times[0]), abs(times[-1])))
    if not steps.size:
        return error
    low, high = float(steps.min()), float(steps.max())
    quantum = high - low
    # Rounding successive times gives two adjacent step lengths. Require both
    # to recur, so a single short step or a partial tail is not evidence.
    if error < quantum <= STEP_GROUP_RTOL * interval:
        short = steps - low <= error
        units = low / quantum
        if (
            2 <= short.sum() <= len(steps) - 2
            and np.all(short | (high - steps <= error))
            and abs(low - round(units) * quantum) <= error * units
        ):
            return quantum + error
    return error


def grid_precision(times: Floats, interval: float) -> float:
    """Find the clock's rounding allowance once, before selecting windows."""
    if len(times) < 2:
        return 0.0
    steps = np.diff(times)
    single = steps[np.abs(steps - interval) <= STEP_GROUP_RTOL * interval]
    precision = _clock_precision(times, single, interval)
    if not sampling_tolerance_s(interval) < precision <= STEP_GROUP_RTOL * interval:
        return 0.0
    elapsed = times - times[0]
    ticks = np.rint(elapsed / interval)
    if np.ptp(elapsed - ticks * interval) > precision:
        return 0.0
    return precision


def _candidates(mean: float) -> Iterator[float]:
    """Acquisition settings can specify whole hertz or decimal seconds."""
    rate = 1 / mean
    if isfinite(rate) and rate >= 1:
        yield 1 / round(rate)
    for places in range(15):
        yield round(mean, places)


def infer_interval(times: Floats) -> float | None:
    """Average the most populous group of steps on a validated source clock."""
    if len(times) < 2 or not isfinite(float(times[-1]) - float(times[0])):
        return None
    steps = np.sort(np.diff(times))
    with np.errstate(over="ignore"):
        left = np.searchsorted(steps, steps * (1 - STEP_GROUP_RTOL))
        right = np.searchsorted(steps, steps * (1 + STEP_GROUP_RTOL), side="right")
    counts = right - left
    winners = np.flatnonzero(counts == counts.max())
    first, last = winners[0], winners[-1]
    if left[last] >= right[first]:
        return None  # Equally frequent, separate clocks.
    # Overlapping winners describe the same group. Include each step once.
    group = steps[left[first] : right[last]]
    mean = fsum(group) / len(group)
    precision = _clock_precision(times, group, mean)
    if group[-1] - group[0] > precision or precision > STEP_GROUP_RTOL * mean:
        return mean
    # Only shorten a decimal if the *whole* clock fits it, allowing missing
    # ticks and an unknown offset within one rounding unit.
    elapsed = times - times[0]
    ticks = np.rint(elapsed / mean)
    for candidate in _candidates(mean):
        if (
            candidate > 0
            and abs(mean - candidate) <= precision
            and np.ptp(elapsed - ticks * candidate) <= precision
        ):
            return candidate
    return mean


def matches_grid(elapsed: Floats, interval: float, precision: float) -> bool:
    """Check for one native sample per tick, including a rounded export."""
    if abs(elapsed[-1] / interval - (len(elapsed) - 1)) > STEP_GROUP_RTOL:
        return False
    error = elapsed - np.arange(len(elapsed)) * interval
    if np.max(np.abs(error)) <= sampling_tolerance_s(interval):
        return True
    return bool(precision and np.ptp(error) <= precision)
