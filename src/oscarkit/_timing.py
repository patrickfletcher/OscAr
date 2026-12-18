"""Time adjacent cycles using the steeper of their two crossings."""

from itertools import pairwise

import numpy as np
from numpy.typing import NDArray

from oscarkit._support import ExcludedSpan
from oscarkit.results import (
    Crossing,
    DetectorCycle,
    EdgeTiming,
    IntervalStatistics,
    Status,
    TimingInterval,
)


def interval_statistics(
    values: list[float], empty: Status, too_few: Status
) -> IntervalStatistics:
    """Compute a sample SD only when two durations contribute."""
    n = len(values)
    mean = float(np.mean(values)) if n else None
    sd = float(np.std(values, ddof=1)) if n > 1 else None
    return IntervalStatistics(
        status=Status.OK if n else empty,
        spread_status=Status.OK if n > 1 else too_few,
        n=n,
        mean_s=mean,
        sd_s=sd,
        cv=sd / mean if sd is not None and mean else None,
    )


def edge_timing(
    time: NDArray[np.float64],
    values: NDArray[np.float64],
    cycles: tuple[DetectorCycle, ...],
    minimum: int,
    spans: tuple[ExcludedSpan, ...],
) -> EdgeTiming:
    """Measure supported intervals and record what separates other cycle pairs."""
    slopes = []
    for cycle in cycles:
        if cycle.up_s is None or cycle.down_s is None:
            continue
        indices = np.searchsorted(time, [cycle.up_s, cycle.down_s], side="left")
        if np.any(indices == 0) or np.any(indices >= len(time)):
            continue
        pair = np.abs(
            (values[indices] - values[indices - 1])
            / (time[indices] - time[indices - 1])
        )
        if np.all(pair > 0):
            slopes.append(pair)
    rising = _landmark_intervals(cycles, "up", spans)
    falling = _landmark_intervals(cycles, "down", spans)
    if not slopes:
        return EdgeTiming(
            status=Status.NO_CROSSINGS,
            n_intervals=0,
            longest_run=0,
            enough_adjacent_intervals=False,
            up_to_up=rising[0],
            down_to_down=falling[0],
            n_slope_cycles=0,
        )
    up_slope, down_slope = np.median(slopes, axis=0)
    crossing: Crossing = "up" if up_slope >= down_slope else "down"
    stats, longest, intervals = rising if crossing == "up" else falling
    return EdgeTiming(
        status=stats.status,
        crossing=crossing,
        n_intervals=stats.n,
        longest_run=longest,
        crossing_to_crossing_mean_s=stats.mean_s,
        crossing_to_crossing_sd_s=stats.sd_s,
        crossing_to_crossing_cv=stats.cv,
        enough_adjacent_intervals=longest >= minimum,
        intervals=intervals,
        n_slope_cycles=len(slopes),
        median_up_slope=float(up_slope),
        median_down_slope=float(down_slope),
        up_to_up=rising[0],
        down_to_down=falling[0],
    )


def _landmark_intervals(
    cycles: tuple[DetectorCycle, ...],
    crossing: Crossing,
    spans: tuple[ExcludedSpan, ...],
) -> tuple[IntervalStatistics, int, tuple[TimingInterval, ...]]:
    intervals = []
    durations = []
    run = longest = 0
    for first, second in pairwise(cycles):
        start, end = (
            (first.up_s, second.up_s)
            if crossing == "up"
            else (first.down_s, second.down_s)
        )
        if any(span.overlaps(first.end_s, second.start_s) for span in spans):
            status = Status.CROSSES_EXCLUSION
        elif (
            first.segment != second.segment
            or first.end_s != second.start_s
            or second.cycle != first.cycle + 1
        ):
            status = Status.SEPARATE_CYCLE_RUNS
        elif start is None or end is None or end <= start:
            status = Status.NO_CROSSINGS
        else:
            status = Status.OK
            durations.append(end - start)
        run = run + 1 if status == Status.OK else 0
        longest = max(longest, run)
        intervals.append(
            TimingInterval(
                detector=first.detector,
                crossing=crossing,
                segment=first.segment,
                first_cycle=first.cycle,
                first_peak_s=first.peak_s,
                second_peak_s=second.peak_s,
                second_cycle=second.cycle,
                start_s=start,
                end_s=end,
                status=status,
            )
        )
    return (
        interval_statistics(
            durations, Status.TOO_FEW_INTERVALS, Status.TOO_FEW_INTERVALS
        ),
        longest,
        tuple(intervals),
    )
