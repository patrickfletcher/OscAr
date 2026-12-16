"""Time adjacent cycles using the steeper of their two crossings."""

from itertools import pairwise

import numpy as np
from numpy.typing import NDArray

from oscarkit._support import ExcludedSpan
from oscarkit.results import Crossing, DetectorCycle, EdgeTiming, Status, TimingInterval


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
    if not slopes:
        return EdgeTiming(
            status=Status.NO_CROSSINGS,
            n_intervals=0,
            longest_run=0,
            period_supported=False,
        )
    rising, falling = np.median(slopes, axis=0)
    crossing: Crossing = "up" if rising >= falling else "down"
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
                second_cycle=second.cycle,
                start_s=start,
                end_s=end,
                status=status,
            )
        )
    return EdgeTiming(
        crossing=crossing,
        n_intervals=len(durations),
        longest_run=longest,
        crossing_to_crossing_mean_s=float(np.mean(durations)) if durations else None,
        status=Status.OK if durations else Status.TOO_FEW_INTERVALS,
        period_supported=longest >= minimum,
        intervals=tuple(intervals),
    )
