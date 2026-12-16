"""Native sample membership for trend fits and measurements across interruptions."""

from dataclasses import dataclass, replace

import numpy as np
from numpy.typing import NDArray

from oscarkit._rules import GAP_ATOL_S, sampling_tolerance_s
from oscarkit.model import Observation
from oscarkit.results import StateInterval
from oscarkit.settings import SupportSettings

type Indices = NDArray[np.intp]


@dataclass(frozen=True, slots=True, kw_only=True)
class ExcludedSpan:
    """An excluded run and its neighboring times on the original recording."""

    first_excluded: int
    last_excluded: int
    start_s: float
    end_s: float
    bridgeable: bool

    def overlaps(self, start_s: float, end_s: float) -> bool:
        """Test for overlap with the interior of a cycle or state."""
        return start_s < self.end_s and end_s > self.start_s


def clip_states(
    states: tuple[StateInterval, ...], spans: tuple[ExcludedSpan, ...]
) -> tuple[StateInterval, ...]:
    """Retain observed pieces of plateau states and censor each new boundary."""
    for span in spans:
        pieces = []
        for state in states:
            if not span.overlaps(state.start_s, state.end_s):
                pieces.append(state)
                continue
            if state.start_s < span.start_s:
                pieces.append(replace(state, end_s=span.start_s, right_censored=True))
            if state.end_s > span.end_s:
                pieces.append(replace(state, start_s=span.end_s, left_censored=True))
        states = tuple(pieces)
    return states


def contiguous_runs(indices: Indices) -> list[Indices]:
    """Group consecutive native indices, in acquisition order."""
    if not indices.size:
        return []
    return np.split(indices, np.flatnonzero(np.diff(indices) > 1) + 1)


def measured_blocks(
    time: NDArray[np.float64], blocks: list[Indices], support: SupportSettings
) -> tuple[list[Indices], int]:
    """Select measured blocks and the reference index in the returned list."""
    reference = max(
        range(len(blocks)), key=lambda i: time[blocks[i][-1]] - time[blocks[i][0]]
    )
    if support.policy == "longest_segment":
        return [blocks[reference]], 0
    return blocks, reference


def observed_blocks(
    observation: Observation,
    values: NDArray[np.float64],
    max_gap_intervals: float,
    bridge_max_s: float,
) -> tuple[list[Indices], tuple[ExcludedSpan, ...]]:
    """Return local retained indices per processing block and source-index footprints.

    An explicitly excluded run may join its two neighbors for processing.
    A missing observation or an excessive acquisition step ends a block.
    """
    time = observation.time_s
    cadence = observation.cadence_s
    retained = ~observation.excluded & np.isfinite(values)
    finite = np.flatnonzero(retained)
    joined = np.zeros(len(time), dtype=bool)
    spans = []
    for run in contiguous_runs(np.flatnonzero(observation.excluded)):
        first, last = int(run[0]), int(run[-1])
        left, right = max(0, first - 1), min(len(time) - 1, last + 1)
        bridgeable = bool(
            bridge_max_s > 0
            and cadence is not None
            and retained[left]
            and retained[right]
            and time[right] - time[left] <= bridge_max_s + GAP_ATOL_S
            and np.all(
                np.diff(time[left : right + 1])
                <= cadence * max_gap_intervals + GAP_ATOL_S
            )
        )
        joined[right] = bridgeable
        spans.append(
            ExcludedSpan(
                first_excluded=observation.sample_offset + first,
                last_excluded=observation.sample_offset + last,
                start_s=float(time[left]),
                end_s=float(time[right]),
                bridgeable=bridgeable,
            )
        )
    if not finite.size:
        return [], tuple(spans)
    breaks = np.diff(finite) > 1
    if cadence is not None:
        limit = cadence * max_gap_intervals + sampling_tolerance_s(cadence)
        breaks |= np.diff(time[finite]) > limit
    breaks &= ~joined[finite[1:]]
    return np.split(finite, np.flatnonzero(breaks) + 1), tuple(spans)
