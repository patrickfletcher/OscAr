"""Describe the selected native runs and excluded samples for a trace."""

from dataclasses import dataclass, replace
from itertools import pairwise
from typing import Literal

import numpy as np

from oscarkit import Draft
from oscarkit.results import ObservationResult

from .preferences import time_text


@dataclass(frozen=True, slots=True)
class TraceInterval:
    """A source-clock interval in the segment display, never a signal value."""

    kind: Literal["window", "run", "break", "excluded", "bridge"]
    start_s: float
    end_s: float
    tip: str


@dataclass(frozen=True, slots=True)
class ExcludedSample:
    """A finite value that remains visible only on the raw trace."""

    time_s: float
    value: float
    tip: str


@dataclass(frozen=True, slots=True)
class SegmentGuide:
    """Share one readout's annotations between the two layouts."""

    intervals: tuple[TraceInterval, ...] = ()
    samples: tuple[ExcludedSample, ...] = ()
    interrupted: bool = False


def segment_guide(
    draft: Draft, results: list[ObservationResult], unit: str, gap_s: float
) -> SegmentGuide:
    """Describe returned support without inferring segments from visible gaps."""
    intervals: list[TraceInterval] = []
    points: list[ExcludedSample] = []
    interrupted = False

    def interval(start: float, end: float) -> str:
        return f"{time_text(start, unit)} to {time_text(end, unit)}"

    # The result records the union of masks. Ask the same full-clock library
    # rule which reasons apply, even when a window starts after a gap.
    reasons = []
    if any(result.support.n_excluded for result in results):
        key = results[0].observation.key
        for rule in draft.current.sample_exclusions:
            if rule.readout == key.readout and rule.roi_id in (None, key.roi_id):
                entry = replace(draft.current, sample_exclusions=(rule,))
                reasons.append(
                    (rule.reason, entry.sample_mask(key.readout, key.roi_id))
                )

    def reasons_for(start: int, stop: int) -> str:
        return "\n".join(
            dict.fromkeys(reason for reason, mask in reasons if mask[start:stop].any())
        )

    for result in results:
        obs, support = result.observation, result.support
        key = obs.key
        t, values, offset = obs.time_s, obs.values, obs.sample_offset
        # Also explain a skipped acquisition that the analysis kept in one run.
        if (
            support.n_segments != 1
            or support.n_selected != len(t)
            or np.any(np.diff(t) > gap_s)
        ):
            interrupted = True
        name = f"{key.readout} · ROI {key.roi_id} · Window {key.window_id}"
        if not support.segments:
            selection = "No selected segments"
        elif support.n_segments == 1:
            selection = "1 segment selected"
        else:
            selection = (
                f"{len(support.segments)} of {support.n_segments} segments selected"
            )
        intervals.append(
            TraceInterval(
                "window",
                float(t[0]),
                float(t[-1]),
                f"{name}\nOutside selected segments · {selection}",
            )
        )
        bridges = {}
        for i, segment in enumerate(support.segments):
            if i:
                left = support.segments[i - 1].end_s
                right = segment.start_s
                intervals.append(
                    TraceInterval(
                        "break",
                        left,
                        right,
                        f"{name}\nSegment break · {interval(left, right)}",
                    )
                )
            reference = " · reference" if i == support.reference_segment else ""
            duration = segment.end_s - segment.start_s
            observed = time_text(segment.observed_duration_s, unit)
            timing = f"{observed} observed"
            if len(segment.runs) > 1:
                bridged = time_text(duration - segment.observed_duration_s, unit)
                timing = (
                    f"{time_text(duration, unit)} total - {bridged} bridged"
                    f" = {observed} observed"
                )
            tip = (
                f"{name}\nSegment {i}{reference} · "
                f"{interval(segment.start_s, segment.end_s)}\n"
                f"{timing}\n{selection}"
            )
            for start, stop in segment.runs:
                intervals.append(
                    TraceInterval(
                        "run",
                        float(t[start - offset]),
                        float(t[stop - 1 - offset]),
                        tip,
                    )
                )
            # A bridgeable span outside the selected segments joins no selected runs.
            for (_, stop), (start, _) in pairwise(segment.runs):
                bridges[stop, start - 1] = f"Segment {i} · {timing}"

        for span in support.excluded_spans:
            first, last = span.first_excluded, span.last_excluded
            joined = bridges.get((first, last))
            label = "Bridge" if joined else "Excluded span"
            count = last - first + 1
            what = "sample" if count == 1 else "samples"
            excluded = (
                interval(t[first - offset], t[last - offset])
                if count > 1
                else time_text(t[first - offset], unit)
            )
            tip = (
                f"{name}\n{label} · {interval(span.start_s, span.end_s)}"
                f"\n{count} excluded {what} · {excluded}"
            )
            if joined:
                tip += f"\n{joined}"
            elif span.bridgeable:
                tip += "\nOutside the selected segments."
            intervals.append(
                TraceInterval(
                    "bridge" if joined else "excluded",
                    span.start_s,
                    span.end_s,
                    tip + "\n" + reasons_for(first, last + 1),
                )
            )
            for j in range(first - offset, last + 1 - offset):
                if np.isfinite(values[j]):
                    native = offset + j
                    points.append(
                        ExcludedSample(
                            float(t[j]),
                            float(values[j]),
                            f"Sample {native} · {time_text(t[j], unit)} · "
                            f"{values[j]:.6g} {obs.unit}\n{name}\n"
                            f"Excluded · {reasons_for(native, native + 1)}",
                        )
                    )
    return SegmentGuide(tuple(intervals), tuple(points), interrupted)
