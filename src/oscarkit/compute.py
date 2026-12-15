"""Measure unsmoothed peak reversals on original recording samples."""

from __future__ import annotations

from dataclasses import dataclass
from itertools import pairwise
from typing import Literal

import numpy as np
from numpy.typing import NDArray

from oscarkit.model import Observation
from oscarkit.settings import AnalysisSettings

type Floats = NDArray[np.float64]
type Kind = Literal["minimum", "maximum", "up", "down"]


@dataclass(frozen=True, slots=True)
class PeakEvent:
    """An extremum or crossing with its original zero-based recording index."""

    kind: Kind
    sample_index: int
    time_s: float
    value: float
    confirmed_s: float | None
    censored: bool
    segment: int = 0
    cycle: int | None = None


@dataclass(frozen=True, slots=True)
class PeakCycle:
    """A complete trough-to-trough cycle with an optional local active span."""

    start_s: float
    end_s: float
    peak_s: float
    height: float
    up_s: float | None
    down_s: float | None

    @property
    def period_s(self) -> float:
        """Return the trough-to-trough duration in seconds."""
        return self.end_s - self.start_s

    @property
    def span_fraction(self) -> float | None:
        """Return the fraction of this cycle between its level crossings."""
        if self.down_s is None or self.up_s is None:
            return None
        return (self.down_s - self.up_s) / self.period_s


@dataclass(frozen=True, slots=True)
class TimingInterval:
    """Two same-direction landmarks from adjacent complete cycles."""

    first_cycle: int
    second_cycle: int
    start_s: float
    end_s: float


@dataclass(frozen=True, slots=True)
class EdgeTiming:
    """Intervals between adjacent cycles' selected same-direction crossings."""

    landmark: Literal["up", "down"] | None
    n_intervals: int | None
    longest_run: int | None
    period_mean_s: float | None
    status: str
    cadence_supported: bool | None
    intervals: tuple[TimingInterval, ...] = ()

    @property
    def frequency_hz(self) -> float | None:
        """Return the reciprocal of the measured mean interval."""
        return None if self.period_mean_s is None else 1.0 / self.period_mean_s


@dataclass(frozen=True, slots=True)
class PeakResult:
    """Events, complete cycles and their measurement availability."""

    status: str
    sample_slice: tuple[int, int] | None
    analyzed_duration_s: float | None
    events: tuple[PeakEvent, ...]
    cycles: tuple[PeakCycle, ...]
    timing: EdgeTiming

    @property
    def n_events(self) -> int | None:
        """Return a measured event count when at least one segment was analyzed."""
        return None if self.analyzed_duration_s is None else len(self.events)

    @property
    def n_cycles(self) -> int | None:
        """Return a measured cycle count when at least one segment was analyzed."""
        return None if self.analyzed_duration_s is None else len(self.cycles)

    @property
    def height_mean(self) -> float | None:
        """Return mean peak height above the average of both bounding troughs."""
        return float(np.mean([c.height for c in self.cycles])) if self.cycles else None

    @property
    def cycle_period_mean_s(self) -> float | None:
        """Return mean complete trough-to-trough period in seconds."""
        return (
            float(np.mean([c.period_s for c in self.cycles])) if self.cycles else None
        )

    @property
    def half_height_span_fraction(self) -> float | None:
        """Return mean local span fraction at the configured active level."""
        values = [v for c in self.cycles if (v := c.span_fraction) is not None]
        return float(np.mean(values)) if values else None

    @property
    def cycle_status(self) -> str:
        """Return availability for complete-cycle period and height."""
        if self.analyzed_duration_s is None:
            return self.status
        return "ok" if self.cycles else "no_complete_cycles"

    @property
    def span_status(self) -> str:
        """Return availability for the active span."""
        if self.analyzed_duration_s is None:
            return self.status
        return "ok" if self.half_height_span_fraction is not None else "no_crossings"


@dataclass(frozen=True, slots=True)
class ObservationResult:
    """The exact inputs, settings and peak measurements from one calculation."""

    observation: Observation
    settings: AnalysisSettings
    baseline_level: float | None
    peak: PeakResult

    @property
    def detector_values(self) -> Floats:
        """Return the signal on which the events were measured."""
        result = self.observation.values.copy()
        if self.baseline_level is not None:
            result -= self.baseline_level
        result[self.observation.excluded] = np.nan
        return result


def _extrema(t: Floats, x: Floats, reversal: float, offset: int) -> list[PeakEvent]:
    events: list[PeakEvent] = []
    low = high = 0
    state: Literal["minimum", "maximum", "unknown"] = "unknown"

    def extremum(kind: Kind, j: int, confirmed: float | None) -> PeakEvent:
        return PeakEvent(
            kind,
            offset + j,
            float(t[j]),
            float(x[j]),
            confirmed,
            j == 0 or confirmed is None,
        )

    for i in range(1, len(t)):
        if x[i] < x[low]:
            low = i
        if x[i] > x[high]:
            high = i
        if state != "maximum" and x[i] > x[low] + reversal:
            events.append(extremum("minimum", low, float(t[i])))
            state, high = "maximum", i
        elif state != "minimum" and x[i] < x[high] - reversal:
            events.append(extremum("maximum", high, float(t[i])))
            state, low = "minimum", i
    if state != "unknown":
        events.append(extremum(state, high if state == "maximum" else low, None))
    return events


def _crossing(
    t: Floats, x: Floats, right: int, level: float, interpolate: bool
) -> float:
    if not interpolate:
        return float(t[right])
    left = right - 1
    fraction = np.clip((level - x[left]) / (x[right] - x[left]), 0.0, 1.0)
    return float(t[left] + fraction * (t[right] - t[left]))


def _cycles(
    t: Floats,
    x: Floats,
    offset: int,
    events: list[PeakEvent],
    settings: AnalysisSettings,
) -> tuple[PeakCycle, ...]:
    confirmed = [e for e in events if not e.censored]
    cycles: list[PeakCycle] = []
    for i in range(1, len(confirmed) - 1):
        first, peak, last = confirmed[i - 1 : i + 2]
        if (first.kind, peak.kind, last.kind) != ("minimum", "maximum", "minimum"):
            continue
        low = (first.value + last.value) * 0.5
        height = peak.value - low
        threshold = low + settings.peak.active_level * height
        left, right = first.sample_index - offset, last.sample_index - offset
        above = np.flatnonzero(x[left : right + 1] >= threshold) + left
        up = down = None
        if len(above) and above[0] > left and above[-1] < right:
            up_index, down_index = int(above[0]), int(above[-1]) + 1
            interpolate = settings.detector_input.interpolate_crossings
            up = _crossing(t, x, up_index, threshold, interpolate)
            down = _crossing(t, x, down_index, threshold, interpolate)
            points: tuple[tuple[Kind, int, float], ...] = (
                ("up", up_index, up),
                ("down", down_index, down),
            )
            for kind, index, when in points:
                events.append(
                    PeakEvent(
                        kind,
                        offset + index,
                        when,
                        threshold if interpolate else float(x[index]),
                        float(t[index]),
                        False,
                        cycle=len(cycles),
                    )
                )
        cycles.append(
            PeakCycle(first.time_s, last.time_s, peak.time_s, height, up, down)
        )
    return tuple(cycles)


def _timing(
    t: Floats, x: Floats, cycles: tuple[PeakCycle, ...], minimum: int
) -> EdgeTiming:
    slopes = []
    for c in cycles:
        if c.up_s is None or c.down_s is None:
            continue
        indices = np.searchsorted(t, [c.up_s, c.down_s], side="left")
        if np.any(indices == 0) or np.any(indices >= len(t)):
            continue
        pair = np.abs((x[indices] - x[indices - 1]) / (t[indices] - t[indices - 1]))
        if np.all(pair > 0):
            slopes.append(pair)
    if not slopes:
        return EdgeTiming(None, 0, 0, None, "no_crossings", False)
    rising, falling = np.median(slopes, axis=0)
    edge: Literal["up", "down"] = "up" if rising >= falling else "down"
    intervals = []
    run = longest = 0
    for i, (first, second) in enumerate(pairwise(cycles)):
        start, end = (
            (first.up_s, second.up_s) if edge == "up" else (first.down_s, second.down_s)
        )
        if (
            first.end_s != second.start_s
            or start is None
            or end is None
            or end <= start
        ):
            run = 0
            continue
        intervals.append(TimingInterval(i, i + 1, start, end))
        run += 1
        longest = max(longest, run)
    periods = [interval.end_s - interval.start_s for interval in intervals]
    return EdgeTiming(
        edge,
        len(periods),
        longest,
        float(np.mean(periods)) if periods else None,
        "ok" if periods else "too_few_intervals",
        longest >= minimum,
        tuple(intervals),
    )


def analyze(observation: Observation, settings: AnalysisSettings) -> ObservationResult:
    """Measure native peak events on the longest observed segment of a window.

    Missing and excluded samples split the signal. The full recording supplies
    the cadence used to identify gaps. Equal segment durations select the first.
    """
    time = observation.time_s
    values = observation.values.copy()
    values[observation.excluded] = np.nan
    finite = np.flatnonzero(np.isfinite(values))
    baseline = None
    if settings.baseline == "constant_subtract" and finite.size:
        baseline = float(np.mean(values[finite]))
        values -= baseline
    cadence = observation.cadence_s
    if not finite.size or cadence is None:
        if observation.exclusion_reason is not None:
            status = "excluded"
        elif not finite.size:
            status = (
                "all_excluded"
                if values.size and observation.excluded.all()
                else "no_samples"
            )
        else:
            status = (
                "too_few_samples" if finite.size == 1 else "unknown_sampling_interval"
            )
        unavailable = PeakResult(
            status, None, None, (), (), EdgeTiming(None, None, None, None, status, None)
        )
        return ObservationResult(observation, settings, baseline, unavailable)
    tolerance_s = max(6e-8, cadence * 1e-6)
    breaks = (np.diff(finite) > 1) | (
        np.diff(time[finite]) > cadence * settings.max_gap_intervals + tolerance_s
    )
    segments = np.split(finite, np.flatnonzero(breaks) + 1)
    segment = max(segments, key=lambda s: time[s[-1]] - time[s[0]])
    first, stop = int(segment[0]), int(segment[-1]) + 1
    offset = observation.sample_offset + first
    native = (offset, observation.sample_offset + stop)
    if len(segment) < 2:
        status = "too_few_samples"
        unavailable = PeakResult(
            status,
            native,
            None,
            (),
            (),
            EdgeTiming(None, None, None, None, status, None),
        )
        return ObservationResult(observation, settings, baseline, unavailable)
    t, x = time[first:stop], values[first:stop]
    low, high = np.percentile(x, settings.detector_input.range_percentiles)
    scale = float(high - low)
    events: list[PeakEvent] = []
    cycles: tuple[PeakCycle, ...] = ()
    status = "below_minimum_range"
    if scale > settings.detector_input.minimum_range:
        reversal = max(
            settings.peak.minimum_reversal, settings.peak.reversal_fraction * scale
        )
        events = _extrema(t, x, reversal, offset)
        cycles = _cycles(t, x, offset, events, settings)
        events.sort(key=lambda e: e.time_s)
        status = "ok" if cycles else "no_complete_cycles"
    peak = PeakResult(
        status,
        native,
        float(t[-1] - t[0]),
        tuple(events),
        cycles,
        _timing(t, x, cycles, settings.minimum_intervals),
    )
    return ObservationResult(observation, settings, baseline, peak)
