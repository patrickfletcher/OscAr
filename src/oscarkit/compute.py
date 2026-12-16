"""Measure peak reversals and edge timing on the original recording clock."""

from __future__ import annotations

from dataclasses import dataclass, field
from itertools import pairwise
from typing import Literal

import numpy as np
from numpy.typing import NDArray

from oscarkit._baseline import BaselineResult
from oscarkit._baseline import fit_trend as fit_trend
from oscarkit._filters import FilterGrid, fixed_lowpass
from oscarkit._rules import PEAK_RULES, RULE_VERSIONS
from oscarkit._spectrum import estimate_spectrum as estimate_spectrum
from oscarkit._support import (
    Footprint,
    Indices,
    contiguous_runs,
    measured_blocks,
    observed_blocks,
)
from oscarkit.model import Observation
from oscarkit.results import Status
from oscarkit.settings import AnalysisSettings

type Floats = NDArray[np.float64]
type Kind = Literal["minimum", "maximum", "up", "down"]

_DEFAULT_SETTINGS = AnalysisSettings()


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
    segment: int = 0
    cycle: int = 0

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
    segment: int = 0


@dataclass(frozen=True, slots=True)
class EdgeTiming:
    """Intervals between adjacent cycles' selected same-direction crossings."""

    landmark: Literal["up", "down"] | None
    n_intervals: int | None
    longest_run: int | None
    period_mean_s: float | None
    status: Status
    cadence_supported: bool | None
    intervals: tuple[TimingInterval, ...] = ()

    @property
    def frequency_hz(self) -> float | None:
        """Return the reciprocal of the measured mean interval."""
        return None if self.period_mean_s is None else 1.0 / self.period_mean_s


@dataclass(frozen=True, slots=True)
class PeakSegment:
    """One processing block, its observed native ranges and measured cycles."""

    sample_slice: tuple[int, int]
    analyzed_duration_s: float | None
    status: Status
    events: tuple[PeakEvent, ...]
    cycles: tuple[PeakCycle, ...]
    timing: EdgeTiming
    observed_slices: tuple[tuple[int, int], ...]
    rejected_cycles: tuple[PeakCycle, ...] = ()
    filter_grid: FilterGrid | None = None


@dataclass(frozen=True, slots=True)
class PeakResult:
    """Combined measurements. The legacy sample_slice identifies the reference."""

    status: Status
    sample_slice: tuple[int, int] | None
    analyzed_duration_s: float | None
    events: tuple[PeakEvent, ...]
    cycles: tuple[PeakCycle, ...]
    timing: EdgeTiming
    segments: tuple[PeakSegment, ...] = ()
    reference_segment: int | None = None
    rule_versions: tuple[str, ...] = PEAK_RULES
    footprints: tuple[Footprint, ...] = ()

    @property
    def n_events(self) -> int | None:
        """Return a measured event count when at least one segment was analyzed."""
        return None if self.analyzed_duration_s is None else len(self.events)

    @property
    def n_cycles(self) -> int | None:
        """Return a measured cycle count when at least one segment was analyzed."""
        return None if self.analyzed_duration_s is None else len(self.cycles)

    @property
    def n_unanalyzed_segments(self) -> int | None:
        """Count selected segments omitted from the available measurements."""
        if self.analyzed_duration_s is None:
            return None
        return sum(seg.analyzed_duration_s is None for seg in self.segments)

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
    def cycle_status(self) -> Status:
        """Return availability for complete-cycle period and height."""
        if self.analyzed_duration_s is None:
            return self.status
        return Status.OK if self.cycles else Status.NO_COMPLETE_CYCLES

    @property
    def span_status(self) -> Status:
        """Return availability for the active span."""
        if self.analyzed_duration_s is None:
            return self.status
        return (
            Status.OK
            if self.half_height_span_fraction is not None
            else Status.NO_CROSSINGS
        )


@dataclass(frozen=True, slots=True)
class ObservationResult:
    """The exact inputs, settings and peak measurements from one calculation."""

    observation: Observation
    settings: AnalysisSettings
    baseline: BaselineResult
    peak: PeakResult
    _filtered: bytes | None = field(default=None, repr=False)

    @property
    def baseline_level(self) -> float | None:
        """Return the original scalar field when one constant was fitted."""
        pieces = self.baseline.pieces
        if len(pieces) == 1 and len(pieces[0].coefficients) == 1:
            return pieces[0].coefficients[0]
        return None

    @property
    def detector_values(self) -> Floats:
        """Return the signal supplied to the detector, in the correction's units."""
        if self._filtered is None:
            return self.baseline.corrected.copy()
        return np.frombuffer(self._filtered, dtype=np.float64).copy()


def _extrema(
    t: Floats, x: Floats, reversal: float, native: Indices, segment: int
) -> list[PeakEvent]:
    events: list[PeakEvent] = []
    low = high = 0
    state: Literal["minimum", "maximum", "unknown"] = "unknown"

    def extremum(kind: Kind, j: int, confirmed: float | None) -> PeakEvent:
        return PeakEvent(
            kind,
            int(native[j]),
            float(t[j]),
            float(x[j]),
            confirmed,
            j == 0 or confirmed is None,
            segment=segment,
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
    native: Indices,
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
        left, right = np.searchsorted(native, [first.sample_index, last.sample_index])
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
                        int(native[index]),
                        when,
                        threshold if interpolate else float(x[index]),
                        float(t[index]),
                        False,
                        segment=peak.segment,
                        cycle=len(cycles),
                    )
                )
        cycles.append(
            PeakCycle(
                first.time_s,
                last.time_s,
                peak.time_s,
                height,
                up,
                down,
                segment=peak.segment,
                cycle=len(cycles),
            )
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
        return EdgeTiming(None, 0, 0, None, Status.NO_CROSSINGS, False)
    rising, falling = np.median(slopes, axis=0)
    edge: Literal["up", "down"] = "up" if rising >= falling else "down"
    intervals = []
    run = longest = 0
    for first, second in pairwise(cycles):
        start, end = (
            (first.up_s, second.up_s) if edge == "up" else (first.down_s, second.down_s)
        )
        if (
            first.segment != second.segment
            or second.cycle != first.cycle + 1
            or first.end_s != second.start_s
            or start is None
            or end is None
            or end <= start
        ):
            run = 0
            continue
        intervals.append(
            TimingInterval(first.cycle, second.cycle, start, end, first.segment)
        )
        run += 1
        longest = max(longest, run)
    periods = [interval.end_s - interval.start_s for interval in intervals]
    return EdgeTiming(
        edge,
        len(periods),
        longest,
        float(np.mean(periods)) if periods else None,
        Status.OK if periods else Status.TOO_FEW_INTERVALS,
        longest >= minimum,
        tuple(intervals),
    )


def _measure_segment(
    t: Floats,
    x: Floats,
    native: Indices,
    segment: int,
    settings: AnalysisSettings,
    footprints: tuple[Footprint, ...],
    filter_grid: FilterGrid | None,
) -> PeakSegment:
    bounds = (int(native[0]), int(native[-1]) + 1)
    observed = tuple((int(run[0]), int(run[-1]) + 1) for run in contiguous_runs(native))
    status = filter_grid.status if filter_grid is not None else Status.OK
    if len(t) < 2:
        status = Status.TOO_FEW_SAMPLES
    if status != Status.OK:
        timing = EdgeTiming(None, None, None, None, status, None)
        return PeakSegment(
            bounds, None, status, (), (), timing, observed, filter_grid=filter_grid
        )
    low, high = np.percentile(x, settings.detector_input.range_percentiles)
    scale = float(high - low)
    events: list[PeakEvent] = []
    cycles: tuple[PeakCycle, ...] = ()
    rejected: tuple[PeakCycle, ...] = ()
    status = Status.BELOW_MINIMUM_RANGE
    if scale > settings.detector_input.minimum_range:
        reversal = max(
            settings.peak.minimum_reversal, settings.peak.reversal_fraction * scale
        )
        events = _extrema(t, x, reversal, native, segment)
        cycles = _cycles(t, x, native, events, settings)
        if footprints:
            rejected = tuple(
                c
                for c in cycles
                if any(c.start_s < f.end_s and c.end_s > f.start_s for f in footprints)
            )
            lost = {c.cycle for c in rejected}
            cycles = tuple(c for c in cycles if c.cycle not in lost)
            events = [event for event in events if event.cycle not in lost]
        events.sort(key=lambda e: e.time_s)
        status = Status.OK if cycles else Status.NO_COMPLETE_CYCLES
    return PeakSegment(
        bounds,
        float(np.sum(np.diff(t)[np.diff(native) == 1])),
        status,
        tuple(events),
        cycles,
        _timing(t, x, cycles, settings.minimum_intervals),
        observed,
        rejected,
        filter_grid,
    )


def analyze(
    observation: Observation, settings: AnalysisSettings = _DEFAULT_SETTINGS
) -> ObservationResult:
    """Measure native peaks on the selected stretches of a window.

    Missing samples split the signal. Explicitly excluded runs can join a
    processing block within the chosen bridge limit. Cycles crossing a repair
    do not count. Equal segment durations select the first.
    """
    time = observation.time_s
    baseline = fit_trend(
        observation,
        settings.resolved_baseline,
        max_gap_intervals=settings.max_gap_intervals,
        bridge_max_s=settings.bridge_max_s,
    )
    values = baseline.corrected
    blocks, footprints = observed_blocks(
        observation, values, settings.max_gap_intervals, settings.bridge_max_s
    )
    cadence = observation.cadence_s
    cutoff = settings.detector_input.lowpass_cutoff_hz
    rules = (
        PEAK_RULES if cutoff is None else (*PEAK_RULES, RULE_VERSIONS["detect.prepare"])
    )
    detector = values if cutoff is None else np.full_like(values, np.nan)
    if not blocks or cadence is None:
        if not blocks:
            status = (
                Status.UPSTREAM_UNAVAILABLE
                if baseline.n_untrended or baseline.n_zero_denominator
                else baseline.status
            )
        else:
            status = (
                Status.TOO_FEW_SAMPLES
                if sum(map(len, blocks)) == 1
                else Status.UNKNOWN_SAMPLING_INTERVAL
            )
        unavailable = PeakResult(
            status,
            None,
            None,
            (),
            (),
            EdgeTiming(None, None, None, None, status, None),
            rule_versions=rules,
            footprints=footprints,
        )
        return ObservationResult(
            observation,
            settings,
            baseline,
            unavailable,
            detector.tobytes() if cutoff is not None else None,
        )
    blocks, reference = measured_blocks(time, blocks, settings.support)
    measured = []
    for i, block in enumerate(blocks):
        t = time[block]
        detail = None
        if cutoff is not None:
            detail, filtered = fixed_lowpass(t, values[block], cadence, cutoff)
            if filtered is not None:
                detector[block] = filtered
        measured.append(
            _measure_segment(
                t,
                detector[block],
                observation.sample_offset + block,
                i,
                settings,
                footprints,
                detail,
            )
        )
    segments = tuple(measured)
    ref = segments[reference]
    events = tuple(event for seg in segments for event in seg.events)
    cycles = tuple(cycle for seg in segments for cycle in seg.cycles)
    durations = [
        seg.analyzed_duration_s
        for seg in segments
        if seg.analyzed_duration_s is not None
    ]
    if not durations:
        status = next(
            (s.status for s in segments if s.status != Status.TOO_FEW_SAMPLES),
            Status.TOO_FEW_SAMPLES,
        )
    elif cycles:
        status = Status.OK
    elif any(seg.status == Status.NO_COMPLETE_CYCLES for seg in segments):
        status = Status.NO_COMPLETE_CYCLES
    else:
        status = Status.BELOW_MINIMUM_RANGE
    timing = ref.timing
    if len(segments) > 1 and durations:
        timing = _timing(time, detector, cycles, settings.minimum_intervals)
    peak = PeakResult(
        status,
        ref.sample_slice,
        sum(durations) if durations else None,
        events,
        cycles,
        timing,
        segments,
        reference,
        rule_versions=rules,
        footprints=footprints,
    )
    return ObservationResult(
        observation,
        settings,
        baseline,
        peak,
        detector.tobytes() if cutoff is not None else None,
    )
