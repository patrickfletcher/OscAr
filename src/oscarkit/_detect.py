"""Prepare native detector input and measure peak and plateau records."""

from dataclasses import dataclass, field, replace
from itertools import pairwise

import numpy as np
from numpy.typing import NDArray

from oscarkit._analysis_support import AnalysisSupport, find_support
from oscarkit._baseline import BaselineResult
from oscarkit._filters import fixed_lowpass
from oscarkit._rules import RULE_VERSIONS
from oscarkit._spectrum import SpectrumResult, estimate_spectrum
from oscarkit._summaries import summarize_detector
from oscarkit._support import (
    ExcludedSpan,
    Indices,
    clip_states,
)
from oscarkit._timing import edge_timing
from oscarkit.model import Observation
from oscarkit.results import (
    Crossing,
    Detector,
    DetectorCycle,
    DetectorEvent,
    DetectorResult,
    DetectorSegment,
    EdgeTiming,
    EventKind,
    PreparedSegment,
    State,
    StateInterval,
    Status,
)
from oscarkit.settings import (
    AnalysisSettings,
    DetectorInputSettings,
    PeakSettings,
    PlateauSettings,
)

type Floats = NDArray[np.float64]


@dataclass(frozen=True, slots=True, kw_only=True)
class PreparedDetectorInput:
    """Corrected and optionally filtered samples on the observation's native clock."""

    support: AnalysisSupport
    spectrum: SpectrumResult
    segments: tuple[PreparedSegment, ...]
    status: Status
    _values: bytes = field(repr=False)

    @property
    def observation(self) -> Observation:
        return self.support.observation

    @property
    def settings(self) -> AnalysisSettings:
        return self.support.settings

    @property
    def baseline(self) -> BaselineResult:
        return self.support.baseline

    @property
    def reference_segment(self) -> int | None:
        return self.support.reference_segment

    @property
    def excluded_spans(self) -> tuple[ExcludedSpan, ...]:
        return self.support.excluded_spans

    @property
    def values(self) -> Floats:
        """Return read-only detector input, with NaN outside prepared support."""
        return np.frombuffer(self._values, dtype=np.float64)


def prepare_detector_input(
    observation: Observation | AnalysisSupport, settings: AnalysisSettings | None = None
) -> PreparedDetectorInput:
    """Prepare the selected samples once for both detectors and threshold changes."""
    if isinstance(observation, AnalysisSupport):
        support = observation
        if settings is not None and settings != support.settings:
            raise ValueError("Use the settings attached to the selected support.")
    else:
        support = find_support(observation, settings or AnalysisSettings())
    spectrum = estimate_spectrum(support)
    obs = support.observation
    spec = support.settings.detector_input
    interval = obs.cadence_s
    corrected = support.baseline.corrected
    prepared = []
    values = np.full_like(corrected, np.nan)
    for i, selected in enumerate(support.segments):
        block = selected.indices(obs.sample_offset)
        t, x = obs.time_s[block], corrected[block]
        grid = None
        cutoff = spec.lowpass_cutoff_hz
        guide_status = Status.NOT_REQUESTED
        spectral = (
            spectrum
            if i == support.reference_segment
            else estimate_spectrum(support, segment=i)
        )
        peak = spectral.adaptive
        search_range = (
            (peak.low_hz, peak.high_hz)
            if peak.low_hz is not None
            and peak.high_hz is not None
            and peak.low_hz < peak.high_hz
            else None
        )
        if spec.spectrum_guided:
            guide_status = peak.status
            frequency = peak.frequency_hz
            if frequency is not None and interval is not None:
                cutoff = min(
                    spec.guide_multiplier * frequency,
                    spec.guide_nyquist_fraction * 0.5 / interval,
                )
        status = Status.OK
        if interval is None:
            status = (
                Status.TOO_FEW_SAMPLES
                if len(t) < 2
                else Status.UNKNOWN_SAMPLING_INTERVAL
            )
        elif cutoff is not None:
            grid, filtered = fixed_lowpass(t, x, interval, cutoff)
            status = grid.status
            if filtered is not None:
                values[block] = filtered
        elif len(t) < 2:
            status = Status.TOO_FEW_SAMPLES
        else:
            values[block] = x
        prepared.append(
            PreparedSegment(
                segment=i,
                start=selected.runs[0][0],
                stop=selected.runs[-1][1],
                start_s=selected.start_s,
                end_s=selected.end_s,
                runs=selected.runs,
                analyzed_duration_s=selected.observed_duration_s
                if status == Status.OK
                else None,
                status=status,
                filter_grid=grid,
                cutoff_hz=cutoff,
                guide_status=guide_status,
                search_range_hz=search_range,
            )
        )
    status = support.status
    if prepared and not any(s.status == Status.OK for s in prepared):
        status = next(
            (s.status for s in prepared if s.status != Status.TOO_FEW_SAMPLES),
            Status.TOO_FEW_SAMPLES,
        )
    return PreparedDetectorInput(
        support=support,
        spectrum=spectrum,
        segments=tuple(prepared),
        status=status,
        _values=values.tobytes(),
    )


def _crossing_event(
    detector: Detector,
    segment: int,
    kind: Crossing,
    index: int,
    level: float,
    t: Floats,
    x: Floats,
    native: Indices,
    interpolate: bool,
    *,
    censored: bool = False,
    cycle: int | None = None,
) -> DetectorEvent:
    when, value = float(t[index]), float(x[index])
    if interpolate:
        left = index - 1
        fraction = np.clip((level - x[left]) / (x[index] - x[left]), 0.0, 1.0)
        when = float(t[left] + fraction * (t[index] - t[left]))
        value = level
    return DetectorEvent(
        detector=detector,
        segment=segment,
        kind=kind,
        sample=int(native[index]),
        time_s=when,
        value=value,
        threshold=level,
        confirmed_s=float(t[index]),
        censored=censored,
        cycle=cycle,
    )


def _peak_segment(
    segment: DetectorSegment,
    t: Floats,
    x: Floats,
    native: Indices,
    spec: PeakSettings,
    shared: DetectorInputSettings,
    lower: float,
    upper: float,
) -> DetectorSegment:
    scale = upper - lower
    reversal = max(spec.minimum_reversal, spec.reversal_fraction * scale)
    segment = replace(segment, lower=lower, upper=upper, reversal_threshold=reversal)
    if scale <= shared.minimum_range:
        return replace(segment, status=Status.BELOW_MINIMUM_RANGE)

    events = []
    low = high = 0
    seeking: EventKind | None = None

    def extremum(
        kind: EventKind, index: int, confirmation: float | None
    ) -> DetectorEvent:
        return DetectorEvent(
            detector="peak",
            segment=segment.segment,
            kind=kind,
            sample=int(native[index]),
            time_s=float(t[index]),
            value=float(x[index]),
            confirmed_s=confirmation,
            censored=index == 0 or confirmation is None,
        )

    for i in range(1, len(t)):
        if x[i] < x[low]:
            low = i
        if x[i] > x[high]:
            high = i
        if seeking != "maximum" and x[i] > x[low] + reversal:
            events.append(extremum("minimum", low, float(t[i])))
            seeking, high = "maximum", i
        elif seeking != "minimum" and x[i] < x[high] - reversal:
            events.append(extremum("maximum", high, float(t[i])))
            seeking, low = "minimum", i
    if seeking is not None:
        events.append(extremum(seeking, high if seeking == "maximum" else low, None))

    confirmed = [e for e in events if not e.censored]
    cycles: list[DetectorCycle] = []
    for first, peak, last in zip(confirmed, confirmed[1:], confirmed[2:], strict=False):
        if (first.kind, peak.kind, last.kind) != ("minimum", "maximum", "minimum"):
            continue
        left, right = np.searchsorted(native, [first.sample, last.sample])
        trough = (first.value + last.value) * 0.5
        amplitude = peak.value - trough
        level = trough + spec.span_level * amplitude
        above = np.flatnonzero(x[left : right + 1] >= level) + left
        up = down = None
        if len(above) and above[0] > left and above[-1] < right:
            rising = _crossing_event(
                "peak",
                segment.segment,
                "up",
                int(above[0]),
                level,
                t,
                x,
                native,
                shared.interpolate_crossings,
                cycle=len(cycles),
            )
            falling = _crossing_event(
                "peak",
                segment.segment,
                "down",
                int(above[-1]) + 1,
                level,
                t,
                x,
                native,
                shared.interpolate_crossings,
                cycle=len(cycles),
            )
            up, down = rising.time_s, falling.time_s
            events.extend((rising, falling))
        slopes = np.diff(x[left : right + 1]) / np.diff(t[left : right + 1])
        cycles.append(
            DetectorCycle(
                detector="peak",
                segment=segment.segment,
                cycle=len(cycles),
                start_s=first.time_s,
                end_s=last.time_s,
                peak_s=peak.time_s,
                peak_value=peak.value,
                trough_level=trough,
                amplitude=amplitude,
                up_s=up,
                down_s=down,
                max_slope=float(slopes.max()),
                min_slope=float(slopes.min()),
                status=Status.OK if up is not None else Status.NO_CROSSINGS,
                down_to_up_status=Status.TOO_FEW_INTERVALS
                if down is not None
                else Status.NO_CROSSINGS,
            )
        )
    return replace(
        segment,
        events=tuple(sorted(events, key=lambda e: e.time_s)),
        cycles=tuple(cycles),
    )


def _plateau_cycles(
    events: list[DetectorEvent],
    t: Floats,
    x: Floats,
    native: Indices,
) -> tuple[tuple[DetectorCycle, ...], tuple[DetectorEvent, ...]]:
    ups = [e for e in events if e.kind == "up" and not e.censored]
    downs = np.array([e.time_s for e in events if e.kind == "down" and not e.censored])
    cycles: list[DetectorCycle] = []
    extrema = []
    for first, last in pairwise(ups):
        start, end = first.time_s, last.time_s
        left = int(np.searchsorted(downs, start))
        right = int(np.searchsorted(downs, end, side="right"))
        if right - left != 1 or end <= start:
            continue
        down = float(downs[left])
        inside = slice(np.searchsorted(t, start, side="right"), np.searchsorted(t, end))
        times = np.r_[start, t[inside], end]
        edges = np.interp([start, end], t, x)
        values = np.r_[edges[0], x[inside], edges[1]]
        slopes = np.diff(values) / np.diff(times)
        maximum, minimum = int(np.argmax(values)), int(np.argmin(values))
        peak, trough = float(values[maximum]), float(values[minimum])
        cycle = DetectorCycle(
            detector="plateau",
            segment=first.segment,
            cycle=len(cycles),
            start_s=start,
            end_s=end,
            peak_s=float(times[maximum]),
            peak_value=peak,
            trough_level=trough,
            amplitude=peak - trough,
            up_s=start,
            down_s=down,
            down_to_up_s=end - down,
            down_to_up_status=Status.OK,
            max_slope=float(slopes.max()),
            min_slope=float(slopes.min()),
        )
        cycles.append(cycle)
        points: tuple[tuple[EventKind, int], ...] = (
            ("maximum", maximum),
            ("minimum", minimum),
        )
        for kind, index in points:
            when = float(times[index])
            extrema.append(
                DetectorEvent(
                    detector="plateau",
                    segment=first.segment,
                    cycle=cycle.cycle,
                    kind=kind,
                    time_s=when,
                    sample=int(native[np.searchsorted(t, when)]),
                    value=float(values[index]),
                    confirmed_s=end,
                )
            )
    return tuple(cycles), tuple(extrema)


def _plateau_segment(
    segment: DetectorSegment,
    t: Floats,
    x: Floats,
    native: Indices,
    spec: PlateauSettings,
    shared: DetectorInputSettings,
    lower: float,
    upper: float,
) -> DetectorSegment:
    scale = upper - lower
    up, down = spec.up_threshold, spec.down_threshold
    if spec.threshold_method == "relative_range":
        up, down = lower + up * scale, lower + down * scale
    state: State = "high" if x[0] >= up else "low" if x[0] <= down else "unknown"
    segment = replace(
        segment,
        lower=lower,
        upper=upper,
        initial_state=state,
        up_threshold=up,
        down_threshold=down,
    )
    if scale <= shared.minimum_range and not (
        spec.threshold_method == "absolute" and shared.minimum_range == 0
    ):
        return replace(segment, status=Status.BELOW_MINIMUM_RANGE)

    events = []
    states = []
    start, left_censored = float(t[0]), True
    for i in range(1, len(t)):
        kind: Crossing
        next_state: State
        if state != "high" and (x[i] > up or (x[i] == up and x[i - 1] < up)):
            kind, level, next_state = "up", up, "high"
        elif state != "low" and (x[i] < down or (x[i] == down and x[i - 1] > down)):
            kind, level, next_state = "down", down, "low"
        else:
            continue
        censored = state == "unknown"
        event = _crossing_event(
            "plateau",
            segment.segment,
            kind,
            i,
            level,
            t,
            x,
            native,
            shared.interpolate_crossings,
            censored=censored,
        )
        events.append(event)
        states.append(
            StateInterval(
                segment=segment.segment,
                state=state,
                start_s=start,
                end_s=event.time_s,
                left_censored=left_censored,
                right_censored=censored,
            )
        )
        state, start, left_censored = next_state, event.time_s, censored
    states.append(
        StateInterval(
            segment=segment.segment,
            state=state,
            start_s=start,
            end_s=float(t[-1]),
            left_censored=left_censored,
            right_censored=True,
        )
    )
    cycles, extrema = _plateau_cycles(events, t, x, native)
    return replace(
        segment,
        events=tuple(events),
        states=tuple(states),
        cycles=cycles,
        extrema=extrema,
    )


def _observed_records(
    segment: DetectorSegment, spans: tuple[ExcludedSpan, ...]
) -> DetectorSegment:
    rejected = tuple(
        replace(
            c,
            status=Status.CROSSES_EXCLUSION,
            down_to_up_s=None,
            down_to_up_status=Status.CROSSES_EXCLUSION,
        )
        for c in segment.cycles
        if any(span.overlaps(c.start_s, c.end_s) for span in spans)
    )
    rejected_ids = {c.cycle for c in rejected}
    cycles = list(segment.cycles)
    for i, (first, second) in enumerate(pairwise(segment.cycles)):
        if first.detector != "peak" or first.cycle in rejected_ids:
            continue
        if second.cycle in rejected_ids:
            cycles[i] = replace(first, down_to_up_status=Status.CROSSES_EXCLUSION)
        elif first.end_s != second.start_s:
            cycles[i] = replace(first, down_to_up_status=Status.SEPARATE_CYCLE_RUNS)
        elif first.down_s is None or second.up_s is None:
            cycles[i] = replace(first, down_to_up_status=Status.NO_CROSSINGS)
        else:
            cycles[i] = replace(
                first,
                down_to_up_s=second.up_s - first.down_s,
                down_to_up_status=Status.OK,
            )
    return replace(
        segment,
        cycles=tuple(c for c in cycles if c.cycle not in rejected_ids),
        rejected_cycles=rejected,
        events=tuple(e for e in segment.events if e.cycle not in rejected_ids),
        extrema=tuple(e for e in segment.extrema if e.cycle not in rejected_ids),
        states=clip_states(segment.states, spans),
    )


def _measure_segment(
    prepared: PreparedDetectorInput,
    source: PreparedSegment,
    spec: PeakSettings | PlateauSettings,
    settings: AnalysisSettings,
) -> DetectorSegment:
    segment = DetectorSegment(
        segment=source.segment,
        start=source.start,
        stop=source.stop,
        start_s=source.start_s,
        end_s=source.end_s,
        runs=source.runs,
        status=source.status,
        filter_grid=source.filter_grid,
        cutoff_hz=source.cutoff_hz,
        guide_status=source.guide_status,
        search_range_hz=source.search_range_hz,
        analyzed_duration_s=source.analyzed_duration_s,
        timing=EdgeTiming(status=source.status),
    )
    if source.status != Status.OK:
        return segment
    native = np.concatenate([np.arange(a, b, dtype=np.intp) for a, b in source.runs])
    local = native - prepared.observation.sample_offset
    t, x = prepared.observation.time_s[local], prepared.values[local]
    shared = settings.detector_input
    lower, upper = map(float, np.percentile(x, shared.range_percentiles))
    if isinstance(spec, PeakSettings):
        segment = _peak_segment(segment, t, x, native, spec, shared, lower, upper)
    else:
        segment = _plateau_segment(segment, t, x, native, spec, shared, lower, upper)
    spans = prepared.excluded_spans
    segment = _observed_records(segment, spans)
    if segment.status == Status.OK and not segment.cycles:
        segment = replace(segment, status=Status.NO_COMPLETE_CYCLES)
    # A crossing at the edge of a bridge can lack a native slope sample.
    offset = prepared.observation.sample_offset
    window = slice(source.start - offset, source.stop - offset)
    timing = edge_timing(
        prepared.observation.time_s[window],
        prepared.values[window],
        segment.cycles,
        settings.minimum_intervals,
        spans,
    )
    return replace(segment, timing=_qualify_timing(timing, source.search_range_hz))


def _qualify_timing(
    timing: EdgeTiming, search: tuple[float, float] | None
) -> EdgeTiming:
    frequency = timing.frequency_hz
    if frequency is None or search is None:
        return timing
    return replace(timing, frequency_in_search=search[0] <= frequency <= search[1])


def _detect(
    data: PreparedDetectorInput | Observation,
    settings: AnalysisSettings | None,
    detector: Detector,
) -> DetectorResult:
    if isinstance(data, Observation):
        prepared = prepare_detector_input(data, settings)
    else:
        prepared = data
    original = prepared.settings
    if settings is None:
        settings = original
    elif settings is not original and (
        settings.resolved_baseline != original.resolved_baseline
        or settings.support != original.support
        or settings.max_gap_intervals != original.max_gap_intervals
        or settings.bridge_max_s != original.bridge_max_s
        or settings.spectrum != original.spectrum
        or settings.agreement.half_cells != original.agreement.half_cells
        or settings.detector_input.spectrum_guided
        != original.detector_input.spectrum_guided
        or settings.detector_input.guide_multiplier
        != original.detector_input.guide_multiplier
        or settings.detector_input.guide_nyquist_fraction
        != original.detector_input.guide_nyquist_fraction
        or settings.detector_input.lowpass_cutoff_hz
        != original.detector_input.lowpass_cutoff_hz
    ):
        raise ValueError(
            "Prepare detector input again for the changed baseline, support or filter."
        )
    spec = settings.peak if detector == "peak" else settings.plateau
    segments = tuple(
        _measure_segment(prepared, s, spec, settings) for s in prepared.segments
    )
    durations = [
        s.analyzed_duration_s for s in segments if s.analyzed_duration_s is not None
    ]
    status = prepared.status
    if durations:
        if any(s.cycles for s in segments):
            status = Status.OK
        elif any(s.status == Status.NO_COMPLETE_CYCLES for s in segments):
            status = Status.NO_COMPLETE_CYCLES
        else:
            status = Status.BELOW_MINIMUM_RANGE
    timing = EdgeTiming(status=status)
    if len(segments) == 1:
        timing = segments[0].timing
    elif durations:
        cycles = tuple(c for s in segments for c in s.cycles)
        timing = edge_timing(
            prepared.observation.time_s,
            prepared.values,
            cycles,
            settings.minimum_intervals,
            prepared.excluded_spans,
        )
        if prepared.reference_segment is not None:
            timing = _qualify_timing(
                timing, segments[prepared.reference_segment].search_range_hz
            )
    duration = sum(durations) if durations else None
    rules = [
        "support.gap",
        "support.reference",
        "detect.prepare",
        "detect.percentiles",
        f"detect.{detector}",
        "cycles.values",
        "detector.summaries",
        "timing.edges",
    ]
    if settings.detector_input.spectrum_guided:
        rules.append("detect.guide")
    if prepared.excluded_spans:
        rules.append("excluded_span")
    return DetectorResult(
        detector=detector,
        key=prepared.observation.key,
        unit=prepared.baseline.unit,
        sampling_interval_s=prepared.observation.cadence_s,
        settings=settings,
        status=status,
        segments=segments,
        reference_segment=prepared.reference_segment,
        timing=timing,
        analyzed_duration_s=duration,
        summary=summarize_detector(detector, segments, duration, status),
        excluded_spans=prepared.excluded_spans,
        rule_versions=tuple(RULE_VERSIONS[r] for r in rules)
        + (
            prepared.spectrum.rule_versions
            if settings.detector_input.spectrum_guided
            else ()
        ),
    )


def detect_peaks(
    data: PreparedDetectorInput | Observation,
    settings: AnalysisSettings | None = None,
) -> DetectorResult:
    """Measure peak reversals and trough-bounded cycles on native detector input.

    Pass prepared input to reuse its baseline and filter. New detector thresholds
    and timing support may be supplied in settings.
    """
    return _detect(data, settings, "peak")


def detect_plateaus(
    data: PreparedDetectorInput | Observation,
    settings: AnalysisSettings | None = None,
) -> DetectorResult:
    """Measure threshold crossings, high and low states, and rise-bounded cycles.

    Passing prepared input reuses its samples and smoothing across threshold changes.
    """
    return _detect(data, settings, "plateau")
