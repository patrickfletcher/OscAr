"""Explain the counts and timing returned for one measured window."""

from oscarkit.results import DetectorResult, ObservationResult, Status

from .preferences import frequency_scale, status_text, time_text


def _count(n: int, noun: str) -> str:
    return f"{n} {noun}{'s' if n != 1 else ''}"


def _timing(result: ObservationResult, detector: DetectorResult, unit: str) -> str:
    timing = detector.timing
    mean = timing.crossing_to_crossing_mean_s
    if timing.n_intervals is None:
        return f"Timing unavailable · {interval_reason(result, detector)}"
    count = _count(timing.n_intervals, "crossing interval")
    if mean is not None:
        text = f"{count} · mean {time_text(mean, unit)}"
        if timing.enough_adjacent_intervals is False:
            minimum = result.settings.support.minimum_intervals
            text += f" · {timing.longest_run} consecutive, {minimum} required"
        return text
    return f"{count} · {interval_reason(result, detector)}"


def interval_reason(result: ObservationResult, detector: DetectorResult) -> str:
    """Explain a missing mean consistently in Traces and the results table."""
    timing = detector.timing
    if timing.n_intervals is None:
        return status_text(result, timing.status)
    if detector.status == Status.BELOW_MINIMUM_RANGE:
        return "signal range at or below minimum"
    if timing.status == Status.TOO_FEW_INTERVALS:
        if len(detector.cycles) == 1:
            return "need two adjacent cycles"
        if timing.intervals:
            reasons = dict.fromkeys(
                status_text(result, i.status)
                for i in timing.intervals
                if i.status != Status.OK
            )
            if reasons:
                return " ".join(reasons)
    if not detector.n_cycles and any(s.rejected_cycles for s in detector.segments):
        return "cycles crossed excluded samples"
    return status_text(result, timing.status)


def detector_summary(
    result: ObservationResult, detector: DetectorResult, unit: str
) -> str:
    """Keep detector counts independent of the display filters."""
    if detector.n_cycles is None or detector.n_events is None:
        return f"Counts unavailable · {status_text(result, detector.status)}"
    parts = []
    if not detector.n_events:
        parts.append("0 events")
    parts.append(_count(detector.n_cycles, "complete cycle"))
    if skipped := detector.n_unanalyzed_segments:
        parts.append(f"{skipped} of {len(detector.segments)} segments skipped")
    parts.append(_timing(result, detector, unit))
    return " · ".join(parts)


def trace_summary(result: ObservationResult, unit: str) -> str:
    """Give the selected window's sample counts and primary peak results."""
    support = result.support
    parts = [_count(result.observation.time_s.size, "sample")]
    if support.n_excluded:
        parts.append(f"{support.n_excluded} excluded")
    if support.n_segments > 1:
        parts.append(
            f"{len(support.segments)} of {support.n_segments} segments selected"
        )
    parts.extend(("Peak detector", detector_summary(result, result.peak, unit)))
    cutoff = result.settings.detector_input.lowpass_cutoff_hz
    if cutoff is not None:
        factor, frequency = frequency_scale(unit)
        value = f"{cutoff * factor:g}"
        if value == "1" and unit == "min":
            frequency = "cycle/min"
        parts.append(f"Detector low-pass {value} {frequency}")
    return " · ".join(parts)


def detector_details(result: ObservationResult, unit: str) -> str:
    """Describe both detectors without adding permanent rows to Traces."""
    key = result.observation.key
    lines = [f"{key.readout} · ROI {key.roi_id} · Window {key.window_id}"]
    for detector in (result.peak, result.plateau):
        name = detector.detector.capitalize()
        summary = detector_summary(result, detector, unit)
        if detector.n_events:
            summary = f"{_count(detector.n_events, 'event')} · {summary}"
        lines.append(f"{name} · {summary}")
    return "\n".join(lines)
