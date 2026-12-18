"""Summaries of native samples, accepted cycles and observed plateau states."""

import numpy as np

from oscarkit._timing import interval_statistics
from oscarkit.results import (
    AnalysisSupport,
    Detector,
    DetectorSegment,
    DetectorSummary,
    IntervalStatistics,
    SampleSummary,
    StateSummary,
    Status,
)


def _mean(values: list[float]) -> float | None:
    return float(np.mean(values)) if values else None


def _states(
    detector: Detector,
    segments: tuple[DetectorSegment, ...],
    duration: float | None,
    status: Status,
) -> StateSummary:
    if detector == "peak" or duration is None:
        reason = Status.NOT_APPLICABLE if detector == "peak" else status
        return StateSummary(
            occupancy_status=reason,
            bounds_status=reason,
            high_width_status=reason,
            low_width_status=reason,
        )
    states = [s for segment in segments for s in segment.states]
    high = sum(s.end_s - s.start_s for s in states if s.state == "high")
    low = sum(s.end_s - s.start_s for s in states if s.state == "low")
    known = high + low
    unknown = max(0.0, duration - known)
    complete = [s for s in states if not s.left_censored and not s.right_censored]
    highs = [s.end_s - s.start_s for s in complete if s.state == "high"]
    lows = [s.end_s - s.start_s for s in complete if s.state == "low"]
    return StateSummary(
        occupancy_status=Status.OK if known else Status.NO_STATE_SUPPORT,
        bounds_status=Status.OK if duration else Status.NO_SAMPLES,
        high_width_status=Status.OK if highs else Status.NO_COMPLETE_STATES,
        low_width_status=Status.OK if lows else Status.NO_COMPLETE_STATES,
        high_state_occupancy=high / known if known else None,
        high_state_occupancy_lower=high / duration if duration else None,
        high_state_occupancy_upper=(high + unknown) / duration if duration else None,
        known_duration_s=known,
        unknown_duration_s=unknown,
        n_complete_high=len(highs),
        n_complete_low=len(lows),
        high_width_mean_s=_mean(highs),
        low_width_mean_s=_mean(lows),
    )


def summarize_detector(
    detector: Detector,
    segments: tuple[DetectorSegment, ...],
    duration: float | None,
    status: Status,
) -> DetectorSummary:
    """Use accepted cycles and clipped states on the measured native support."""
    cycles = [c for s in segments for c in s.cycles]
    times = [c.end_s - c.start_s for c in cycles]
    available = duration is not None
    cycle_duration = (
        interval_statistics(times, Status.NO_COMPLETE_CYCLES, Status.TOO_FEW_CYCLES)
        if available
        else IntervalStatistics(status=status, spread_status=status)
    )
    spans = [(c, span) for c in cycles if (span := c.up_to_down_s) is not None]
    lows = [low for c in cycles if (low := c.down_to_up_s) is not None]
    outside = [v for c in cycles if (v := c.outside_span_s) is not None]
    kinds = [e.kind for s in segments for e in s.events]
    unrelated = IntervalStatistics(
        status=Status.NOT_APPLICABLE, spread_status=Status.NOT_APPLICABLE
    )
    return DetectorSummary(
        trough_to_trough=cycle_duration if detector == "peak" else unrelated,
        cycle_up_to_up=cycle_duration if detector == "plateau" else unrelated,
        span_status=(
            Status.OK
            if spans
            else Status.NO_CROSSINGS
            if detector == "peak"
            else Status.NO_COMPLETE_CYCLES
        )
        if available
        else status,
        down_to_up_status=(Status.OK if lows else Status.TOO_FEW_INTERVALS)
        if available
        else status,
        n_up_to_down=len(spans) if available else None,
        n_down_to_up=len(lows) if available else None,
        up_to_down_mean_s=_mean([v for _, v in spans]),
        down_to_up_mean_s=_mean(lows),
        outside_span_mean_s=_mean(outside),
        up_to_down_fraction_weighted=sum(v for _, v in spans)
        / sum(c.end_s - c.start_s for c, _ in spans)
        if spans
        else None,
        amplitude_median=float(np.median([c.amplitude for c in cycles]))
        if cycles
        else None,
        max_slope_mean=_mean([c.max_slope for c in cycles]),
        min_slope_mean=_mean([c.min_slope for c in cycles]),
        states=_states(detector, segments, duration, status),
        n_rejected_cycles=sum(len(s.rejected_cycles) for s in segments)
        if available
        else None,
        n_analyzed_segments=sum(s.analyzed_duration_s is not None for s in segments)
        if available
        else None,
        n_maximum=kinds.count("maximum") if available and detector == "peak" else None,
        n_minimum=kinds.count("minimum") if available and detector == "peak" else None,
        n_up=kinds.count("up") if available and detector == "plateau" else None,
        n_down=kinds.count("down") if available and detector == "plateau" else None,
    )


def summarize_samples(support: AnalysisSupport) -> SampleSummary:
    """Use retained samples for levels and native steps for clock checks."""
    obs, baseline = support.observation, support.baseline
    time = obs.time_s
    finite = np.isfinite(obs.values)
    raw = obs.values[finite & ~obs.excluded]
    x = baseline.corrected
    values = x[np.isfinite(x)]
    base = baseline.fitted
    fitted = base[np.isfinite(base)] if base is not None else np.array([])
    pieces = [p for p in baseline.pieces if p.rmse is not None]
    count = sum(p.n_support for p in pieces)
    steps = np.diff(time)
    median_step = float(np.median(steps)) if steps.size else None
    deviations = np.abs(steps - median_step) if median_step is not None else steps
    percentiles = np.percentile(values, [1, 5, 25, 75, 95, 99]) if values.size else None
    ref_spread = rms = None
    if support.reference_segment is not None:
        ref = x[support.segments[support.reference_segment].indices(obs.sample_offset)]
        ref_spread = float(np.ptp(np.percentile(ref, [5, 95])))
        rms = float(np.hypot.reduce((ref - np.mean(ref)) / np.sqrt(len(ref))))
    return SampleSummary(
        raw_status=Status.OK if raw.size else baseline.status,
        corrected_status=Status.OK if values.size else baseline.status,
        baseline_status=Status.NOT_REQUESTED
        if base is None
        else Status.OK
        if fitted.size
        else baseline.status,
        sampling_status=Status.OK if steps.size else Status.TOO_FEW_SAMPLES,
        n_samples=len(time),
        n_missing=int((~finite).sum()),
        n_observed=len(raw),
        n_excluded_finite=int((finite & obs.excluded).sum()),
        missing_fraction=float((~finite).mean()) if len(time) else None,
        duration_s=float(time[-1] - time[0]) if time.size else None,
        median_step_s=median_step,
        largest_step_s=float(steps.max()) if steps.size else None,
        max_step_deviation_s=float(deviations.max()) if steps.size else None,
        n_irregular_steps=int(
            (deviations > support.settings.sampling.step_tolerance_s).sum()
        )
        if steps.size
        else None,
        raw_start=float(raw[0]) if raw.size else None,
        raw_end=float(raw[-1]) if raw.size else None,
        raw_mean=float(np.mean(raw)) if raw.size else None,
        raw_median=float(np.median(raw)) if raw.size else None,
        baseline_mean=float(fitted.mean()) if fitted.size else None,
        baseline_min=float(fitted.min()) if fitted.size else None,
        baseline_max=float(fitted.max()) if fitted.size else None,
        baseline_rmse=float(
            np.hypot.reduce(
                [
                    p.rmse * np.sqrt(p.n_support / count)
                    for p in pieces
                    if p.rmse is not None
                ]
            )
        )
        if count
        else None,
        n_fit_support=count if count else None,
        spread_p99_p1=float(percentiles[5] - percentiles[0])
        if percentiles is not None
        else None,
        spread_p95_p5=float(percentiles[4] - percentiles[1])
        if percentiles is not None
        else None,
        spread_p75_p25=float(percentiles[3] - percentiles[2])
        if percentiles is not None
        else None,
        signal_range=float(np.ptp(values)) if values.size else None,
        reference_spread_p95_p5=ref_spread,
        reference_rms_variation=rms,
    )
