"""Compare reference-segment crossing timing with the adaptive spectral peak."""

from oscarkit.results import (
    Agreement,
    DetectorResult,
    HarmonicError,
    SpectrumResult,
    Status,
)


def event_spectrum_agreement(
    detector: DetectorResult, spectrum: SpectrumResult
) -> Agreement:
    """Compare the reference segment's timing, whatever the pooled interval count."""
    if detector.reference_segment is None:
        return Agreement(status=detector.status)
    segment = detector.segments[detector.reference_segment]
    timing = segment.timing
    period = timing.crossing_to_crossing_mean_s
    if period is None:
        return Agreement(status=timing.status)
    peak = spectrum.adaptive.frequency_hz
    if peak is None:
        return Agreement(
            status=spectrum.adaptive.status,
            reference_crossing_to_crossing_mean_s=period,
        )
    duration = segment.end_s - segment.start_s
    spec = detector.settings.agreement
    errors = tuple(
        HarmonicError(harmonic=h, error_cells=abs(h / period - peak) * duration)
        for h in spec.harmonics
    )
    best = min(errors, key=lambda h: h.error_cells)
    agrees = best.error_cells <= spec.half_cells
    return Agreement(
        status=Status.OK,
        reference_crossing_to_crossing_mean_s=period,
        errors=errors,
        fundamental_difference_cells=abs(1 / period - peak) * duration,
        smallest_error_cells=best.error_cells,
        matched_harmonic=best.harmonic if agrees else None,
        agrees=agrees,
    )
