"""Compare reference-segment crossing timing with the adaptive spectral peak."""

from dataclasses import dataclass

from oscarkit._spectrum import SpectrumResult
from oscarkit.results import DetectorResult, Status


@dataclass(frozen=True, slots=True, kw_only=True)
class HarmonicError:
    """Absolute frequency difference in native resolution cells."""

    harmonic: int
    error_cells: float


@dataclass(frozen=True, slots=True, kw_only=True)
class Agreement:
    """Reference timing, differences by harmonic, and the closest supported match."""

    status: Status
    reference_crossing_to_crossing_mean_s: float | None = None
    errors: tuple[HarmonicError, ...] = ()
    fundamental_difference_cells: float | None = None
    smallest_error_cells: float | None = None
    matched_harmonic: int | None = None
    agrees: bool | None = None


def event_spectrum_agreement(
    detector: DetectorResult, spectrum: SpectrumResult
) -> Agreement:
    """Compare the reference segment's timing, independent of pooled period support."""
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
