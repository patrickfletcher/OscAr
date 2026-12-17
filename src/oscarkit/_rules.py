"""Versioned calculation rules and the tolerances used at their boundaries."""

from types import MappingProxyType

RULE_VERSIONS = MappingProxyType(
    {
        name: f"{name}@{version}"
        for name, version in {
            "window.membership": 1,
            "sampling_interval.modal": 1,
            "support.gap": 1,
            "support.reference": 1,
            "excluded_span": 1,
            "baseline.polynomial": 1,
            "baseline.anchored_butterworth": 1,
            "baseline.fractional": 1,
            "spectrum.grid": 1,
            "spectrum.detrend": 1,
            "spectrum.periodogram": 1,
            "spectrum.support": 1,
            "spectrum.bands": 1,
            "spectrum.peak": 1,
            "spectrum.adaptive": 1,
            "detect.guide": 1,
            "detect.prepare": 1,
            "detect.percentiles": 1,
            "detect.peak": 1,
            "detect.plateau": 1,
            "cycles.values": 1,
            "samples.summary": 1,
            "detector.summaries": 1,
            "agreement": 1,
            "timing.edges": 2,
        }.items()
    }
)

GAP_ATOL_S = 6e-8  # Absolute allowance for gaps and bridge widths in seconds.
SAMPLING_INTERVAL_RTOL = 1e-6
GRID_FLOOR_ATOL = 1e-9  # In sampling intervals, before rounding down.
FRACTIONAL_DIVISOR_ATOL = 1e-12  # In the input signal's units.
FILTER_GAIN_RTOL = 1e-6


def sampling_tolerance_s(sampling_interval_s: float) -> float:
    """Return the time tolerance for segment breaks and regular-grid matches."""
    return max(GAP_ATOL_S, sampling_interval_s * SAMPLING_INTERVAL_RTOL)


# The reference tolerance is a density per cycle/min, converted to density per Hz.
PEAK_DENSITY_ATOL = 60e-30
PEAK_DENSITY_RTOL = 1e-12
