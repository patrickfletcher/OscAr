"""Versioned calculation rules and the tolerances used at their boundaries."""

from types import MappingProxyType

# Keys follow the method contract. Identifiers already written to exports
# retain their original spelling so older results identify the same rules.
RULE_VERSIONS = MappingProxyType(
    {
        "window.membership": "window.membership@1",
        "sampling_interval.modal": "sampling_interval.modal@1",
        "support.gap": "support.gap@1",
        "support.reference": "support.reference@1",
        "excluded_span": "footprint@1",
        "baseline.polynomial": "trend.polynomial@1",
        "baseline.anchored_butterworth": "trend.anchored_butterworth@1",
        "baseline.fractional": "baseline.fractional@1",
        "spectrum.grid": "spectrum.grid@1",
        "spectrum.detrend": "spectrum.detrend@1",
        "spectrum.periodogram": "spectrum.periodogram@1",
        "spectrum.support": "spectrum.support@1",
        "spectrum.bands": "spectrum.bands@1",
        "detect.prepare": "detect.fixed_lowpass@1",
        "detect.percentiles": "detect.percentiles@1",
        "detect.peak": "detect.peak@1",
        "cycles.values": "cycles.values@1",
        "timing.edges": "timing.edges@1",
    }
)

PEAK_RULES = tuple(
    RULE_VERSIONS[name]
    for name in ("support.gap", "support.reference", "detect.peak", "timing.edges")
)

GAP_ATOL_S = 6e-8  # Absolute allowance for gaps and bridge widths in seconds.
SAMPLING_INTERVAL_RTOL = 1e-6
GRID_FLOOR_ATOL = 1e-9  # In sampling intervals, before rounding down.
FRACTIONAL_DIVISOR_ATOL = 1e-12  # In the input signal's units.
FILTER_GAIN_RTOL = 1e-6


def sampling_tolerance_s(sampling_interval_s: float) -> float:
    """Return the time tolerance for segment breaks and regular-grid matches."""
    return max(GAP_ATOL_S, sampling_interval_s * SAMPLING_INTERVAL_RTOL)
