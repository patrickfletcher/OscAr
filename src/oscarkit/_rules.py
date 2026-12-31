"""Named numerical tolerances used at the boundaries of calculation rules."""

GAP_ATOL_S = 6e-8  # Absolute allowance for gaps and bridge widths in seconds.
STEP_GROUP_RTOL = 0.15  # Neighbours of a candidate sampling interval.
CLOCK_ROUNDOFF_ULPS = 8  # Subtracting and reconstructing source timestamps.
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
