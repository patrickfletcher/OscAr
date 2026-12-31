"""A one-sided Hann power spectral density on one segment."""

from dataclasses import replace
from typing import Literal

import numpy as np
from numpy.typing import NDArray

from oscarkit._analysis_support import find_support
from oscarkit._rules import (
    GRID_FLOOR_ATOL,
    PEAK_DENSITY_ATOL,
    PEAK_DENSITY_RTOL,
    sampling_tolerance_s,
)
from oscarkit._sampling import matches_grid
from oscarkit.model import Observation
from oscarkit.results import AnalysisSupport, SpectralPeak, SpectrumResult, Status
from oscarkit.settings import ReadoutSettings, SpectrumSettings

type Floats = NDArray[np.float64]
type Detrend = Literal["none", "constant", "linear"]
_DEFAULT_SETTINGS = ReadoutSettings()


def _detrended(values: Floats, mode: Detrend) -> Floats:
    if mode == "none":
        return values
    # Remove an offset first, so a constant trace yields exact zero.
    centered: Floats = values - values[0]
    centered -= np.mean(centered)
    if mode == "linear":
        x = np.linspace(-1.0, 1.0, len(values))
        centered -= x * (np.dot(x, centered) / np.dot(x, x))
    return centered


def estimate_spectrum(
    observation: Observation | AnalysisSupport,
    settings: ReadoutSettings | None = None,
    *,
    detrend: Detrend | None = None,
    segment: int | None = None,
) -> SpectrumResult:
    """Measure the unsmoothed reference spectrum or one selected segment.

    Pass an existing support record to reuse the baseline and native samples.
    Segment indices follow the selected support policy, starting at zero.
    """
    if isinstance(observation, AnalysisSupport):
        support = observation
        if settings is not None and settings != support.settings:
            raise ValueError("Use the settings attached to the selected support.")
    else:
        support = find_support(observation, settings or _DEFAULT_SETTINGS)
    mode = support.settings.spectrum.detrend if detrend is None else detrend
    if mode not in ("none", "constant", "linear"):
        raise ValueError("Choose none, constant or linear for spectral detrending.")
    if segment is not None and (
        type(segment) is not int or not 0 <= segment < len(support.segments)
    ):
        raise ValueError(
            "Choose a nonnegative measured segment index within the selected support."
        )
    selected = support.reference_segment if segment is None else segment
    spectrum = _estimate(support, mode, selected)
    return _profile(
        spectrum, support.settings.spectrum, support.settings.agreement.half_cells
    )


def _estimate(
    support: AnalysisSupport, detrend: Detrend, selected: int | None
) -> SpectrumResult:
    from scipy.signal import periodogram  # type: ignore[import-untyped]

    observation = support.observation
    values = support.baseline.corrected
    interval = observation.sampling_interval_s
    result = SpectrumResult(
        observation.key, support.baseline.unit, interval, detrend, support.status
    )
    if selected is None:
        return replace(result, detail=support.baseline.status.description)
    segment = support.segments[selected]
    indices = segment.indices(observation.sample_offset)
    times = observation.time_s
    result = replace(
        result,
        segment=selected,
        n_native=len(indices),
        sample_slice=(segment.runs[0][0], segment.runs[-1][1]),
        observed_slices=segment.runs,
        native_duration_s=segment.end_s - segment.start_s,
    )
    if len(indices) < 10:
        return replace(result, status=Status.TOO_FEW_SAMPLES)
    native = times[indices]
    elapsed = native - native[0]
    with np.errstate(over="ignore"):
        intervals = elapsed[-1] / interval
    if intervals >= np.iinfo(np.intp).max // np.dtype(
        np.float64
    ).itemsize or not np.isfinite(1 / interval):
        return replace(
            result,
            status=Status.NUMERICAL_LIMIT,
            detail="The spectral grid exceeds a numerical limit.",
        )
    aligned = matches_grid(elapsed, interval, observation.grid_precision_s)
    n_grid = len(native) if aligned else int(np.floor(intervals + GRID_FLOOR_ATOL)) + 1
    result = replace(result, n_grid=n_grid)
    if n_grid < 10:
        return replace(
            result,
            status=Status.TOO_FEW_SAMPLES,
            detail=f"The spectral grid has {n_grid} points and needs 10.",
        )
    duration = (n_grid - 1) * interval
    resampled = values[indices]
    n_resampled = n_inserted = 0
    if not aligned:
        grid = np.arange(n_grid, dtype=float) * interval
        resampled = np.interp(grid, elapsed, resampled)
        right = np.searchsorted(elapsed, grid).clip(0, len(elapsed) - 1)
        left = np.maximum(right - 1, 0)
        nearest = np.minimum(
            np.abs(grid - elapsed[left]), np.abs(grid - elapsed[right])
        )
        n_resampled = int(np.count_nonzero(nearest > sampling_tolerance_s(interval)))
        n_inserted = int(np.maximum(0, np.rint(np.diff(elapsed) / interval) - 1).sum())
    window_duration = float(times[-1] - times[0])
    covered = float(elapsed[-1]) if aligned else duration
    nfft = max(2048, 1 << (n_grid - 1).bit_length())
    result = replace(
        result,
        n_filled=n_resampled,
        n_inserted=n_inserted,
        n_timestamp_adjusted=max(0, n_resampled - n_inserted),
        window_coverage=min(1.0, covered / window_duration),
        unanalyzed_duration_s=max(0.0, window_duration - covered),
        unused_tail_s=max(0.0, float(elapsed[-1]) - covered),
        support_duration_s=duration,
        nfft=nfft,
    )
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        frequencies, density = periodogram(
            _detrended(resampled, detrend),
            fs=1 / interval,
            window="hann",
            detrend=False,
            nfft=nfft,
            return_onesided=True,
            scaling="density",
        )
    if not np.isfinite(density).all() or not np.isfinite(frequencies).all():
        return replace(
            result,
            status=Status.NUMERICAL_LIMIT,
            detail="The spectrum contains a nonfinite value.",
        )
    return replace(
        result,
        status=Status.OK,
        _frequency=frequencies.tobytes(),
        _density=density.tobytes(),
    )


def _peak(spectrum: SpectrumResult, low: float, high: float) -> SpectralPeak:
    result = SpectralPeak(status=Status.OK, low_hz=low, high_hz=high)
    if low >= high:
        return replace(result, status=Status.EMPTY_SEARCH_RANGE)
    f = spectrum.frequency_hz
    mask = (low <= f) & (f <= high)
    density = spectrum.psd[mask]
    result = replace(result, power=spectrum._integral(low, high))
    if not density.size:
        return replace(result, status=Status.NO_FREQUENCIES_IN_BAND)
    if density.sum() <= PEAK_DENSITY_ATOL:
        return replace(result, status=Status.ZERO_POWER)
    if np.allclose(density, density[0], rtol=PEAK_DENSITY_RTOL, atol=PEAK_DENSITY_ATOL):
        return replace(result, status=Status.FLAT_SPECTRUM)
    maximum = float(np.max(density))
    tied = np.flatnonzero(
        np.isclose(density, maximum, rtol=PEAK_DENSITY_RTOL, atol=PEAK_DENSITY_ATOL)
    )
    if len(tied) != 1:
        return replace(result, status=Status.TIED_MAXIMUM)
    return replace(result, frequency_hz=float(f[mask][tied[0]]), density=maximum)


def _profile(
    spectrum: SpectrumResult, spec: SpectrumSettings, half_cells: float
) -> SpectrumResult:
    interval = spectrum.sampling_interval_s
    target = spec.target_hz
    target_high = target[1] if target else 0.5 / interval
    spectrum = replace(spectrum, target_high_hz=target[1] if target else None)
    peak = SpectralPeak(status=spectrum.status)
    if spectrum.status == Status.OK:
        assert spectrum.support_duration_s is not None
        # The periodogram uses the grid span. Rounding of a native endpoint
        # must not move the lower search edge past an exact two-cycle bin.
        duration = spectrum.support_duration_s
        low = max(target[0] if target else 0.0, spec.minimum_cycles / duration)
        high = min(target_high, 1 / (spec.minimum_samples_per_cycle * interval))
        peak = _peak(spectrum, low, high)
        if peak.frequency_hz is not None:
            peak = replace(
                peak,
                near_edge=min(peak.frequency_hz - low, high - peak.frequency_hz)
                < half_cells / duration,
            )
    bands = []
    relative_status = Status.NOT_APPLICABLE
    fraction = None
    denominator_low = None
    denominator_high = None
    for band in spec.bands:
        power = spectrum.band_power(
            band.low_hz, band.high_hz, minimum_cycles=spec.minimum_cycles
        )
        cycles = power.cycles_at_lower_edge
        tier = None
        if cycles is not None:
            if cycles < spec.minimum_cycles:
                tier = "unsupported"
            elif cycles < spec.limited_cycles:
                tier = "bare"
            elif cycles < spec.strong_cycles:
                tier = "limited"
            else:
                tier = "strong"
        fixed_peak = (
            _peak(spectrum, band.low_hz, band.high_hz)
            if power.status == Status.OK
            else SpectralPeak(
                status=power.status, low_hz=band.low_hz, high_hz=band.high_hz
            )
        )
        bands.append(replace(power, name=band.name, support_tier=tier, peak=fixed_peak))
        if band.name == spec.primary_band:
            denominator_low = band.low_hz
            denominator_high = target_high if target_high > 0 else None
            relative_status = power.status
            if power.power is not None:
                denominator = spectrum.band_power(
                    band.low_hz, target_high, minimum_cycles=spec.minimum_cycles
                )
                relative_status = denominator.status
                if denominator.power is not None:
                    if denominator.power > 0:
                        fraction = power.power / denominator.power
                    else:
                        relative_status = Status.ZERO_DENOMINATOR
    return replace(
        spectrum,
        adaptive=peak,
        bands=tuple(bands),
        relative_primary_power=fraction,
        denominator_low_hz=denominator_low,
        denominator_high_hz=denominator_high,
        relative_primary_status=relative_status,
    )
