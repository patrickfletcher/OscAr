"""A one-sided Hann power spectral density on one retained stretch."""

from dataclasses import dataclass, field, replace
from math import isfinite
from typing import Literal

import numpy as np
from numpy.typing import NDArray

from oscarkit._analysis_support import AnalysisSupport, find_support
from oscarkit._rules import (
    GRID_FLOOR_ATOL,
    PEAK_DENSITY_ATOL,
    PEAK_DENSITY_RTOL,
    RULE_VERSIONS,
    sampling_tolerance_s,
)
from oscarkit.model import Observation, ObservationKey
from oscarkit.results import Status
from oscarkit.settings import AnalysisSettings, SpectrumSettings

type Floats = NDArray[np.float64]
type Detrend = Literal["none", "constant", "linear"]
_DEFAULT_SETTINGS = AnalysisSettings()


SPECTRAL_RULES = tuple(
    RULE_VERSIONS[name]
    for name in (
        "spectrum.grid",
        "spectrum.detrend",
        "spectrum.periodogram",
        "spectrum.support",
        "spectrum.bands",
        "spectrum.peak",
        "spectrum.adaptive",
    )
)


@dataclass(frozen=True, slots=True, kw_only=True)
class SpectralPeak:
    """Unique maximum and integrated power inside the specified search range."""

    status: Status
    low_hz: float | None = None
    high_hz: float | None = None
    frequency_hz: float | None = None
    density: float | None = None
    power: float | None = None
    near_edge: bool | None = None

    @property
    def spectral_period_s(self) -> float | None:
        """Return the reciprocal of the peak frequency."""
        return 1 / self.frequency_hz if self.frequency_hz else None


@dataclass(frozen=True, slots=True)
class BandPower:
    """Power in a requested band, and the duration and sampling that support it."""

    low_hz: float
    high_hz: float
    minimum_cycles: float
    unit: str
    status: Status
    power: float | None = None
    name: str | None = field(default=None, kw_only=True)
    support_tier: str | None = field(default=None, kw_only=True)
    peak: SpectralPeak = field(
        default=SpectralPeak(status=Status.NOT_REQUESTED), kw_only=True
    )
    cycles_at_lower_edge: float | None = None
    samples_per_cycle_at_upper_edge: float | None = None
    detail: str | None = field(default=None, kw_only=True)


@dataclass(frozen=True, slots=True)
class SpectrumResult:
    """Hann density on the selected stretch, with its native and grid support."""

    key: ObservationKey
    unit: str
    cadence_s: float | None
    detrend: Detrend
    status: Status
    segment: int | None = None
    sample_slice: tuple[int, int] | None = None
    observed_slices: tuple[tuple[int, int], ...] = ()
    n_native: int = 0
    n_grid: int = 0
    n_filled: int = 0
    unused_tail_s: float | None = None
    support_duration_s: float | None = None
    rule_versions: tuple[str, ...] = field(default=SPECTRAL_RULES, kw_only=True)
    target_high_hz: float | None = field(default=None, kw_only=True)
    n_inserted: int | None = None
    n_timestamp_adjusted: int | None = None
    window_coverage: float | None = None
    unanalyzed_duration_s: float | None = None
    native_duration_s: float | None = None
    nfft: int | None = None
    adaptive: SpectralPeak = field(
        default=SpectralPeak(status=Status.NOT_REQUESTED), kw_only=True
    )
    bands: tuple[BandPower, ...] = field(default=(), kw_only=True)
    relative_primary_power: float | None = field(default=None, kw_only=True)
    denominator_low_hz: float | None = field(default=None, kw_only=True)
    denominator_high_hz: float | None = field(default=None, kw_only=True)
    relative_primary_status: Status = field(default=Status.NOT_APPLICABLE, kw_only=True)
    _frequency: bytes = field(default=b"", repr=False)
    _density: bytes = field(default=b"", repr=False)
    detail: str | None = field(default=None, kw_only=True)

    @property
    def frequency_hz(self) -> Floats:
        """Return the regular evaluation frequencies from zero through Nyquist."""
        return np.frombuffer(self._frequency, dtype=np.float64)

    @property
    def psd(self) -> Floats:
        """Return one-sided power density in squared signal units per hertz."""
        return np.frombuffer(self._density, dtype=np.float64)

    @property
    def psd_unit(self) -> str:
        """Return the density unit for the selected correction."""
        return "1/Hz" if self.unit == "1" else f"{self.unit}^2/Hz"

    @property
    def bin_spacing_hz(self) -> float | None:
        """Return the spacing of the evaluated frequency bins."""
        if self.nfft is None or self.cadence_s is None:
            return None
        return (1 / self.cadence_s) / self.nfft

    @property
    def resolution_hz(self) -> float | None:
        """Return inverse grid duration, independent of zero padding."""
        return 1 / self.support_duration_s if self.support_duration_s else None

    @property
    def total_power(self) -> float | None:
        """Return the Hann-weighted mean square, including DC and Nyquist."""
        spacing = self.bin_spacing_hz
        if spacing is None or self.status != Status.OK:
            return None
        return float(np.sum(self.psd * spacing))

    def band_power(
        self, low_hz: float, high_hz: float, *, minimum_cycles: float = 2.0
    ) -> BandPower:
        """Integrate density over bin-cell overlap with an oscillatory band.

        Both edges are positive frequencies in hertz. A supported band can
        have zero power. A band beyond Nyquist or with too little duration
        has no reportable power.
        """
        if not isfinite(high_hz) or not 0 < low_hz < high_hz:
            raise ValueError("Supply increasing, positive, finite band edges in hertz.")
        if not isfinite(minimum_cycles) or minimum_cycles <= 0:
            raise ValueError("The minimum cycle count must be positive and finite.")
        unit = "1" if self.unit == "1" else f"{self.unit}^2"
        result = BandPower(
            low_hz, high_hz, minimum_cycles, unit, self.status, detail=self.detail
        )
        if (
            self.status != Status.OK
            or self.support_duration_s is None
            or self.cadence_s is None
        ):
            return result
        cycles = self.support_duration_s * low_hz
        result = replace(
            result,
            cycles_at_lower_edge=cycles,
            samples_per_cycle_at_upper_edge=(1 / self.cadence_s) / high_hz,
        )
        if high_hz > 0.5 / self.cadence_s or (
            self.target_high_hz is not None and high_hz > self.target_high_hz
        ):
            return replace(result, status=Status.BAND_EXCEEDS_NYQUIST)
        if cycles < minimum_cycles:
            return replace(result, status=Status.INSUFFICIENT_DURATION)
        return replace(result, power=self._integral(low_hz, high_hz))

    def _integral(self, low_hz: float, high_hz: float) -> float:
        frequencies = self.frequency_hz
        # Bound each bin by the midpoints to its neighbors, including a
        # partial endpoint cell when a band edge cuts across it.
        midpoints = frequencies[:-1] + np.diff(frequencies) / 2
        edges = np.r_[
            2 * frequencies[0] - midpoints[0],
            midpoints,
            frequencies[-1] + (frequencies[-1] - midpoints[-1]),
        ]
        widths = np.maximum(
            0.0, np.minimum(edges[1:], high_hz) - np.maximum(edges[:-1], low_hz)
        )
        return float(np.sum(widths * self.psd))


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
    settings: AnalysisSettings | None = None,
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
    cadence = observation.cadence_s
    result = SpectrumResult(
        observation.key, support.baseline.unit, cadence, detrend, support.status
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
    if cadence is None:
        return replace(result, status=Status.UNKNOWN_SAMPLING_INTERVAL)
    if len(indices) < 10:
        return replace(result, status=Status.TOO_FEW_SAMPLES)
    elapsed = times[indices] - times[indices[0]]
    with np.errstate(over="ignore"):
        intervals = elapsed[-1] / cadence
    if intervals >= np.iinfo(np.intp).max // np.dtype(
        np.float64
    ).itemsize or not np.isfinite(1 / cadence):
        return replace(
            result,
            status=Status.NUMERICAL_LIMIT,
            detail="The spectral grid exceeds a numerical limit.",
        )
    n_grid = int(np.floor(intervals + GRID_FLOOR_ATOL)) + 1
    result = replace(result, n_grid=n_grid)
    if n_grid < 10:
        return replace(
            result,
            status=Status.TOO_FEW_SAMPLES,
            detail=f"The spectral grid has {n_grid} points and needs 10.",
        )
    grid = np.arange(n_grid, dtype=float) * cadence
    resampled = np.interp(grid, elapsed, values[indices])
    right = np.searchsorted(elapsed, grid).clip(0, len(elapsed) - 1)
    left = np.maximum(right - 1, 0)
    nearest = np.minimum(np.abs(grid - elapsed[left]), np.abs(grid - elapsed[right]))
    n_resampled = int(np.count_nonzero(nearest > sampling_tolerance_s(cadence)))
    n_inserted = int(np.maximum(0, np.rint(np.diff(elapsed) / cadence) - 1).sum())
    window_duration = float(times[-1] - times[0])
    nfft = max(2048, 1 << (n_grid - 1).bit_length())
    result = replace(
        result,
        n_filled=n_resampled,
        n_inserted=n_inserted,
        n_timestamp_adjusted=max(0, n_resampled - n_inserted),
        window_coverage=min(1.0, float(grid[-1]) / window_duration),
        unanalyzed_duration_s=max(0.0, window_duration - float(grid[-1])),
        unused_tail_s=max(0.0, float(elapsed[-1] - grid[-1])),
        support_duration_s=float(grid[-1]),
        nfft=nfft,
    )
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        frequencies, density = periodogram(
            _detrended(resampled, detrend),
            fs=1 / cadence,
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


def _peak(
    spectrum: SpectrumResult, low: float, high: float, *, adaptive: bool = False
) -> SpectralPeak:
    result = SpectralPeak(status=Status.OK, low_hz=low, high_hz=high)
    if low >= high:
        return replace(result, status=Status.EMPTY_SEARCH_RANGE)
    f = spectrum.frequency_hz
    mask = (low <= f) & (f <= high)
    density = spectrum.psd[mask]
    result = replace(result, power=spectrum._integral(low, high))
    if not density.size:
        return replace(
            result,
            status=Status.ZERO_POWER if adaptive else Status.NO_FREQUENCIES_IN_BAND,
        )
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
    interval = spectrum.cadence_s
    target = spec.target_hz
    target_high = target[1] if target else (0.5 / interval if interval else 0.0)
    spectrum = replace(spectrum, target_high_hz=target[1] if target else None)
    peak = SpectralPeak(status=spectrum.status)
    if spectrum.status == Status.OK:
        assert spectrum.support_duration_s is not None
        assert spectrum.native_duration_s is not None
        assert interval is not None
        duration = min(spectrum.support_duration_s, spectrum.native_duration_s)
        low = max(target[0] if target else 0.0, spec.minimum_cycles / duration)
        high = min(target_high, 1 / (spec.minimum_samples_per_cycle * interval))
        peak = _peak(spectrum, low, high, adaptive=True)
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
