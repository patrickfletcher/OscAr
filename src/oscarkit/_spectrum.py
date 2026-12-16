"""A one-sided Hann power spectral density on one retained stretch."""

from dataclasses import dataclass, field, replace
from math import isfinite
from typing import Literal

import numpy as np
from numpy.typing import NDArray

from oscarkit._baseline import fit_trend
from oscarkit._rules import GRID_FLOOR_ATOL, sampling_tolerance_s
from oscarkit._support import contiguous_runs, measured_blocks, observed_blocks
from oscarkit.model import Observation, ObservationKey
from oscarkit.results import Status
from oscarkit.settings import AnalysisSettings

type Floats = NDArray[np.float64]
type Detrend = Literal["none", "constant", "linear"]
_DEFAULT_SETTINGS = AnalysisSettings()


@dataclass(frozen=True, slots=True)
class BandPower:
    """Power in a requested band, and the duration and sampling that support it."""

    low_hz: float
    high_hz: float
    minimum_cycles: float
    unit: str
    status: Status
    power: float | None = None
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
    nfft: int | None = None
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
        frequencies = self.frequency_hz
        if high_hz > 0.5 / self.cadence_s:
            return replace(result, status=Status.BAND_EXCEEDS_NYQUIST)
        if cycles < minimum_cycles:
            return replace(result, status=Status.INSUFFICIENT_DURATION)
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
        return replace(result, power=float(np.sum(widths * self.psd)))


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
    observation: Observation,
    settings: AnalysisSettings = _DEFAULT_SETTINGS,
    *,
    detrend: Detrend = "constant",
    segment: int | None = None,
) -> SpectrumResult:
    """Measure the Hann power spectrum without running an event detector.

    By default use the longest measured stretch, choosing the earliest tie.
    With all segments selected, pass their zero-based index to inspect one.
    The grid starts at the first retained sample and uses the recording cadence.
    Ten retained samples and ten grid points are required.
    """
    from scipy.signal import periodogram  # type: ignore[import-untyped]

    if detrend not in ("none", "constant", "linear"):
        raise ValueError("Choose none, constant or linear for spectral detrending.")
    if segment is not None and (type(segment) is not int or segment < 0):
        raise ValueError("Choose a nonnegative measured segment index.")
    baseline = fit_trend(
        observation,
        settings.resolved_baseline,
        max_gap_intervals=settings.max_gap_intervals,
        bridge_max_s=settings.bridge_max_s,
    )
    values = baseline.corrected
    blocks, _ = observed_blocks(
        observation, values, settings.max_gap_intervals, settings.bridge_max_s
    )
    cadence = observation.cadence_s
    result = SpectrumResult(
        observation.key, baseline.unit, cadence, detrend, baseline.status
    )
    if not blocks:
        if baseline.n_untrended or baseline.n_zero_denominator:
            return replace(
                result,
                status=Status.UPSTREAM_UNAVAILABLE,
                detail=baseline.status.description,
            )
        return result
    times = observation.time_s
    blocks, reference = measured_blocks(times, blocks, settings.support)
    selected = reference if segment is None else segment
    if selected >= len(blocks):
        raise ValueError("The requested segment is outside the measured stretches.")
    indices = blocks[selected]
    native = indices + observation.sample_offset
    result = replace(
        result,
        segment=selected,
        n_native=len(native),
        sample_slice=(int(native[0]), int(native[-1]) + 1),
        observed_slices=tuple(
            (int(run[0]), int(run[-1]) + 1) for run in contiguous_runs(native)
        ),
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
    nfft = max(2048, 1 << (n_grid - 1).bit_length())
    result = replace(
        result,
        n_filled=int(np.count_nonzero(nearest > sampling_tolerance_s(cadence))),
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
