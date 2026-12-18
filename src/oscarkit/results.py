"""Statuses and every public record that a calculation returns."""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from enum import StrEnum
from math import isfinite
from typing import Literal, Self

import numpy as np
from numpy.typing import NDArray

from oscarkit.model import Observation, ObservationKey
from oscarkit.settings import ReadoutSettings

type Floats = NDArray[np.float64]
type Indices = NDArray[np.intp]
type Detrend = Literal["none", "constant", "linear"]
type Detector = Literal["peak", "plateau"]
type Crossing = Literal["up", "down"]
type EventKind = Literal["minimum", "maximum", "up", "down"]
type State = Literal["high", "low", "unknown"]

__all__ = [
    "Agreement",
    "AnalysisSupport",
    "BandPower",
    "BaselinePiece",
    "BaselineResult",
    "Crossing",
    "Detector",
    "DetectorCycle",
    "DetectorEvent",
    "DetectorResult",
    "DetectorSegment",
    "DetectorSummary",
    "EdgeTiming",
    "EventKind",
    "ExcludedSpan",
    "FilterGrid",
    "HarmonicError",
    "ObservationResult",
    "PreparedDetectorInput",
    "PreparedSegment",
    "SampleSummary",
    "SpectralPeak",
    "SpectrumResult",
    "State",
    "StateInterval",
    "StateSummary",
    "Status",
    "SupportSegment",
    "TimingInterval",
]


class Status(StrEnum):
    """A measurement's availability, with a stable string value for exports."""

    OK = "ok", "The measurement is available."
    NO_SAMPLES = "no_samples", "There are no usable samples."
    TOO_FEW_SAMPLES = "too_few_samples", "Too few samples support this calculation."
    MISSING_INPUT = "missing_input", "A required input is missing."
    ALL_EXCLUDED = "all_excluded", "Sample exclusions cover the whole window."
    GAP_EXCEEDS_LIMIT = "gap_exceeds_limit", "A gap exceeds the interpolation limit."
    INSUFFICIENT_DURATION = (
        "insufficient_duration",
        "The observed duration is too short.",
    )
    BAND_EXCEEDS_NYQUIST = (
        "band_exceeds_nyquist",
        "The band exceeds the sampling limit.",
    )
    EMPTY_SEARCH_RANGE = "empty_search_range", "No supported frequency range remains."
    NO_FREQUENCIES_IN_BAND = (
        "no_frequencies_in_band",
        "No frequency bin lies in the band or search range.",
    )
    FLAT_SPECTRUM = "flat_spectrum", "Power is flat across the search range."
    ZERO_POWER = "zero_power", "Power in the search range is zero or negligible."
    TIED_MAXIMUM = "tied_maximum", "Several frequency bins share the maximum power."
    BELOW_MINIMUM_RANGE = (
        "below_minimum_range",
        "The signal range is at or below its minimum.",
    )
    NO_COMPLETE_CYCLES = "no_complete_cycles", "There are no complete cycles."
    TOO_FEW_CYCLES = (
        "too_few_cycles",
        "Too few complete cycles support this measurement.",
    )
    NO_CROSSINGS = "no_crossings", "There are no usable crossings."
    TOO_FEW_INTERVALS = (
        "too_few_intervals",
        "Too few intervals support this measurement.",
    )
    NO_STATE_SUPPORT = "no_state_support", "No time lies in a known high or low state."
    NO_COMPLETE_STATES = (
        "no_complete_states",
        "There are no complete states of this kind.",
    )
    ZERO_DENOMINATOR = "zero_denominator", "The divisor is zero or too close to zero."
    CROSSES_EXCLUSION = (
        "crosses_exclusion",
        "An excluded span interrupts this measurement.",
    )
    SEPARATE_CYCLE_RUNS = "separate_cycle_runs", "A break separates the two cycles."
    FILTER_UNSUPPORTED = "filter_unsupported", "The filter cannot run on these samples."
    FIT_FAILED = "fit_failed", "The baseline fit failed."
    NUMERICAL_LIMIT = "numerical_limit", "The grid or result exceeds a numerical limit."
    NOT_APPLICABLE = "not_applicable", "This measurement does not apply here."
    NOT_REQUESTED = "not_requested", "The settings did not request this measurement."
    UPSTREAM_UNAVAILABLE = (
        "upstream_unavailable",
        "An earlier calculation is unavailable.",
    )
    EXCLUDED = "excluded", "A curation decision excluded this observation."
    ERROR = "error", "The calculation raised an unexpected error."

    _description: str

    def __new__(cls, value: str, description: str) -> Self:
        """Associate the export code with its description."""
        member = str.__new__(cls, value)
        member._value_ = value
        member._description = description
        return member

    @property
    def description(self) -> str:
        """Return the meaning of this status for a reader."""
        return self._description


@dataclass(frozen=True, slots=True, kw_only=True)
class DetectorEvent:
    """An extremum or crossing located by its native sample and time in seconds."""

    detector: Detector
    kind: EventKind
    segment: int
    sample: int
    time_s: float
    value: float
    confirmed_s: float | None
    censored: bool = False
    threshold: float | None = None
    cycle: int | None = None


@dataclass(frozen=True, slots=True, kw_only=True)
class DetectorCycle:
    """One complete cycle, its landmarks, levels and slopes in signal units/s."""

    detector: Detector
    segment: int
    cycle: int
    start_s: float
    end_s: float
    peak_s: float
    peak_value: float
    trough_level: float
    amplitude: float
    up_s: float | None
    down_s: float | None
    max_slope: float
    min_slope: float
    status: Status = Status.OK
    down_to_up_s: float | None = None
    down_to_up_status: Status = Status.TOO_FEW_INTERVALS

    @property
    def trough_to_trough_s(self) -> float | None:
        """Return the duration between the two bounding minima of a peak cycle."""
        return self.end_s - self.start_s if self.detector == "peak" else None

    @property
    def up_to_up_s(self) -> float | None:
        """Return the duration between the two bounding rises of a plateau cycle."""
        return self.end_s - self.start_s if self.detector == "plateau" else None

    @property
    def up_to_down_s(self) -> float | None:
        """Return the time between the cycle's upward and downward crossings."""
        if self.up_s is None or self.down_s is None:
            return None
        return self.down_s - self.up_s

    @property
    def up_to_down_fraction(self) -> float | None:
        """Return the crossing span as a fraction of the cycle's duration."""
        span = self.up_to_down_s
        return None if span is None else span / (self.end_s - self.start_s)

    @property
    def outside_span_s(self) -> float | None:
        """Return the time inside a peak cycle on either side of its span."""
        span = self.up_to_down_s
        if self.detector == "peak" and span is not None:
            return (self.end_s - self.start_s) - span
        return None


@dataclass(frozen=True, slots=True, kw_only=True)
class StateInterval:
    """A high, low or unknown plateau state on one side of any exclusion."""

    segment: int
    state: State
    start_s: float
    end_s: float
    left_censored: bool
    right_censored: bool


@dataclass(frozen=True, slots=True, kw_only=True)
class TimingInterval:
    """Two successive cycles' crossings and the availability of their interval."""

    detector: Detector
    crossing: Crossing
    segment: int
    first_cycle: int
    second_cycle: int
    start_s: float | None
    end_s: float | None
    status: Status

    first_peak_s: float
    second_peak_s: float

    @property
    def duration_s(self) -> float | None:
        """Return the interval for connected cycles with both crossings."""
        if (
            self.status == Status.OK
            and self.start_s is not None
            and self.end_s is not None
        ):
            return self.end_s - self.start_s
        return None


@dataclass(frozen=True, slots=True, kw_only=True)
class IntervalStatistics:
    """Counts and duration statistics for one pair of named landmarks."""

    status: Status
    spread_status: Status
    n: int | None = None
    mean_s: float | None = None
    sd_s: float | None = None
    cv: float | None = None


@dataclass(frozen=True, slots=True, kw_only=True)
class EdgeTiming:
    """Timing from the steeper crossing direction across the selected cycles."""

    status: Status
    crossing: Crossing | None = None
    n_intervals: int | None = None
    longest_run: int | None = None
    crossing_to_crossing_mean_s: float | None = None
    enough_adjacent_intervals: bool | None = None
    intervals: tuple[TimingInterval, ...] = ()

    up_to_up: IntervalStatistics | None = None
    down_to_down: IntervalStatistics | None = None
    crossing_to_crossing_sd_s: float | None = None
    crossing_to_crossing_cv: float | None = None
    median_up_slope: float | None = None
    median_down_slope: float | None = None
    n_slope_cycles: int | None = None
    frequency_in_search: bool | None = None

    @property
    def spread_status(self) -> Status:
        """Return the availability of the selected interval SD and CV."""
        if self.n_intervals is None:
            return self.status
        return Status.OK if self.n_intervals >= 2 else Status.TOO_FEW_INTERVALS

    @property
    def frequency_hz(self) -> float | None:
        """Return the reciprocal of the measured mean crossing interval."""
        mean = self.crossing_to_crossing_mean_s
        return None if mean is None else 1.0 / mean


@dataclass(frozen=True, slots=True, kw_only=True)
class PreparedSegment:
    """Native half-open bounds and retained runs of one detector input segment."""

    segment: int
    start: int
    stop: int
    start_s: float
    end_s: float
    runs: tuple[tuple[int, int], ...]
    status: Status
    analyzed_duration_s: float | None
    filter_grid: FilterGrid | None
    cutoff_hz: float | None = None
    guide_status: Status = Status.NOT_REQUESTED
    search_range_hz: tuple[float, float] | None = None

    @property
    def smoothing(self) -> str:
        """Return the applied smoothing mode, or the filter failure status."""
        if self.filter_grid is None:
            return "off"
        if self.filter_grid.status != Status.OK:
            return self.filter_grid.status.value
        return "spectrum_guided" if self.guide_status == Status.OK else "fixed"

    @property
    def sample_slice(self) -> tuple[int, int]:
        """Return the half-open native range encompassing all retained runs."""
        return self.start, self.stop


@dataclass(frozen=True, slots=True, kw_only=True)
class DetectorSegment(PreparedSegment):
    """One measured segment with its resolved thresholds and detector records."""

    timing: EdgeTiming
    lower: float | None = None
    upper: float | None = None
    reversal_threshold: float | None = None
    up_threshold: float | None = None
    down_threshold: float | None = None
    initial_state: State | None = None
    events: tuple[DetectorEvent, ...] = ()
    cycles: tuple[DetectorCycle, ...] = ()
    rejected_cycles: tuple[DetectorCycle, ...] = ()
    states: tuple[StateInterval, ...] = ()
    extrema: tuple[DetectorEvent, ...] = ()


@dataclass(frozen=True, slots=True, kw_only=True)
class DetectorResult:
    """Records of one detector, with measurements pooled over analyzed segments."""

    detector: Detector
    key: ObservationKey
    unit: str
    sampling_interval_s: float | None
    settings: ReadoutSettings
    status: Status
    segments: tuple[DetectorSegment, ...]
    reference_segment: int | None
    timing: EdgeTiming
    analyzed_duration_s: float | None
    excluded_spans: tuple[ExcludedSpan, ...]
    summary: DetectorSummary

    @property
    def sample_slice(self) -> tuple[int, int] | None:
        """Return the half-open native bounds of the reference segment."""
        if self.reference_segment is None:
            return None
        return self.segments[self.reference_segment].sample_slice

    @property
    def events(self) -> tuple[DetectorEvent, ...]:
        """Return detector events in acquisition order."""
        return tuple(e for s in self.segments for e in s.events)

    @property
    def cycles(self) -> tuple[DetectorCycle, ...]:
        """Return complete cycles accepted for measurement."""
        return tuple(c for s in self.segments for c in s.cycles)

    @property
    def states(self) -> tuple[StateInterval, ...]:
        """Return plateau states clipped to observed time."""
        return tuple(state for s in self.segments for state in s.states)

    @property
    def extrema(self) -> tuple[DetectorEvent, ...]:
        """Return supplementary plateau cycle extrema, separate from event counts."""
        return tuple(e for s in self.segments for e in s.extrema)

    @property
    def n_events(self) -> int | None:
        """Return the event count when at least one segment could be analyzed."""
        return (
            None
            if self.analyzed_duration_s is None
            else sum(len(s.events) for s in self.segments)
        )

    @property
    def n_cycles(self) -> int | None:
        """Return the count of accepted complete cycles."""
        return (
            None
            if self.analyzed_duration_s is None
            else sum(len(s.cycles) for s in self.segments)
        )

    @property
    def n_unanalyzed_segments(self) -> int | None:
        """Count selected segments omitted from the available measurements."""
        if self.analyzed_duration_s is None:
            return None
        return sum(s.analyzed_duration_s is None for s in self.segments)

    @property
    def amplitude_mean(self) -> float | None:
        """Return mean cycle amplitude in the detector signal's units."""
        values = [c.amplitude for c in self.cycles]
        return float(np.mean(values)) if values else None

    @property
    def trough_to_trough_mean_s(self) -> float | None:
        """Return the mean time between the bounding minima of peak cycles."""
        values = [v for c in self.cycles if (v := c.trough_to_trough_s) is not None]
        return float(np.mean(values)) if values else None

    @property
    def up_to_down_fraction_mean(self) -> float | None:
        """Return the mean fraction of a cycle between its up and down crossings."""
        values = [v for c in self.cycles if (v := c.up_to_down_fraction) is not None]
        return float(np.mean(values)) if values else None

    @property
    def cycle_status(self) -> Status:
        """Return availability for measurements requiring one complete cycle."""
        if self.analyzed_duration_s is None:
            return self.status
        return Status.OK if self.cycles else Status.NO_COMPLETE_CYCLES

    @property
    def span_status(self) -> Status:
        """Return availability for the time between a cycle's two crossings."""
        if self.analyzed_duration_s is None:
            return self.status
        if self.detector == "plateau":
            return self.cycle_status
        return (
            Status.OK
            if self.up_to_down_fraction_mean is not None
            else Status.NO_CROSSINGS
        )


@dataclass(frozen=True, slots=True, kw_only=True)
class ExcludedSpan:
    """An excluded run and its neighboring times on the original recording."""

    first_excluded: int
    last_excluded: int
    start_s: float
    end_s: float
    bridgeable: bool

    def overlaps(self, start_s: float, end_s: float) -> bool:
        """Test for overlap with the interior of a cycle or state."""
        return start_s < self.end_s and end_s > self.start_s


@dataclass(frozen=True, slots=True)
class FilterGrid:
    """The grid used to smooth one selected segment for the detectors."""

    status: Status
    n_grid: int = 0
    interval_s: float | None = None
    detail: str | None = field(default=None, kw_only=True)


@dataclass(frozen=True, slots=True)
class BaselinePiece:
    """One fit on retained samples within a half-open range of source indices.

    Polynomial coefficients (the anchor for a filtered fit) are in descending
    powers of (time_s - center_s) / scale_s.
    The fitted baseline and the root mean square residual use the input units.
    """

    sample_slice: tuple[int, int]
    n_support: int
    status: Status
    center_s: float | None = None
    scale_s: float | None = None
    coefficients: tuple[float, ...] = ()
    rmse: float | None = None
    grid_interval_s: float | None = None
    n_grid: int | None = None
    unused_tail_s: float | None = None
    anchor_rmse: float | None = None
    max_observed_gap_s: float | None = None
    max_chord_deviation: float | None = None
    min_abs_level: float | None = None
    detail: str | None = field(default=None, kw_only=True)


@dataclass(frozen=True, slots=True)
class BaselineResult:
    """The fitted baseline, measured signal, fit support and unavailable samples."""

    status: Status
    unit: str
    pieces: tuple[BaselinePiece, ...]
    n_unfitted: int
    n_zero_denominator: int
    _fitted: bytes | None = field(repr=False)
    _corrected: bytes = field(repr=False)

    @property
    def fitted(self) -> Floats | None:
        """Return the fitted baseline in source units at retained samples."""
        return None if self._fitted is None else np.frombuffer(self._fitted, np.float64)

    @property
    def corrected(self) -> Floats:
        """Return the measured signal, with unavailable native samples marked NaN."""
        return np.frombuffer(self._corrected, dtype=np.float64)


@dataclass(frozen=True, slots=True, kw_only=True)
class SupportSegment:
    """A measured segment and its retained native sample ranges."""

    runs: tuple[tuple[int, int], ...]
    start_s: float
    end_s: float
    observed_duration_s: float

    def indices(self, offset: int) -> Indices:
        """Return indices relative to the observation start."""
        return np.concatenate(
            [np.arange(a - offset, b - offset, dtype=np.intp) for a, b in self.runs]
        )


@dataclass(frozen=True, slots=True, kw_only=True)
class AnalysisSupport:
    """Native support before detector filtering and policy selection."""

    observation: Observation
    settings: ReadoutSettings
    baseline: BaselineResult
    status: Status
    segments: tuple[SupportSegment, ...]
    reference_segment: int | None
    excluded_spans: tuple[ExcludedSpan, ...]
    n_segments: int
    n_usable: int
    n_selected: int
    n_excluded: int

    @property
    def observed_duration_s(self) -> float | None:
        """Sum observed time within the selected runs, leaving out all gaps."""
        return (
            sum(s.observed_duration_s for s in self.segments) if self.segments else None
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
    """Hann density on the selected segment, with its native and grid support."""

    key: ObservationKey
    unit: str
    sampling_interval_s: float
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
        if self.nfft is None:
            return None
        return (1 / self.sampling_interval_s) / self.nfft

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
        if self.status != Status.OK or self.support_duration_s is None:
            return result
        cycles = self.support_duration_s * low_hz
        result = replace(
            result,
            cycles_at_lower_edge=cycles,
            samples_per_cycle_at_upper_edge=(1 / self.sampling_interval_s) / high_hz,
        )
        if high_hz > 0.5 / self.sampling_interval_s or (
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


@dataclass(frozen=True, slots=True, kw_only=True)
class StateSummary:
    """Plateau occupancy and complete-state widths have independent support."""

    occupancy_status: Status
    bounds_status: Status
    high_width_status: Status
    low_width_status: Status
    high_state_occupancy: float | None = None
    high_state_occupancy_lower: float | None = None
    high_state_occupancy_upper: float | None = None
    known_duration_s: float | None = None
    unknown_duration_s: float | None = None
    n_complete_high: int | None = None
    n_complete_low: int | None = None
    high_width_mean_s: float | None = None
    low_width_mean_s: float | None = None


@dataclass(frozen=True, slots=True, kw_only=True)
class DetectorSummary:
    """Pooled measurements of accepted cycles, with each landmark identified."""

    trough_to_trough: IntervalStatistics
    cycle_up_to_up: IntervalStatistics
    span_status: Status
    down_to_up_status: Status
    n_up_to_down: int | None
    n_down_to_up: int | None
    up_to_down_mean_s: float | None
    down_to_up_mean_s: float | None
    outside_span_mean_s: float | None
    up_to_down_fraction_weighted: float | None
    amplitude_median: float | None
    max_slope_mean: float | None
    min_slope_mean: float | None
    states: StateSummary
    n_rejected_cycles: int | None
    n_analyzed_segments: int | None
    n_maximum: int | None
    n_minimum: int | None
    n_up: int | None
    n_down: int | None


@dataclass(frozen=True, slots=True, kw_only=True)
class SampleSummary:
    """Sample accounting and levels across the window and on its reference segment."""

    raw_status: Status
    corrected_status: Status
    baseline_status: Status
    sampling_status: Status
    n_samples: int
    n_missing: int
    n_excluded_finite: int
    n_observed: int
    missing_fraction: float | None
    duration_s: float | None
    median_step_s: float | None
    largest_step_s: float | None
    max_step_deviation_s: float | None
    n_irregular_steps: int | None
    raw_start: float | None
    raw_end: float | None
    raw_mean: float | None
    raw_median: float | None
    baseline_mean: float | None
    baseline_min: float | None
    baseline_max: float | None
    baseline_rmse: float | None
    n_fit_support: int | None
    spread_p99_p1: float | None
    spread_p95_p5: float | None
    spread_p75_p25: float | None
    signal_range: float | None
    reference_spread_p95_p5: float | None
    reference_rms_variation: float | None


@dataclass(frozen=True, slots=True, kw_only=True)
class PreparedDetectorInput:
    """Corrected and optionally filtered samples on the observation's native clock."""

    support: AnalysisSupport
    spectrum: SpectrumResult
    segments: tuple[PreparedSegment, ...]
    status: Status
    _values: bytes = field(repr=False)

    @property
    def observation(self) -> Observation:
        """Return the native input."""
        return self.support.observation

    @property
    def settings(self) -> ReadoutSettings:
        """Return the settings the input was prepared with."""
        return self.support.settings

    @property
    def baseline(self) -> BaselineResult:
        """Return the baseline that corrected the input."""
        return self.support.baseline

    @property
    def reference_segment(self) -> int | None:
        """Return the index of the reference segment."""
        return self.support.reference_segment

    @property
    def excluded_spans(self) -> tuple[ExcludedSpan, ...]:
        """Return every excluded span in the observation."""
        return self.support.excluded_spans

    @property
    def values(self) -> Floats:
        """Return read-only detector input, with NaN outside prepared support."""
        return np.frombuffer(self._values, dtype=np.float64)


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


@dataclass(frozen=True, slots=True, kw_only=True)
class ObservationResult:
    """The prepared observation and both detectors' measurements."""

    prepared: PreparedDetectorInput
    peak: DetectorResult
    plateau: DetectorResult
    samples: SampleSummary
    peak_agreement: Agreement
    plateau_agreement: Agreement
    detector_difference_cells: float | None

    def features(self) -> dict[str, str | float | int | bool | None]:
        """Return the same scalar feature row that a standalone export writes."""
        from oscarkit._columns import features

        return features(self)

    @property
    def support(self) -> AnalysisSupport:
        """Return the selected support shared by every method."""
        return self.prepared.support

    @property
    def spectrum(self) -> SpectrumResult:
        """Return the unsmoothed reference spectrum."""
        return self.prepared.spectrum

    @property
    def observation(self) -> Observation:
        """Return the native input and its recording identity."""
        return self.prepared.observation

    @property
    def settings(self) -> ReadoutSettings:
        """Return the settings supplied to the calculation."""
        return self.prepared.settings

    @property
    def baseline(self) -> BaselineResult:
        """Return the baseline used to prepare detector input."""
        return self.prepared.baseline

    @property
    def baseline_level(self) -> float | None:
        """Return the fitted level when one constant was fitted."""
        pieces = self.baseline.pieces
        if len(pieces) == 1 and len(pieces[0].coefficients) == 1:
            return pieces[0].coefficients[0]
        return None
