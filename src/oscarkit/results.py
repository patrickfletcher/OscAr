"""Availability and native records returned by the detector steps."""

from __future__ import annotations

from dataclasses import dataclass
from enum import StrEnum
from typing import TYPE_CHECKING, Literal, Self

import numpy as np

from oscarkit.model import ObservationKey
from oscarkit.settings import AnalysisSettings

if TYPE_CHECKING:
    from oscarkit._filters import FilterGrid
    from oscarkit._summaries import DetectorSummary
    from oscarkit._support import ExcludedSpan

type Detector = Literal["peak", "plateau"]
type Crossing = Literal["up", "down"]
type EventKind = Literal["minimum", "maximum", "up", "down"]
type State = Literal["high", "low", "unknown"]

__all__ = [
    "Crossing",
    "Detector",
    "DetectorCycle",
    "DetectorEvent",
    "DetectorResult",
    "DetectorSegment",
    "EdgeTiming",
    "EventKind",
    "PreparedSegment",
    "State",
    "StateInterval",
    "Status",
    "TimingInterval",
]


class Status(StrEnum):
    """A measurement's availability, with a stable string value for exports."""

    OK = "ok", "The measurement is available."
    NO_SAMPLES = "no_samples", "There are no usable samples."
    TOO_FEW_SAMPLES = "too_few_samples", "Too few samples support this calculation."
    MISSING_INPUT = "missing_input", "A required input is missing."
    ALL_EXCLUDED = "all_excluded", "Sample exclusions cover the whole window."
    UNKNOWN_SAMPLING_INTERVAL = (
        "unknown_sampling_interval",
        "The recording's sampling interval is unknown.",
    )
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
        "No frequency bin lies in the band.",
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
    NO_STATE_SUPPORT = "no_state_support", "There is no known high or low duration."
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
    period_supported: bool | None = None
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
        return "guided" if self.guide_status == Status.OK else "fixed"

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
    settings: AnalysisSettings
    status: Status
    segments: tuple[DetectorSegment, ...]
    reference_segment: int | None
    timing: EdgeTiming
    analyzed_duration_s: float | None
    excluded_spans: tuple[ExcludedSpan, ...]
    rule_versions: tuple[str, ...]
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
