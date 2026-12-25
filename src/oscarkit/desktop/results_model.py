"""Read-only, scalar projections of the same planned observations as export."""

from collections import defaultdict
from collections.abc import Callable, Iterable, Iterator, Mapping
from dataclasses import dataclass
from enum import StrEnum
from types import MappingProxyType

from oscarkit import Draft, settings_identity
from oscarkit.model import ObservationKey
from oscarkit.results import (
    Agreement,
    DetectorResult,
    IntervalStatistics,
    ObservationResult,
    SampleSummary,
    SpectralPeak,
    StateSummary,
    Status,
)

from .availability import interval_reason
from .cohort import known_value
from .feature_sets import CROSSINGS, Feature


class Outcome(StrEnum):
    """Disjoint parts of the planned observation count."""

    EXCLUDED = "Excluded"
    FAILED = "Failed"
    UNAVAILABLE = "Unavailable"
    AVAILABLE = "Available"


@dataclass(frozen=True, slots=True, kw_only=True)
class Scope:
    """Measure one readout and one level of the ROI hierarchy on demand."""

    readout: str
    children: bool


@dataclass(frozen=True, slots=True, kw_only=True)
class Interval:
    """Keep an available mean even when its adjacent run is short."""

    mean_s: float | None
    cycles: int | None
    intervals: int | None
    longest: int | None
    enough: bool | None
    reason: str
    analyzed_s: float | None
    rejected: int | None


def _interval(result: ObservationResult, detector: DetectorResult) -> Interval:
    timing = detector.timing
    mean = timing.crossing_to_crossing_mean_s
    return Interval(
        mean_s=mean,
        cycles=detector.n_cycles,
        intervals=timing.n_intervals,
        longest=timing.longest_run,
        enough=timing.enough_adjacent_intervals,
        reason=interval_reason(result, detector) if mean is None else "",
        analyzed_s=detector.analyzed_duration_s,
        rejected=detector.summary.n_rejected_cycles,
    )


@dataclass(frozen=True, slots=True, kw_only=True)
class Reference:
    """Retain the basis for a harmonic comparison without caching spectral arrays."""

    power: float | None
    peak: SpectralPeak
    peak_agreement: Agreement
    plateau_agreement: Agreement
    duration_s: float | None
    native_duration_s: float | None
    coverage: float | None
    resolution_hz: float | None
    native: int
    grid: int
    inserted: int | None
    adjusted: int | None
    step_s: float
    detrend: str
    guide_status: Status
    cutoff_hz: float | None
    filter_status: Status
    tolerance: float

    @property
    def guided(self) -> bool:
        """Whether the spectrum actually guided smoothing on this segment."""
        return (
            self.guide_status == Status.OK
            and self.cutoff_hz is not None
            and self.filter_status == Status.OK
        )

    def agreement(self, feature: Feature) -> Agreement:
        """Use the timing of the reference segment even under all_segments."""
        if feature is Feature.REFERENCE_PEAK:
            return self.peak_agreement
        if feature is Feature.REFERENCE_PLATEAU:
            return self.plateau_agreement
        raise ValueError("Choose a reference interval.")


def _reference(result: ObservationResult) -> Reference:
    spec = result.spectrum
    segment = (
        result.prepared.segments[spec.segment] if spec.segment is not None else None
    )
    return Reference(
        power=spec.total_power,
        peak=spec.adaptive,
        peak_agreement=result.peak_agreement,
        plateau_agreement=result.plateau_agreement,
        duration_s=spec.support_duration_s,
        native_duration_s=spec.native_duration_s,
        coverage=spec.window_coverage,
        resolution_hz=spec.resolution_hz,
        native=spec.n_native,
        grid=spec.n_grid,
        inserted=spec.n_inserted,
        adjusted=spec.n_timestamp_adjusted,
        step_s=spec.sampling_interval_s,
        detrend=spec.detrend,
        guide_status=segment.guide_status if segment else Status.NOT_REQUESTED,
        cutoff_hz=segment.cutoff_hz if segment else None,
        filter_status=(
            segment.filter_grid.status
            if segment and segment.filter_grid
            else Status.NOT_REQUESTED
        ),
        tolerance=result.settings.agreement.half_cells,
    )


@dataclass(frozen=True, slots=True, kw_only=True)
class Measurement:
    """Keep general diagnostics independent of either detector's availability."""

    peak: Interval
    plateau: Interval
    amplitude: float | None
    cycle_status: Status
    trough: IntervalStatistics
    states: StateSummary
    fraction: float | None
    span_status: Status
    reference: Reference
    samples: SampleSummary
    raw_unit: str
    unit: str
    segments: int
    usable: int
    selected: int
    excluded: int
    observed_s: float | None
    support: Status
    baseline: Status
    unfitted: int
    zero_denominator: int
    spectrum: Status

    def reading(self, feature: Feature) -> tuple[float | None, str]:
        """Pair each returned scalar with its own reason when missing."""
        s = self.samples
        match feature:
            case Feature.RAW_MEAN:
                value, status = s.raw_mean, s.raw_status
            case Feature.RAW_MEDIAN:
                value, status = s.raw_median, s.raw_status
            case Feature.SPREAD:
                value, status = s.spread_p95_p5, s.corrected_status
            case Feature.RANGE:
                value, status = s.signal_range, s.corrected_status
            case Feature.PEAK_INTERVAL:
                return self.peak.mean_s, self.peak.reason
            case Feature.PLATEAU_INTERVAL:
                return self.plateau.mean_s, self.plateau.reason
            case Feature.AMPLITUDE:
                value, status = self.amplitude, self.cycle_status
            case Feature.TROUGH:
                value, status = self.trough.mean_s, self.trough.status
            case Feature.OCCUPANCY:
                value = self.states.high_state_occupancy
                status = self.states.occupancy_status
            case Feature.FRACTION:
                value, status = self.fraction, self.span_status
            case Feature.POWER:
                value, status = self.reference.power, self.spectrum
            case Feature.PERIOD:
                peak = self.reference.peak
                value, status = peak.spectral_period_s, peak.status
            case Feature.REFERENCE_PEAK | Feature.REFERENCE_PLATEAU:
                agreement = self.reference.agreement(feature)
                value = agreement.reference_crossing_to_crossing_mean_s
                status = agreement.status
        if value is not None:
            return value, ""
        if status == Status.UPSTREAM_UNAVAILABLE and self.baseline not in (
            Status.OK,
            Status.NOT_REQUESTED,
        ):
            status = self.baseline
        return None, status.description


@dataclass(frozen=True, slots=True, kw_only=True)
class ResultRow:
    """One planned observation, including exclusions and failed measurements."""

    key: ObservationKey
    condition: str | None
    parent: str | None
    metadata: tuple[tuple[str, str], ...]
    settings_id: str
    measurement: Measurement | None
    scopes: tuple[tuple[str, str], ...] = ()
    failure: str = ""

    def interval(self, feature: Feature) -> Interval | None:
        """Return the selected detector's values when measurement ran."""
        if self.measurement is None or feature not in CROSSINGS:
            return None
        return (
            self.measurement.peak
            if feature is Feature.PEAK_INTERVAL
            else self.measurement.plateau
        )

    def value(self, feature: Feature) -> float | None:
        """Use the same full-precision value for counting, sorting and plotting."""
        if self.measurement is None:
            return None
        return self.measurement.reading(feature)[0]

    def outcome(self, feature: Feature) -> Outcome:
        """Distinguish a missing value from a failed or excluded observation."""
        if self.scopes:
            return Outcome.EXCLUDED
        if self.measurement is None:
            return Outcome.FAILED
        # A failed correction can leave a raw mean, including a measured zero.
        return Outcome.UNAVAILABLE if self.value(feature) is None else Outcome.AVAILABLE

    def meets_minimum(self, feature: Feature) -> bool:
        """Use the returned flag without imposing a second threshold."""
        interval = self.interval(feature)
        return bool(interval and interval.mean_s is not None and interval.enough)

    def unit(self, field: str | None) -> str | tuple[str, str] | None:
        """Keep repeated ROI names distinct across recordings."""
        if field is None:
            return self.key.recording_id, self.key.roi_id
        return known_value(dict(self.metadata).get(field, ""))


def observations(draft: Draft, scope: Scope) -> Iterator[ResultRow]:
    """Project the opened saved revision without retaining any trace arrays."""
    if draft.dirty or draft.base_revision is None:
        raise ValueError("Save the project to inspect results.")
    settings_id = settings_identity(draft.settings_for(scope.readout))
    for view, window, roi, readout in draft.planned():
        if (
            readout.key != scope.readout
            or (roi.parent_id is not None) != scope.children
        ):
            continue
        key = ObservationKey(
            recording_id=view.recording.recording_id,
            window_id=window.window_id,
            roi_id=roi.roi_id,
            readout=readout.key,
        )
        failure = ""
        scopes: tuple[tuple[str, str], ...] = ()
        measurement = None
        try:
            item = view.measure(
                key.window_id, key.roi_id, key.readout, capture_error=True
            )
        except KeyError:
            # The trace model also treats an absent source channel separately.
            # Export rejects these included rows, so make the problem visible.
            if any(
                c.channel == readout.expr.channel and c.roi_id == key.roi_id
                for c in view.recording.columns
            ):
                raise
            failure = (
                "Missing channel for this ROI. Project export requires this channel."
            )
        else:
            scopes = item.scopes
            failure = item.diagnostic or ""
            if (result := item.result) is not None:
                support = result.support
                measurement = Measurement(
                    peak=_interval(result, result.peak),
                    plateau=_interval(result, result.plateau),
                    amplitude=result.peak.amplitude_mean,
                    cycle_status=result.peak.cycle_status,
                    trough=result.peak.summary.trough_to_trough,
                    states=result.plateau.summary.states,
                    fraction=result.plateau.up_to_down_fraction_mean,
                    span_status=result.plateau.span_status,
                    reference=_reference(result),
                    samples=result.samples,
                    raw_unit=result.observation.unit,
                    unit=result.baseline.unit,
                    segments=support.n_segments,
                    usable=support.n_usable,
                    selected=support.n_selected,
                    excluded=support.n_excluded,
                    observed_s=support.observed_duration_s,
                    support=support.status,
                    baseline=result.baseline.status,
                    unfitted=result.baseline.n_unfitted,
                    zero_denominator=result.baseline.n_zero_denominator,
                    spectrum=result.spectrum.status,
                )
        yield ResultRow(
            key=key,
            condition=known_value(window.condition),
            parent=roi.parent_id,
            metadata=view.current.metadata,
            settings_id=settings_id,
            measurement=measurement,
            scopes=scopes,
            failure=failure,
        )


type Rows = tuple[ResultRow, ...]


def window_order(planned: Rows, visible: Rows) -> dict[str, tuple[Rows, ...]]:
    """Keep each ROI's original time slots, including windows outside a count.

    Draft.planned visits windows chronologically. Use it before sorting or
    filtering. A repeated condition can occupy several distinct slots.
    """
    wanted = {(r.key.recording_id, r.key.roi_id) for r in visible}
    groups: dict[str, dict[str, list[ResultRow]]] = {}
    for row in planned:
        key = row.key
        if (key.recording_id, key.roi_id) in wanted:
            group = groups.setdefault(key.recording_id, {})
            group.setdefault(key.roi_id, []).append(row)
    return {
        name: tuple(tuple(series) for series in group.values())
        for name, group in groups.items()
    }


@dataclass(frozen=True, slots=True)
class Count:
    """An observation or unit count and all the rows behind it."""

    value: int
    rows: Rows


@dataclass(frozen=True, slots=True)
class Condition:
    """One exact condition label, combining repeated exposures only for counts."""

    label: str | None
    counts: tuple[Count, ...]
    missing_ids: int

    def outcome(self, outcome: Outcome) -> Count:
        """Look up a part of the planned count by name, independent of support."""
        return self.counts[1 + tuple(Outcome).index(outcome)]


def _count(rows: Rows) -> Count:
    return Count(len(rows), rows)


type StatusCounts = Mapping[Status, Count]


@dataclass(frozen=True, slots=True, kw_only=True)
class Diagnostics:
    """Count observations, including those without the selected feature.

    Each status distribution partitions the measured rows. The final six
    counts describe overlapping sets of observations with affected samples.
    """

    planned: Count
    excluded: Count
    failed: Count
    measured: Count
    raw: StatusCounts
    baseline_fit: StatusCounts
    baseline_processing: StatusCounts
    corrected: StatusCounts
    support: StatusCounts
    spectrum: StatusCounts
    missing_samples: Count
    excluded_samples: Count
    multiple_segments: Count
    partial_selection: Count
    unfitted_samples: Count
    zero_denominators: Count


def _counts[K](groups: dict[K, list[ResultRow]]) -> Mapping[K, Count]:
    return MappingProxyType({k: _count(tuple(items)) for k, items in groups.items()})


def by_recording(rows: Iterable[ResultRow]) -> Mapping[str, Count]:
    """Split contributing observations by recording in first-appearance order."""
    groups: dict[str, list[ResultRow]] = defaultdict(list)
    for row in rows:
        groups[row.key.recording_id].append(row)
    return _counts(groups)


def diagnostics(rows: Iterable[ResultRow]) -> Diagnostics:
    """Summarize one saved readout and ROI level independently of feature choice."""
    planned = _count(tuple(rows))
    excluded = []
    failed = []
    measured: list[tuple[ResultRow, Measurement]] = []
    for row in planned.rows:
        if row.scopes:
            excluded.append(row)
        elif row.measurement is None:
            failed.append(row)
        else:
            measured.append((row, row.measurement))

    def statuses(select: Callable[[Measurement], Status]) -> StatusCounts:
        groups: dict[Status, list[ResultRow]] = defaultdict(list)
        for row, measurement in measured:
            groups[select(measurement)].append(row)
        return _counts(groups)

    def affected(test: Callable[[Measurement], bool]) -> Count:
        # A successful calculation can still have lost some samples.
        return _count(tuple(row for row, m in measured if test(m)))

    return Diagnostics(
        planned=planned,
        excluded=_count(tuple(excluded)),
        failed=_count(tuple(failed)),
        measured=_count(tuple(row for row, _ in measured)),
        raw=statuses(lambda m: m.samples.raw_status),
        # A fitted zero exists even when it cannot serve as a divisor.
        baseline_fit=statuses(lambda m: m.samples.baseline_status),
        baseline_processing=statuses(lambda m: m.baseline),
        corrected=statuses(lambda m: m.samples.corrected_status),
        support=statuses(lambda m: m.support),
        spectrum=statuses(lambda m: m.spectrum),
        missing_samples=affected(lambda m: m.samples.n_missing > 0),
        excluded_samples=affected(lambda m: m.excluded > 0),
        multiple_segments=affected(lambda m: m.segments > 1),
        partial_selection=affected(lambda m: m.selected < m.usable),
        unfitted_samples=affected(lambda m: m.unfitted > 0),
        zero_denominators=affected(lambda m: m.zero_denominator > 0),
    )


def contributors(rows: Rows, field: str | None) -> Count:
    """Count distinct known IDs and keep all their contributing observations."""
    known = tuple(row for row in rows if row.unit(field) is not None)
    return Count(len({r.unit(field) for r in known}), known)


def by_condition(
    rows: Rows, feature: Feature, field: str | None
) -> tuple[Condition, ...]:
    """Count planned rows, outcomes, support and distinct contributing IDs."""
    groups: dict[str | None, list[ResultRow]] = defaultdict(list)
    for row in rows:
        groups[row.condition].append(row)
    result = []
    for label, items in groups.items():
        parts: dict[Outcome, list[ResultRow]] = defaultdict(list)
        for item in items:
            parts[item.outcome(feature)].append(item)
        available = parts[Outcome.AVAILABLE]
        ids = contributors(tuple(available), field)
        counts = [
            _count(tuple(items)),
            *(_count(tuple(parts[outcome])) for outcome in Outcome),
        ]
        if feature in CROSSINGS:
            counts.append(
                _count(tuple(row for row in available if row.meets_minimum(feature)))
            )
        counts.append(ids)
        result.append(Condition(label, tuple(counts), len(available) - len(ids.rows)))
    return tuple(result)


def paired(
    rows: Rows,
    feature: Feature,
    field: str | None,
    first: str,
    second: str,
    *,
    minimum: bool,
) -> Count:
    """Count each known ID once, retaining all contributing exposures on both sides."""
    if first == second:
        raise ValueError("Choose two different conditions.")
    usable = tuple(
        row
        for row in rows
        if row.condition in (first, second)
        and row.outcome(feature) == Outcome.AVAILABLE
    )
    if minimum:
        if feature not in CROSSINGS:
            raise ValueError("Only crossing intervals have a minimum run length.")
        usable = tuple(row for row in usable if row.meets_minimum(feature))
    left = {r.unit(field) for r in usable if r.condition == first}
    right = {r.unit(field) for r in usable if r.condition == second}
    ids = (left & right) - {None}
    return Count(len(ids), tuple(r for r in usable if r.unit(field) in ids))
