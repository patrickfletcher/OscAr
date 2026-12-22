"""Read-only, scalar projections of the same planned observations as export."""

from collections import defaultdict
from collections.abc import Callable, Iterable, Iterator, Mapping
from dataclasses import dataclass
from enum import StrEnum
from types import MappingProxyType

from oscarkit import Draft, settings_identity
from oscarkit.model import ObservationKey
from oscarkit.results import DetectorResult, ObservationResult, SampleSummary, Status

from .availability import interval_reason
from .cohort import known_value


class Detector(StrEnum):
    """The two sources of mean crossing interval."""

    PEAK = "Peak"
    PLATEAU = "Plateau"


class SampleFeature(StrEnum):
    """Window measurements that do not depend on a detector."""

    RAW_MEAN = "raw_mean"
    SPREAD = "spread_p95_p5"


type Feature = Detector | SampleFeature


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
    )


@dataclass(frozen=True, slots=True, kw_only=True)
class Measurement:
    """Keep general diagnostics independent of either detector's availability."""

    peak: Interval
    plateau: Interval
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

    def interval(self, detector: Detector) -> Interval | None:
        """Return the selected detector's values when measurement ran."""
        if self.measurement is None:
            return None
        return (
            self.measurement.peak
            if detector == Detector.PEAK
            else self.measurement.plateau
        )

    def value(self, feature: Feature) -> float | None:
        """Use the same full-precision value for counting, sorting and plotting."""
        if self.measurement is None:
            return None
        if isinstance(feature, Detector):
            interval = self.interval(feature)
            assert interval is not None
            return interval.mean_s
        samples = self.measurement.samples
        if feature is SampleFeature.RAW_MEAN:
            return samples.raw_mean
        return samples.spread_p95_p5

    def outcome(self, feature: Feature) -> Outcome:
        """Distinguish a missing value from a failed or excluded observation."""
        if self.scopes:
            return Outcome.EXCLUDED
        if self.measurement is None:
            return Outcome.FAILED
        # A failed correction can leave a raw mean, including a measured zero.
        return Outcome.UNAVAILABLE if self.value(feature) is None else Outcome.AVAILABLE

    def meets_minimum(self, detector: Detector) -> bool:
        """Use the returned flag without imposing a second threshold."""
        interval = self.interval(detector)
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
        known = tuple(row for row in available if row.unit(field) is not None)
        counts = [
            _count(tuple(items)),
            *(_count(tuple(parts[outcome])) for outcome in Outcome),
        ]
        if isinstance(feature, Detector):
            counts.append(
                _count(tuple(row for row in available if row.meets_minimum(feature)))
            )
        counts.append(Count(len({r.unit(field) for r in known}), known))
        result.append(Condition(label, tuple(counts), len(available) - len(known)))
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
        if not isinstance(feature, Detector):
            raise ValueError("Only crossing intervals have a minimum run length.")
        usable = tuple(row for row in usable if row.meets_minimum(feature))
    left = {r.unit(field) for r in usable if r.condition == first}
    right = {r.unit(field) for r in usable if r.condition == second}
    ids = (left & right) - {None}
    return Count(len(ids), tuple(r for r in usable if r.unit(field) in ids))
