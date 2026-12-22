"""Read-only, scalar projections of the same planned observations as export."""

from collections import defaultdict
from collections.abc import Iterator
from dataclasses import dataclass
from enum import StrEnum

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
    baseline: Status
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

    def outcome(self, feature: Feature) -> Outcome:
        """Distinguish a missing value from a failed or excluded observation."""
        if self.scopes:
            return Outcome.EXCLUDED
        if self.measurement is None:
            return Outcome.FAILED
        # A failed correction can leave a raw mean, including a measured zero.
        if isinstance(feature, Detector):
            interval = self.interval(feature)
            assert interval is not None
            value = interval.mean_s
        elif feature is SampleFeature.RAW_MEAN:
            value = self.measurement.samples.raw_mean
        else:
            value = self.measurement.samples.spread_p95_p5
        return Outcome.UNAVAILABLE if value is None else Outcome.AVAILABLE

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
                    baseline=result.baseline.status,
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
