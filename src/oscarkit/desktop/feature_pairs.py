"""Compare two returned measurements on each visible observation."""

from dataclasses import dataclass
from enum import StrEnum

from .feature_sets import CROSSINGS, RAW, REFERENCE_INTERVALS, Feature
from .results_model import ResultRow, Rows


class Group(StrEnum):
    """Disjoint destinations for a row in the relationship plot."""

    BOTH = "Both"
    FUNDAMENTAL = "H1"
    HIGHER = "H2 or higher"
    UNMATCHED = "No match"
    UNTESTED = "No comparison"
    X_ONLY = "X only"
    Y_ONLY = "Y only"
    NEITHER = "Neither"
    EXCLUDED = "Excluded"
    FAILED = "Failed"


MATCHES = (Group.FUNDAMENTAL, Group.HIGHER, Group.UNMATCHED, Group.UNTESTED)
OMISSIONS = (Group.X_ONLY, Group.Y_ONLY, Group.NEITHER, Group.EXCLUDED, Group.FAILED)
_TIMES = (*CROSSINGS, *REFERENCE_INTERVALS, Feature.TROUGH, Feature.PERIOD)


@dataclass(frozen=True, slots=True)
class Axes:
    """Keep axis choices separate from the table's focused column."""

    x: Feature = Feature.PERIOD
    y: Feature = Feature.REFERENCE_PEAK

    @property
    def reference(self) -> Feature | None:
        """Only the reference intervals supply agreement with the spectral peak."""
        if self.x == Feature.PERIOD and self.y in REFERENCE_INTERVALS:
            return self.y
        if self.y == Feature.PERIOD and self.x in REFERENCE_INTERVALS:
            return self.x
        return None

    @property
    def timing(self) -> bool:
        """Compare durations from zero so small differences stay in proportion."""
        return self.x in _TIMES and self.y in _TIMES

    @property
    def shared_scale(self) -> bool:
        """Matching unit strings alone can conflate unrelated quantities."""
        return self.timing or any(
            self.x in family and self.y in family
            for family in (
                RAW,
                (Feature.RANGE, Feature.SPREAD, Feature.AMPLITUDE),
                (Feature.OCCUPANCY, Feature.FRACTION),
            )
        )

    def group(self, row: ResultRow) -> Group:
        """Keep one-sided measurements and use the recorded harmonic decision."""
        if row.scopes:
            return Group.EXCLUDED
        if row.measurement is None:
            return Group.FAILED
        x, y = row.value(self.x), row.value(self.y)
        if x is None:
            return Group.NEITHER if y is None else Group.Y_ONLY
        if y is None:
            return Group.X_ONLY
        if self.reference is None:
            return Group.BOTH
        agreement = row.measurement.reference.agreement(self.reference)
        if agreement.agrees is None:
            return Group.UNTESTED
        if not agreement.agrees:
            return Group.UNMATCHED
        return Group.FUNDAMENTAL if agreement.matched_harmonic == 1 else Group.HIGHER

    def partition(self, rows: Rows) -> dict[Group, Rows]:
        """Keep the contributing keys behind each count in their original order."""
        groups: dict[Group, list[ResultRow]] = {g: [] for g in Group}
        for row in rows:
            groups[self.group(row)].append(row)
        return {g: tuple(items) for g, items in groups.items()}
