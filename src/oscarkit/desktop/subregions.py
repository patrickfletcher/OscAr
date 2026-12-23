"""Offer parent links from measured outlines or estimated workbook ellipses."""

from dataclasses import dataclass, replace
from math import isclose

from shapely import Point, Polygon, STRtree  # type: ignore[import-untyped]
from shapely.affinity import scale  # type: ignore[import-untyped]

from oscarkit import Draft, Roi, RoiBounds, resolve_roi_bounds

# Adapt the prototype's overlap rule. Inspect any second candidate covering
# at least half the child instead of resolving a tie by file order.
_CHILD_COVERAGE = 0.75
_TOLERANCE = 0.005
_MIN_PARENT_SHARE = 0.01
_REVIEW_COVERAGE = 0.5
_MAX_PARENT_SHARE = 0.5


@dataclass(frozen=True, slots=True)
class Candidate:
    """Proportion of each shape occupied by their intersection."""

    parent: str
    coverage: float
    share: float


@dataclass(frozen=True, slots=True)
class Suggestion:
    """One possible child, with a reason to leave its parent undecided."""

    recording: str
    child: str
    candidates: tuple[Candidate, ...]
    review: str
    geometry: str
    pending: str = ""
    manual: tuple[str, ...] = ()


def _shape(box: RoiBounds) -> Polygon:
    # The map puts recorded vertices at pixel centres, with integer box edges.
    if box.vertices_px:
        return Polygon([(x + 0.5, y + 0.5) for x, y in box.vertices_px])
    rx, ry = box.width_px / 2, box.height_px / 2
    center = (box.x_px + rx, box.y_px + ry)
    return scale(Point(center).buffer(1.0, quad_segs=32), rx, ry, origin=center)


def _review(candidates: tuple[Candidate, ...], children: set[str]) -> str:
    first = candidates[0]
    if len(candidates) > 1:
        return "Multiple possible parents"
    if first.parent in children:
        return "Possible nested family"
    if first.coverage + _TOLERANCE < _CHILD_COVERAGE:
        return "Partial overlap"
    # Coverage alone also accepts extremely small shapes and near duplicates.
    if first.share < _MIN_PARENT_SHARE:
        return "Very small overlap for parent"
    if first.share > _MAX_PARENT_SHARE:
        return "Similar sizes"
    return ""


def _recording(
    name: str, rois: tuple[Roi, ...], boxes: tuple[RoiBounds, ...]
) -> tuple[list[Suggestion], tuple[str, ...]]:
    top = {r.roi_id for r in rois if r.parent_id is None and r.include}
    parents = {r.parent_id for r in rois if r.parent_id is not None}
    shapes = {}
    for box in boxes:
        if box.roi_id in top:
            shape = _shape(box)
            if shape.is_valid and shape.area > 0:
                shapes[box.roi_id] = shape
    missing = tuple(
        r.roi_id for r in rois if r.roi_id in top and r.roi_id not in shapes
    )
    ids = list(shapes)
    tree = STRtree(list(shapes.values()))
    matches: dict[str, tuple[Candidate, ...]] = {}
    for key, child in shapes.items():
        # Keep every existing link and never make an established parent a child.
        if key in parents:
            continue
        choices = []
        for index in tree.query(child):
            parent = ids[index]
            outer = shapes[parent]
            if outer.area < child.area or isclose(outer.area, child.area):
                continue
            overlap = child.intersection(outer).area
            if overlap >= _REVIEW_COVERAGE * child.area:
                choices.append(
                    Candidate(parent, overlap / child.area, overlap / outer.area)
                )
        if choices:
            matches[key] = tuple(sorted(choices, key=lambda c: (-c.coverage, c.parent)))
    children = set(matches)
    nested = {c.parent for choices in matches.values() for c in choices} & children
    geometry = "Outline" if boxes and boxes[0].vertices_px else "Ellipse"
    rows = [
        Suggestion(
            name,
            key,
            options,
            "Possible nested family" if key in nested else _review(options, children),
            geometry,
        )
        for key, options in matches.items()
    ]
    return rows, missing


def suggestions(draft: Draft) -> tuple[list[Suggestion], list[str]]:
    """Check each recording independently. Missing shapes cannot supply links."""
    rows: list[Suggestion] = []
    warnings: list[str] = []
    for entry in draft.recordings:
        if not entry.include:
            continue
        name = entry.recording.recording_id
        boxes = resolve_roi_bounds(entry.recording)
        found, missing = _recording(name, entry.rois, boxes)
        pending = entry.pending_roi_parents
        for row in found:
            # Linking a child to an unresolved ROI would make that ROI a
            # top-level parent. Resolve the outer ROI before using it here.
            eligible = tuple(c for c in row.candidates if c.parent not in pending)
            review = row.review
            if len(eligible) < len(row.candidates):
                review = "Check outer ROI first"
            rows.append(
                replace(
                    row,
                    candidates=eligible,
                    review=review,
                    pending=pending.get(row.child, ""),
                )
            )
        # A poor approximation can leave a small ROI below the overlap cutoff.
        # Offer other top-level ROIs for manual review, without suggesting a link.
        children = {r.child for r in found}
        manual = tuple(
            r.roi_id
            for r in entry.rois
            if r.include
            and r.parent_id is None
            and r.roi_id not in pending
            and r.roi_id not in children
        )
        for key, reason in pending.items():
            if key not in children:
                rows.append(
                    Suggestion(
                        name,
                        key,
                        (),
                        "No clear overlap",
                        "Outline" if entry.recording.roi_outlines else "Ellipse",
                        pending=reason,
                        manual=manual,
                    )
                )
        if missing:
            warnings.append(f"{name} · {', '.join(missing)}")
    return sorted(
        rows, key=lambda row: (not row.review, bool(row.candidates))
    ), warnings
