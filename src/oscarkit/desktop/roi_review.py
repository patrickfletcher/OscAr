"""Give the researcher geometry to check without inferring ROI relationships."""

from oscarkit import Roi, RoiBounds

from .model import roi_tree_order

# Twice the width and height at the same aspect ratio. This calls attention
# to scale differences, including between boxes that do not overlap.
_AREA_RATIO = 4


def size_warning(rois: tuple[Roi, ...], boxes: tuple[RoiBounds, ...]) -> str:
    """Describe the extremes still grouped together as top-level ROIs."""
    top = {r.roi_id for r in rois if r.parent_id is None}
    sizes = [(b.width_px * b.height_px, b.roi_id) for b in boxes if b.roi_id in top]
    if len(sizes) < 2:
        return ""
    small, first = min(sizes)
    large, last = max(sizes)
    if large < _AREA_RATIO * small:
        return ""
    return (
        f"Top-level boxes range from {first} ({small} px²) to {last} ({large} px²). "
        "Check for subregions before comparing top-level ROIs."
    )


def possible_parents(rois: tuple[Roi, ...], selected: str) -> list[Roi]:
    """Omit the selected ROI and its entire branch to prevent cycles."""
    branch = {selected}
    for roi in roi_tree_order(rois):
        if roi.parent_id in branch:
            branch.add(roi.roi_id)
    return [roi for roi in rois if roi.roi_id not in branch]


def encloses(outer: RoiBounds, inner: RoiBounds) -> bool:
    """Compare workbook extents only. Equal boxes give no direction."""
    return (
        outer.width_px * outer.height_px > inner.width_px * inner.height_px
        and outer.x_px <= inner.x_px
        and outer.y_px <= inner.y_px
        and outer.x_px + outer.width_px >= inner.x_px + inner.width_px
        and outer.y_px + outer.height_px >= inner.y_px + inner.height_px
    )
