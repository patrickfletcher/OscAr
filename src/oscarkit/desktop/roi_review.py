"""Give the researcher geometry to check without inferring ROI relationships."""

from oscarkit import Roi, RoiBounds

from .model import roi_tree_order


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
