"""Check geometry cues independently of saved ROI decisions."""

from dataclasses import replace

from oscarkit import Roi, RoiBounds
from oscarkit.desktop.roi_review import encloses, possible_parents, size_warning


def test_box_size_is_a_cue_only_among_unassigned_rois() -> None:
    # The boxes span 400 and 100 square pixels. Moving the smaller box
    # outside the larger one changes containment but leaves the size cue.
    a = Roi(roi_id="A", label="A")
    b = Roi(roi_id="B", label="B")
    outer = RoiBounds(
        roi_id="A", source_roi_id="A", x_px=2, y_px=4, width_px=20, height_px=20
    )
    inner = RoiBounds(
        roi_id="B", source_roi_id="B", x_px=12, y_px=14, width_px=10, height_px=10
    )
    outside = replace(inner, x_px=13)
    assert encloses(outer, inner)
    assert not encloses(outer, outside)
    assert not encloses(outer, replace(outer, roi_id="B"))
    assert "B (100 px²)" in size_warning((a, b), (outer, outside))
    assert not size_warning((a, b), (outer, replace(inner, width_px=11)))
    assert not size_warning((a, b), (outer,))
    assert not size_warning((a, replace(b, parent_id="A")), (outer, inner))


def test_parent_choice_excludes_the_whole_branch_in_any_source_order() -> None:
    # The current link is A → B → C → D. B can keep A or move to E.
    rois = tuple(
        Roi(roi_id=key, label=key, parent_id=parent)
        for key, parent in (
            ("D", "C"),
            ("C", "B"),
            ("A", None),
            ("B", "A"),
            ("E", None),
        )
    )
    assert [r.roi_id for r in possible_parents(rois, "B")] == ["A", "E"]
