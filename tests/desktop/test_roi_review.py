"""Check geometry cues independently of saved ROI decisions."""

from dataclasses import replace

import pytest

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


def test_subregions_need_one_clear_parent_and_a_usable_shape() -> None:
    pytest.importorskip("shapely")
    from oscarkit.desktop.subregions import _recording

    # A circle inside a larger concentric circle covers (60/100)^2 of it.
    # Even this moderate size difference can describe a subregion.
    a, b, c = (Roi(roi_id=key, label=key) for key in "ABC")
    parent = RoiBounds(
        roi_id="A", source_roi_id="A", x_px=0, y_px=0, width_px=100, height_px=100
    )
    inner = replace(parent, roi_id="B", x_px=20, y_px=20, width_px=60, height_px=60)
    rows, missing = _recording("run", (a, b), (parent, inner))
    assert not missing
    (match,) = rows
    assert not match.review
    (choice,) = match.candidates
    assert choice.parent == "A"
    assert choice.coverage == pytest.approx(1)
    assert choice.share == pytest.approx(0.36)
    # Identical large circles cannot parent one another. Both contain B.
    twin = replace(parent, roi_id="C")
    rows, missing = _recording("run", (a, b, c), (twin, inner, parent))
    (match,) = rows
    assert match.review
    assert {p.parent for p in match.candidates} == {"A", "C"}
    assert not _recording(
        "run", (a, replace(b, parent_id="A"), c), (twin, inner, parent)
    )[0]
    assert _recording("run", (a, b, c), (parent, replace(inner, x_px=150))) == (
        [],
        ("C",),
    )
    tiny = replace(inner, width_px=4, height_px=4, x_px=45, y_px=45)
    assert _recording("run", (a, b), (parent, tiny))[0][0].review


def test_outline_overrides_estimated_ellipse_and_exposes_partial_overlap() -> None:
    pytest.importorskip("shapely")
    from oscarkit.desktop.subregions import _recording

    # The centre lies inside the estimated ellipse, outside the recorded L.
    rois = tuple(Roi(roi_id=k, label=k) for k in "AB")
    outer = RoiBounds(
        roi_id="A",
        source_roi_id="A",
        x_px=0,
        y_px=0,
        width_px=101,
        height_px=101,
        vertices_px=((0, 0), (100, 0), (100, 20), (20, 20), (20, 100), (0, 100)),
    )
    inside = replace(
        outer,
        roi_id="B",
        x_px=40,
        y_px=40,
        width_px=21,
        height_px=21,
        vertices_px=((40, 40), (60, 40), (60, 60), (40, 60)),
    )
    assert not _recording("run", rois, (outer, inside))[0]
    # Of a 20 px wide rectangle, 12 px fall within the vertical leg.
    partial = replace(
        inside, x_px=8, vertices_px=((8, 40), (28, 40), (28, 60), (8, 60))
    )
    (match,) = _recording("run", rois, (outer, partial))[0]
    assert match.review
    assert match.candidates[0].coverage == pytest.approx(0.6)
