from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from oscarkit import Draft, Project, ProjectSettings, Recording, Roi
from oscarkit.model import ProtocolMark, Window
from oscarkit.settings import AnalysisSettings, BaselineSettings, PolynomialTrend


@pytest.fixture
def manufactured_project(tmp_path: Path) -> Project:
    """Four recordings, two readouts, three ROI parent links and one excluded window."""
    # Adapted from the prototype's manufactured window and ROI tables.
    specs = (
        ("north", 4, ((1, 17), (21, 38), (42, 58)), (19, 40), "A"),
        ("south", 3, ((2, 27), (32, 57)), (30,), "B"),
        ("east", 5, ((1, 27), (32, 58)), (30,), "B"),
        ("west", 2, ((1, 27), (32, 58)), (30,), "C"),
    )
    conditions = {
        "north": ("A", "B", "C"),
        "south": ("C", "D"),
        "east": ("A", "D"),
        "west": ("B", "A"),
    }
    axis = np.arange(0, 3601, 15, dtype=float)
    base = AnalysisSettings(
        baseline=BaselineSettings(trend=PolynomialTrend(), correction="subtract")
    )
    settings = ProjectSettings.from_readouts(
        {
            "ratio": base,
            "intensity": replace(
                base,
                baseline=BaselineSettings(
                    trend=PolynomialTrend(), correction="fractional"
                ),
            ),
        }
    )
    draft: Draft | None = None
    for name, n_rois, windows, marks, animal in specs:
        signals = {
            channel: {
                f"R{r}": level + r + np.sin(2 * np.pi * axis / 120)
                for r in range(1, n_rois + 1)
            }
            for channel, level in (("ratio", 2), ("intensity", 100))
        }
        recording = Recording.from_arrays(
            axis,
            signals,
            recording_id=name,
            units={"ratio": "ratio", "intensity": "counts"},
            marks=tuple(
                ProtocolMark(source_row=i + 1, time_s=60 * t, label="change")
                for i, t in enumerate(marks)
            ),
        )
        if draft is None:
            draft = Draft.start(
                recording,
                settings,
                project_id="manufactured",
                metadata_fields=("animal", "date", "culture_day"),
            )
        else:
            draft = draft.add_recording(recording).select_recording(name)
        draft = draft.set_recording(
            include=True,
            notes="",
            metadata={"animal": animal, "date": "2001-01-02", "culture_day": "2"},
        )
        for j, (start, end) in enumerate(windows):
            include = name != "west" or j != 0
            draft = draft.set_window(
                Window(
                    window_id=f"w{j + 1}",
                    condition=conditions[name][j],
                    start_s=60 * start,
                    end_s=60 * end,
                    include=include,
                    reason="" if include else "Manufactured exclusion.",
                )
            )
        if name == "east":
            for child, parent in (("R3", "R1"), ("R4", "R1"), ("R5", "R2")):
                draft = draft.set_roi(Roi(roi_id=child, label=child, parent_id=parent))
    assert draft is not None
    return Project.create(tmp_path / "project", draft.select_recording("north"))
