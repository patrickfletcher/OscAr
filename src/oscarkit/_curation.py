"""Recording-level curation, ROI forests and native sample-exclusion rules."""

from __future__ import annotations

import ntpath
import re
from dataclasses import dataclass
from math import isfinite
from numbers import Real

import numpy as np
from numpy.typing import NDArray

from oscarkit._rules import GAP_ATOL_S
from oscarkit.errors import ProjectError
from oscarkit.model import ReadoutSpec, Recording, Window
from oscarkit.settings import ProjectSettings


def _is_flag(value: object) -> bool:
    return type(value) is bool


def _finite(value: object, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, Real) or not isfinite(value):
        raise ProjectError(f"{name}: use a finite number.")
    return float(value)


def recording_folder(key: str) -> str:
    """Return a portable recording directory component."""
    if (
        not key.strip()
        or key in (".", "..")
        or "/" in key
        or "\\" in key
        or ntpath.isreserved(key)
        or key[-1] in " ."
    ):
        raise ProjectError("Give the recording a portable folder name.")
    return key


def natural_id(key: str) -> tuple[tuple[tuple[int, str | int], ...], str]:
    """Order numeric parts of an ROI name by value."""
    parts = tuple(
        (1, int(p)) if p.isdigit() else (0, p.casefold())
        for p in re.split(r"(\d+)", key)
    )
    return parts, key


@dataclass(frozen=True, slots=True, kw_only=True)
class Roi:
    """Source ROI, optional curated parent, inclusion with its reason, and notes."""

    roi_id: str
    label: str
    parent_id: str | None = None
    include: bool = True
    reason: str = ""
    notes: str = ""


@dataclass(frozen=True, slots=True)
class WindowRoi:
    """A decision for one ROI in one window across all readouts."""

    window_id: str
    roi_id: str
    reason: str = ""
    include: bool = False
    notes: str = ""


@dataclass(frozen=True, slots=True, kw_only=True)
class ExcludedTimeSpan:
    """Exclude native samples in a closed span on the full recording clock."""

    readout: str
    start_s: float
    end_s: float
    reason: str
    roi_id: str | None = None

    def __post_init__(self) -> None:
        """Preserve the exact comparison endpoints through text serialization."""
        object.__setattr__(self, "start_s", _finite(self.start_s, "start_s"))
        object.__setattr__(self, "end_s", _finite(self.end_s, "end_s"))


@dataclass(frozen=True, slots=True, kw_only=True)
class AfterGap:
    """Exclude an explicit number of samples beginning at each first post-gap sample."""

    readout: str
    n_samples: int
    reason: str
    roi_id: str | None = None
    gap_intervals: float = 1.5

    def __post_init__(self) -> None:
        """Normalize the gap threshold before applying or saving it."""
        object.__setattr__(
            self, "gap_intervals", _finite(self.gap_intervals, "gap_intervals")
        )
        if self.gap_intervals <= 1:
            raise ProjectError("gap_intervals must exceed one sampling interval.")


type SampleExclusion = ExcludedTimeSpan | AfterGap
_UNKNOWN_UNITS = ("", "unknown")


@dataclass(frozen=True, slots=True, kw_only=True)
class RecordingDecisions:
    """Immutable imported data and all curated rows for one recording."""

    recording: Recording
    rois: tuple[Roi, ...]
    windows: tuple[Window, ...] = ()
    window_rois: tuple[WindowRoi, ...] = ()
    sample_exclusions: tuple[SampleExclusion, ...] = ()
    include: bool = True
    reason: str = ""
    notes: str = ""
    metadata: tuple[tuple[str, str], ...] = ()

    def __post_init__(self) -> None:
        """Store blank metadata as absent, as in the recording table."""
        if len(dict(self.metadata)) != len(self.metadata):
            raise ProjectError("Each recording metadata field can occur once.")
        object.__setattr__(
            self, "metadata", tuple(sorted((k, v) for k, v in self.metadata if v != ""))
        )

    @classmethod
    def start(cls, recording: Recording) -> RecordingDecisions:
        """Create one top-level ROI per source ROI."""
        ids = sorted({c.roi_id for c in recording.columns}, key=natural_id)
        return cls(recording=recording, rois=tuple(Roi(roi_id=k, label=k) for k in ids))

    def validate(self, readouts: set[str], metadata_fields: set[str]) -> None:
        """Check the source clock, inclusion reasons, ROI forest and rule scopes."""
        where = f"Recording {self.recording.recording_id}"
        recording_folder(self.recording.recording_id)
        if not _is_flag(self.include) or (not self.include and not self.reason.strip()):
            raise ProjectError(f"{where}: enter a reason for excluding the recording.")
        if (
            len(dict(self.metadata)) != len(self.metadata)
            or dict(self.metadata).keys() - metadata_fields
            or any(not isinstance(v, str) for _, v in self.metadata)
        ):
            raise ProjectError(
                f"{where}: use declared metadata fields with text values."
            )
        roi_map = {r.roi_id: r for r in self.rois}
        if len(roi_map) != len(self.rois) or roi_map.keys() != {
            c.roi_id for c in self.recording.columns
        }:
            raise ProjectError(f"{where}: declare each source ROI exactly once.")
        for roi in self.rois:
            name = f"{where}, ROI {roi.roi_id}"
            if not roi.label.strip():
                raise ProjectError(f"{name}: enter a label.")
            if not _is_flag(roi.include) or (
                not roi.include and not roi.reason.strip()
            ):
                raise ProjectError(f"{name}: enter a reason for excluding the ROI.")
            seen = {roi.roi_id}
            parent = roi.parent_id
            while parent is not None:
                if parent not in roi_map or parent in seen:
                    raise ProjectError(
                        f"{name}: ROI parents must form a forest of existing ROIs."
                    )
                seen.add(parent)
                parent = roi_map[parent].parent_id
        windows: set[str] = set()
        stop, previous = 0, ""
        for w in sorted(self.windows, key=lambda w: w.start_s):
            name = f"{where}, window {w.window_id}"
            if not _is_flag(w.allow_mark_crossing):
                raise ProjectError(
                    f"{name}: allow_mark_crossing must be true or false."
                )
            if not w.window_id.strip() or w.window_id in windows:
                raise ProjectError(f"{name}: give each window a distinct name.")
            windows.add(w.window_id)
            indices = self.recording.timebase.index_range(w.start_s, w.end_s)
            if indices.start < stop:
                raise ProjectError(
                    f"{name}: a sample cannot belong to two windows; "
                    f"it overlaps window {previous}."
                )
            stop, previous = indices.stop, w.window_id
            if not _is_flag(w.include) or (not w.include and not w.reason.strip()):
                raise ProjectError(f"{name}: enter a reason for excluding the window.")
            crossed = [
                m for m in self.recording.marks if w.start_s < m.time_s < w.end_s
            ]
            if crossed and not (w.allow_mark_crossing and w.notes.strip()):
                raise ProjectError(
                    f"{name}: it crosses the protocol mark at {crossed[0].time_s:g} s. "
                    "Allow the crossing and enter a note."
                )
        scopes = set()
        for row in self.window_rois:
            key = (row.window_id, row.roi_id)
            name = f"{where}, window {row.window_id}, ROI {row.roi_id}"
            if key in scopes or key[0] not in windows or key[1] not in roi_map:
                raise ProjectError(f"{name}: name an existing window and ROI once.")
            if not _is_flag(row.include) or (
                not row.include and not row.reason.strip()
            ):
                raise ProjectError(f"{name}: enter a reason for the exclusion.")
            scopes.add(key)
        time = self.recording.timebase.time_s
        for rule in self.sample_exclusions:
            name = f"{where}, sample exclusion for readout {rule.readout}" + (
                f" and ROI {rule.roi_id}" if rule.roi_id is not None else ""
            )
            if (
                rule.readout not in readouts
                or (rule.roi_id is not None and rule.roi_id not in roi_map)
                or not rule.reason.strip()
            ):
                raise ProjectError(
                    f"{name}: name a declared readout, an existing ROI and a reason."
                )
            if isinstance(rule, ExcludedTimeSpan):
                if not time[0] <= rule.start_s <= rule.end_s <= time[-1]:
                    raise ProjectError(f"{name}: keep its bounds inside the recording.")
            elif (
                type(rule.n_samples) is not int
                or rule.n_samples < 0
                or not isfinite(rule.gap_intervals)
                or rule.gap_intervals <= 1
            ):
                raise ProjectError(
                    f"{name}: use a nonnegative count and a gap of more than one "
                    "interval."
                )

    def exclusion_scopes(
        self, window: Window | None, roi: str
    ) -> tuple[tuple[str, str], ...]:
        """Return every applicable exclusion and its reason in broad-to-narrow order."""
        scopes = []
        if not self.include:
            scopes.append(("recording", self.reason))
        if window is not None and not window.include:
            scopes.append(("window", window.reason))
        decision = next(r for r in self.rois if r.roi_id == roi)
        if not decision.include:
            scopes.append(("roi", decision.reason))
        if window is not None:
            scopes.extend(
                ("window_roi", r.reason)
                for r in self.window_rois
                if r.window_id == window.window_id and r.roi_id == roi and not r.include
            )
        return tuple(scopes)

    def sample_mask(self, readout: str, roi: str) -> NDArray[np.bool_]:
        """Apply spans and after-gap counts before selecting a window."""
        axis = self.recording.timebase
        time = axis.time_s
        mask = np.zeros(time.size, dtype=np.bool_)
        for rule in self.sample_exclusions:
            if rule.readout != readout or rule.roi_id not in (None, roi):
                continue
            if isinstance(rule, ExcludedTimeSpan):
                mask |= (time >= rule.start_s) & (time <= rule.end_s)
            elif rule.n_samples:
                starts = (
                    np.flatnonzero(
                        np.diff(time)
                        > axis.sampling_interval_s * rule.gap_intervals + GAP_ATOL_S
                    )
                    + 1
                )
                for start in starts:
                    mask[start : start + rule.n_samples] = True
        mask.setflags(write=False)
        return mask


@dataclass(frozen=True, slots=True)
class ProjectState:
    """Every recording's curation, the settings and the readout declarations."""

    project_id: str
    recordings: tuple[RecordingDecisions, ...]
    settings: ProjectSettings
    readouts: tuple[ReadoutSpec, ...]
    metadata_fields: tuple[str, ...] = ()

    def validate(self) -> None:
        ids = {d.recording.recording_id.casefold() for d in self.recordings}
        if not self.project_id.strip() or not ids or len(ids) != len(self.recordings):
            raise ProjectError("Give the project and each distinct recording an ID.")
        keys = {r.key for r in self.readouts}
        if len(keys) != len(self.readouts) or keys != {
            r.key for r in self.settings.readouts
        }:
            raise ProjectError(
                "Readout declarations and settings must name the same unique keys."
            )
        if any(
            not all(
                (r.key.strip(), r.label.strip(), r.expr.channel.strip(), r.unit.strip())
            )
            for r in self.readouts
        ):
            raise ProjectError("Each readout needs a key, label, channel and unit.")
        fields = set(self.metadata_fields)
        if len(fields) != len(self.metadata_fields) or any(
            not k.isidentifier() for k in fields
        ):
            raise ProjectError(
                "Declare each metadata field with a distinct identifier."
            )
        for entry in self.recordings:
            entry.validate(keys, fields)
            for readout in self.readouts:
                for column in entry.recording.columns:
                    if (
                        column.channel == readout.expr.channel
                        and column.unit != readout.unit
                        and column.unit not in _UNKNOWN_UNITS
                        and readout.unit not in _UNKNOWN_UNITS
                    ):
                        raise ProjectError(
                            f"Recording {entry.recording.recording_id} gives "
                            f"{column.channel} in {column.unit}, but readout "
                            f"{readout.key} uses {readout.unit}. Every recording "
                            "in a project uses one unit for each readout."
                        )
