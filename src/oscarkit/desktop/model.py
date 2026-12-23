"""Keep navigation, draft edits and measurement identity independent of widgets."""

from collections.abc import Callable
from dataclasses import dataclass, field, replace
from enum import Enum, auto
from functools import partial
from pathlib import Path
from typing import ClassVar, Protocol, TypedDict, Unpack

import numpy as np

from oscarkit import (
    Draft,
    Project,
    ProjectMeasurement,
    RequestKey,
    Roi,
    WindowRoi,
    export_results,
)
from oscarkit.model import Window
from oscarkit.settings import BaselineSettings, PolynomialFit, ProjectSettings

from .preferences import DisplayPreferences, RecordingView, readout_names
from .trace_cache import TraceCache
from .window_edit import resize


@dataclass(frozen=True, slots=True, kw_only=True)
class Selection:
    """Select one ROI and window across all readouts."""

    recording_id: str
    window_id: str
    roi_id: str


@dataclass(frozen=True, slots=True, kw_only=True)
class BaselineShortcuts:
    """Keep complete settings for the choices available on one readout."""

    off: BaselineSettings = field(default_factory=BaselineSettings)
    constant: ClassVar[BaselineSettings] = BaselineSettings(
        fit=PolynomialFit(), correction="subtract"
    )
    custom: BaselineSettings | None = None

    def including(self, choice: BaselineSettings) -> "BaselineShortcuts":
        """Remember a fit or the saved split rule even when fitting is off."""
        if choice.fit is None:
            return replace(self, off=choice)
        if choice == self.constant:
            return self
        return replace(self, custom=choice)


class _Changes(TypedDict, total=False):
    recording_id: str
    window_id: str
    roi_id: str


class Navigation(Enum):
    """Move among recordings, chronological windows or sibling ROIs."""

    PREVIOUS_RECORDING = auto()
    NEXT_RECORDING = auto()
    PREVIOUS_WINDOW = auto()
    NEXT_WINDOW = auto()
    PREVIOUS_ROI = auto()
    NEXT_ROI = auto()


def roi_tree_order(rois: tuple[Roi, ...]) -> tuple[Roi, ...]:
    """Visit each parent before its descendants, keeping sibling order."""
    children: dict[str | None, list[Roi]] = {}
    for roi in rois:
        children.setdefault(roi.parent_id, []).append(roi)
    # The project validates the parent links, including nested families.
    stack = list(reversed(children[None]))
    ordered = []
    while stack:
        item = stack.pop()
        ordered.append(item)
        stack.extend(reversed(children.get(item.roi_id, [])))
    return tuple(ordered)


@dataclass(frozen=True, slots=True)
class ExportRequest:
    """A labeled writer bound to one saved draft or returned measurement."""

    label: str
    write: Callable[[Path], Path]


@dataclass(frozen=True, slots=True, kw_only=True)
class Request:
    """Pair a key with the immutable inputs that produced it."""

    draft: Draft
    window_id: str
    key: RequestKey

    def measure(self) -> ProjectMeasurement:
        """Keep a calculation failure beside the original samples."""
        obs = self.key.observation
        return self.draft.measure(
            self.window_id, obs.roi_id, obs.readout, capture_error=True
        )


type Receiver = Callable[[RequestKey, ProjectMeasurement], bool]


class ComputeService(Protocol):
    """Replace queued work, letting any active request finish."""

    def submit(self, requests: tuple[Request, ...], accept: Receiver) -> None:
        """Schedule the missing results in priority order."""
        ...


class SynchronousCompute:
    """Measure on the calling thread for headless tests."""

    def submit(self, requests: tuple[Request, ...], accept: Receiver) -> None:
        """Complete each request before returning."""
        for request in requests:
            accept(request.key, request.measure())


@dataclass(frozen=True, slots=True, kw_only=True)
class ModelEvent:
    """A change of draft or selection, or one newly available measurement."""

    completed: RequestKey | None = None


class InspectorModel:
    """Own one inspection session and cache each result by its library request."""

    def __init__(
        self,
        draft: Draft,
        project: Project | None = None,
        compute: ComputeService | None = None,
        preferences: DisplayPreferences | None = None,
    ) -> None:
        self.draft = draft
        self.preview: ProjectSettings | None = None
        self.analysis = draft
        self.project = project
        self.compute = compute or SynchronousCompute()
        self._listeners: list[Callable[[ModelEvent], None]] = []
        self._cache = TraceCache()
        self._preview_origin: tuple[RequestKey, ...] = ()
        self._requests: dict[tuple[str, str, str], Request] = {}
        self.readout_names = readout_names(draft.readouts)
        self._baselines = {r.key: BaselineShortcuts() for r in draft.readouts}
        self.positions: dict[str, Selection] = {}
        self.views: dict[str, RecordingView] = {}
        self.preferences = preferences or DisplayPreferences()
        self.traces_visible = True
        self.selection = self._initial(draft)
        self.moving_bounds: tuple[float, float] | None = None
        self.moving_windows: dict[str, Window] = {}
        self._refresh()

    @staticmethod
    def _initial(draft: Draft) -> Selection:
        return Selection(
            recording_id=draft.recording.recording_id,
            window_id=draft.windows[0].window_id,
            roi_id=roi_tree_order(draft.current.rois)[0].roi_id,
        )

    def baseline_shortcuts(self, key: str) -> BaselineShortcuts:
        """Show the active preview without replacing the applied choices."""
        choices = self._baselines[key]
        if self.preview is None:
            return choices
        return choices.including(self._resolved[key].baseline)

    @property
    def time_unit(self) -> str:
        """Return the display unit for this recording's native clock."""
        return self.preferences.unit(self.draft.recording.source.time_unit)

    @property
    def window(self) -> Window:
        """Return the actual interval being measured and edited."""
        return next(
            w for w in self.draft.windows if w.window_id == self.selection.window_id
        )

    @property
    def windows(self) -> tuple[str, ...]:
        """Use the same intervals as the project export."""
        return tuple(w.window_id for w in self.draft.windows)

    @property
    def roi(self) -> Roi:
        """Return the recording-wide decision for this ROI."""
        return next(
            r for r in self.draft.current.rois if r.roi_id == self.selection.roi_id
        )

    @property
    def window_roi(self) -> WindowRoi:
        """Return only the local decision, independent of broader exclusions."""
        s = self.selection
        return self.draft.window_roi(s.window_id, s.roi_id)

    @property
    def parent_id(self) -> str | None:
        """Identify the immediate parent of the selected ROI."""
        return self.roi.parent_id

    @property
    def comparison_rois(self) -> tuple[str, ...]:
        """Compare top-level ROIs together, or a child with its parent and siblings."""
        parent = self.parent_id
        return tuple(
            r.roi_id
            for r in self.draft.current.rois
            if r.roi_id != self.selection.roi_id
            and (r.parent_id == parent or r.roi_id == parent)
        )

    def subscribe(self, listener: Callable[[ModelEvent], None]) -> Callable[[], None]:
        """Notify the view after each change and return a way to disconnect."""
        self._listeners.append(listener)
        return lambda: self._listeners.remove(listener)

    def _notify(self, event: ModelEvent) -> None:
        for listener in tuple(self._listeners):
            listener(event)

    def select(self, **changes: Unpack[_Changes]) -> None:
        """Select by stable identifiers, remembering the last view per recording."""
        recording = changes.get("recording_id", self.selection.recording_id)
        draft = self.draft.select_recording(recording)
        prior = self.positions.get(recording, self._initial(draft))
        selected = replace(prior, **changes)
        if selected.roi_id not in {r.roi_id for r in draft.current.rois}:
            raise KeyError(selected.roi_id)
        if selected.window_id not in {w.window_id for w in draft.windows}:
            raise KeyError(selected.window_id)
        if selected != self.selection:
            self.draft = draft
            self.selection = selected
            self._refresh()

    def navigate(self, step: Navigation) -> None:
        """Keep top-level ROIs together and children with their own siblings."""
        s = self.selection
        offset = 1 if step.name.startswith("NEXT") else -1
        if step in (Navigation.PREVIOUS_RECORDING, Navigation.NEXT_RECORDING):
            recordings = [r.recording.recording_id for r in self.draft.recordings]
            index = recordings.index(s.recording_id) + offset
            if 0 <= index < len(recordings):
                self.select(recording_id=recordings[index])
        elif step in (Navigation.PREVIOUS_WINDOW, Navigation.NEXT_WINDOW):
            windows = [w.window_id for w in self.draft.windows]
            index = windows.index(s.window_id) + offset
            if 0 <= index < len(windows):
                self.select(window_id=windows[index])
        else:
            parent = self.parent_id
            rois = [r.roi_id for r in self.draft.current.rois if r.parent_id == parent]
            index = rois.index(s.roi_id) + offset
            if 0 <= index < len(rois):
                self.select(roi_id=rois[index])

    def apply(
        self, edit: Callable[[Draft], Draft], **changes: Unpack[_Changes]
    ) -> None:
        """Apply one edit and reconcile selections after undo or re-import."""
        draft = edit(self.draft)
        self.draft = draft
        for entry in draft.recordings:
            name = entry.recording.recording_id
            if name in self.positions:
                s = self.positions[name]
                if s.roi_id not in {r.roi_id for r in entry.rois}:
                    s = replace(s, roi_id=roi_tree_order(entry.rois)[0].roi_id)
                if s.window_id not in {w.window_id for w in entry.windows}:
                    s = replace(
                        s,
                        window_id=entry.windows[0].window_id,
                    )
                self.positions[name] = s
        self.selection = self.positions.get(
            draft.recording.recording_id, self._initial(draft)
        )
        previous = self.selection
        self.select(**changes)
        if previous == self.selection:
            self._refresh()

    def undo(self) -> None:
        """Undo one draft edit while retaining reusable measurements."""
        self.apply(Draft.undo)

    def preview_trim(self, start: float, end: float) -> str:
        """Use the opening bounds on every move, even after reversing a drag."""
        self.moving_bounds = (start, end)
        w = self.window
        try:
            edits = resize(self.draft, w, start, end)
        except ValueError as exc:
            self.moving_windows = {w.window_id: replace(w, start_s=start, end_s=end)}
            return str(exc)
        self.moving_windows = {e.window_id: e for e in edits}
        return ""

    def trim(self, start: float, end: float) -> None:
        """Commit one edit for the whole drag, retaining the window's metadata."""
        window = self.window
        self.moving_bounds = None
        if (start, end) == (window.start_s, window.end_s):
            self._notify(ModelEvent())
            return
        try:
            edited, *related = resize(self.draft, window, start, end)
            draft = self.draft.set_window(edited, *related)
        except ValueError:
            # Restore the same selection, markers and bounds on an invalid edit.
            self._notify(ModelEvent())
            raise
        self.apply(lambda _: draft)

    def step_bound(self, edge: int, direction: int) -> None:
        """Move to the next or previous actual time, including across a gap."""
        w = self.window
        bounds = [w.start_s, w.end_s]
        t = self.draft.recording.timebase.time_s
        index = int(
            np.searchsorted(t, bounds[edge], side="right" if direction > 0 else "left")
        )
        if direction < 0:
            index -= 1
        if 0 <= index < len(t):
            bounds[edge] = float(t[index])
            self.trim(*bounds)
        else:
            raise ValueError("This edge is already at the limit of the recording.")

    def redo(self) -> None:
        """Redo one draft edit."""
        self.apply(Draft.redo)

    def save(self, path: Path | None = None) -> None:
        """Save to a new folder or update the open project."""
        if self.preview is not None:
            raise ValueError("Apply or revert the settings preview before saving.")
        if path is not None:
            saved = Project.create(path, self.draft)
        elif self.project is not None:
            saved = self.project
            saved.save(self.draft)
        else:
            raise ValueError("Choose a project folder.")
        self.accept_save(saved)

    def accept_save(self, project: Project) -> None:
        """Install the rebased draft and refresh controls on the model's thread."""
        self.project = project
        self.draft = project.draft
        self.analysis = self.draft
        self._notify(ModelEvent())

    def preview_settings(self, settings: ProjectSettings | None) -> None:
        """Measure a candidate without editing the draft, its history or its notes."""
        if settings == self.draft.settings_file:
            settings = None
        if self.preview != settings:
            if self.preview is None:
                # Cancel should restore the original foreground immediately,
                # even after more preview changes than fit in history.
                s = self.selection
                self._preview_origin = tuple(
                    r.key
                    for (window, roi, _), r in self._requests.items()
                    if window == s.window_id and roi == s.roi_id
                )
            self.preview = settings
            self._refresh()

    def finish_settings(self, settings: ProjectSettings | None) -> None:
        """Apply one edit or immediately restore the original measurements."""
        if settings is None or settings == self.draft.settings_file:
            self.preview_settings(None)
        else:
            self.preview = None
            self.apply(lambda draft: draft.set_settings(settings))

    def available_readouts(self) -> dict[str, str]:
        """Map selectable labels to readouts that have a single result to export."""
        if self.selection.roi_id in self.draft.current.pending_roi_parents:
            return {}
        return {
            self.readout_names[r.key]: r.key
            for r in self.draft.readouts
            if (item := self.for_readout(r.key)) and item.result is not None
        }

    def export_request(
        self, *, readout: str | None = None, include_workbook: bool = False
    ) -> ExportRequest:
        """Capture the saved revision or the selected file result before navigation."""
        if self.project is not None:
            revision = self.draft.base_revision or ""
            return ExportRequest(
                f"{self.project.path.name} · revision {revision[:10]}",
                partial(
                    self.project.export,
                    draft=self.draft,
                    include_workbook=include_workbook,
                ),
            )
        if self.preview is not None:
            raise ValueError("Apply or revert the settings preview before exporting.")
        if self.selection.roi_id in self.draft.current.pending_roi_parents:
            raise ValueError("Review the ROI parent before exporting this measurement.")
        if readout is None:
            if len(self.draft.readouts) != 1:
                raise ValueError("Choose a readout to export.")
            readout = self.draft.readouts[0].key
        current = self.for_readout(readout)
        if current is None or current.result is None:
            raise ValueError("Choose an available measurement.")
        key = current.result.observation.key
        return ExportRequest(
            f"{key.recording_id} · {key.window_id} · ROI {key.roi_id} · {key.readout}",
            partial(export_results, current.result, include_workbook=include_workbook),
        )

    def export(
        self,
        folder: Path,
        *,
        readout: str | None = None,
        include_workbook: bool = False,
    ) -> Path:
        """Export the same inputs synchronously for scripts and checks."""
        return self.export_request(
            readout=readout, include_workbook=include_workbook
        ).write(folder)

    def show_traces(self, visible: bool) -> None:
        """Suspend measurement requests while the researcher browses the cohort."""
        if visible != self.traces_visible:
            self.traces_visible = visible
            self._refresh()

    def _refresh(self) -> None:
        self.moving_bounds = None
        self.analysis = (
            self.draft.set_settings(self.preview)
            if self.preview is not None
            else self.draft
        )
        s = self.selection
        self.positions[s.recording_id] = s
        self._requests.clear()
        self._resolved = {
            r.key: self.analysis.settings_for(r.key) for r in self.draft.readouts
        }
        if self.preview is None:
            self._preview_origin = ()
            for readout, settings in self._resolved.items():
                previous = self._baselines[readout]
                self._baselines[readout] = previous.including(settings.baseline)
        if not self.traces_visible:
            # Drop queued work. A running job may still populate the cache.
            self._cache.retain(self._preview_origin)
            self.compute.submit((), self.accept)
            self._notify(ModelEvent())
            return
        pairs = [(s.window_id, s.roi_id)]
        pairs.extend((s.window_id, roi) for roi in self.comparison_rois)
        pairs.extend((w, s.roi_id) for w in self.windows if w != s.window_id)
        for window, roi in pairs:
            for spec in self.draft.readouts:
                try:
                    key = self.analysis.request_key(window, roi, spec.key)
                except KeyError:
                    # A sparse file may have no such channel for this ROI.
                    continue
                self._requests[window, roi, spec.key] = Request(
                    draft=self.analysis, window_id=window, key=key
                )
        self._cache.retain(self.wanted() + self._preview_origin)
        self._notify(ModelEvent())
        missing = tuple(
            r for r in self._requests.values() if self._cached(r.key) is None
        )
        self.compute.submit(missing, self.accept)

    def wanted(self) -> tuple[RequestKey, ...]:
        """Return the selection, its context ROIs, then its other windows."""
        return tuple(r.key for r in self._requests.values())

    @property
    def cached_count(self) -> int:
        """Count full measurements retained for display, preview and recent reuse."""
        return len(self._cache)

    def accept(self, key: RequestKey, measurement: ProjectMeasurement) -> bool:
        """Keep late results for undo, notifying only for still wanted inputs."""
        if measurement.key != key.observation:
            raise ValueError("Measurement belongs to a different observation.")
        # A rename or mapping change may preserve every measured value and
        # the request key. Never export an earlier import's provenance.
        obs = measurement.observation
        if obs is not None and not any(
            r.recording.recording_id == measurement.key.recording_id
            and r.recording.source == obs.source
            for r in self.draft.recordings
        ):
            return False
        self._cache.store(key, measurement)
        obs_key = key.observation
        request = self.request(obs_key.window_id, obs_key.roi_id, obs_key.readout)
        if request is None or request.key != key:
            return False
        self._notify(ModelEvent(completed=key))
        return True

    def _cached(self, key: RequestKey) -> ProjectMeasurement | None:
        return self._cache.lookup(
            key, self.draft.recording.source, self._resolved[key.observation.readout]
        )

    def request(self, window: str, roi: str, readout: str) -> Request | None:
        """Return None when this ROI lacks the channel for the readout."""
        return self._requests.get((window, roi, readout))

    def measurement(
        self, window: str, roi: str, readout: str
    ) -> ProjectMeasurement | None:
        """Look up only a result for the current draft, including its bounds."""
        if self.moving_bounds is not None and window in self.moving_windows:
            return None
        request = self.request(window, roi, readout)
        return self._cached(request.key) if request else None

    def for_readout(self, key: str) -> ProjectMeasurement | None:
        """Return a readout's result at the selected window and ROI."""
        s = self.selection
        return self.measurement(s.window_id, s.roi_id, key)

    @property
    def current(self) -> ProjectMeasurement | None:
        """Return the first readout in project order for single-trace callers."""
        return self.for_readout(self.draft.readouts[0].key)
