"""Undoable decisions for one imported recording."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, replace

from oscarkit.errors import SettingsError
from oscarkit.io import _named_regions
from oscarkit.model import (
    FromChannel,
    Observation,
    ReadoutSpec,
    Recording,
    Window,
    build_observation,
)
from oscarkit.settings import AnalysisSettings, ProjectSettings


@dataclass(frozen=True, slots=True)
class Exclusion:
    """Exclude one region in one window across all its channels."""

    window_id: str
    roi_id: str
    reason: str


@dataclass(frozen=True, slots=True)
class ReimportPlan:
    """Identify region changes that need a choice before replacing samples."""

    added: tuple[str, ...]
    missing: tuple[str, ...]
    ambiguous: tuple[str, ...]
    row_roles_need_confirmation: bool


@dataclass(frozen=True, slots=True)
class _State:
    recording: Recording
    settings: ProjectSettings
    windows: tuple[Window, ...] = ()
    exclusions: tuple[Exclusion, ...] = ()

    def validate(self) -> None:
        seen = set()
        previous_stop = 0
        for window in sorted(self.windows, key=lambda w: w.start_s):
            if not window.window_id.strip() or window.window_id in seen:
                raise ValueError("Give each window a distinct name.")
            seen.add(window.window_id)
            samples = self.recording.timebase.index_range(window.start_s, window.end_s)
            if samples.start < previous_stop:
                raise ValueError("A sample cannot belong to two windows.")
            previous_stop = samples.stop
            crosses = any(
                window.start_s < mark.time_s < window.end_s
                for mark in self.recording.marks
            )
            if crosses and not (window.allow_mark_crossing and window.note.strip()):
                raise ValueError("Allow crossing the protocol mark and enter a note.")
        rois = {column.roi_id for column in self.recording.columns}
        scopes = set()
        for exclusion in self.exclusions:
            scope = (exclusion.window_id, exclusion.roi_id)
            if scope in scopes or scope[0] not in seen or scope[1] not in rois:
                raise ValueError(
                    "Each exclusion must identify a distinct window and region."
                )
            if not exclusion.reason.strip():
                raise ValueError("Enter a reason for the exclusion.")
            scopes.add(scope)


@dataclass(frozen=True, slots=True)
class Draft:
    """Edit settings, windows and exclusions without changing the saved revision.

    Each edit returns a new draft. Undo and redo survive a save in the current
    process. Reopening a project starts a history at its saved decisions.
    """

    _current: _State
    _saved: _State
    base_revision: str | None = None
    _undo: tuple[_State, ...] = ()
    _redo: tuple[_State, ...] = ()

    @classmethod
    def start(
        cls,
        recording: Recording,
        settings: ProjectSettings | AnalysisSettings | None = None,
    ) -> Draft:
        """Start an in-memory session with the full recording available to browse."""
        if not isinstance(settings, ProjectSettings):
            settings = ProjectSettings.from_readouts(
                {c.channel: settings or AnalysisSettings() for c in recording.columns}
            )
        state = _State(recording, settings)
        return cls(state, state)

    @property
    def recording(self) -> Recording:
        """Return the source currently used by the draft."""
        return self._current.recording

    @property
    def settings(self) -> AnalysisSettings:
        """Return the current analysis settings."""
        recipes = self.settings_file.readouts
        first = self.settings_for(recipes[0].key)
        if any(self.settings_for(r.key) != first for r in recipes[1:]):
            raise SettingsError(
                "readouts: select the observation's recipe with settings_for."
            )
        return first

    def settings_for(self, readout: str) -> AnalysisSettings:
        """Resolve shared and local settings for this observation's readout."""
        return self.settings_file.for_readout(readout)

    @property
    def settings_file(self) -> ProjectSettings:
        """Return shared and per-readout settings, with notes."""
        return self._current.settings

    @property
    def windows(self) -> tuple[Window, ...]:
        """Return the decision windows in chronological order."""
        return self._current.windows

    @property
    def exclusions(self) -> tuple[Exclusion, ...]:
        """Return the current exclusions with their reasons."""
        return self._current.exclusions

    @property
    def dirty(self) -> bool:
        """Return whether the current decisions differ from the saved ones."""
        return self._current != self._saved

    @property
    def can_undo(self) -> bool:
        """Return whether the current session has an edit to undo."""
        return bool(self._undo)

    @property
    def can_redo(self) -> bool:
        """Return whether the latest undone edit can be reapplied."""
        return bool(self._redo)

    def _edit(self, state: _State) -> Draft:
        if state == self._current:
            return self
        state.validate()
        return replace(
            self, _current=state, _undo=(*self._undo, self._current), _redo=()
        )

    def undo(self) -> Draft:
        """Undo the latest edit."""
        if not self._undo:
            return self
        return replace(
            self,
            _current=self._undo[-1],
            _undo=self._undo[:-1],
            _redo=(*self._redo, self._current),
        )

    def redo(self) -> Draft:
        """Reapply the latest undone edit."""
        if not self._redo:
            return self
        return replace(
            self,
            _current=self._redo[-1],
            _undo=(*self._undo, self._current),
            _redo=self._redo[:-1],
        )

    def set_window(self, window: Window) -> Draft:
        """Create or change a named window with inclusive bounds in seconds."""
        windows = [w for w in self.windows if w.window_id != window.window_id]
        windows.append(window)
        windows.sort(key=lambda w: w.start_s)
        return self._edit(replace(self._current, windows=tuple(windows)))

    def set_settings(
        self,
        settings: AnalysisSettings | ProjectSettings,
        *,
        readout: str | None = None,
    ) -> Draft:
        """Replace the settings file or update a single readout and shared fields."""
        if isinstance(settings, AnalysisSettings):
            if readout is None and len(self.settings_file.readouts) > 1:
                raise SettingsError("readouts: choose the readout to update.")
            settings = self.settings_file.with_readout(
                readout or self.settings_file.readouts[0].key, settings
            )
        return self._edit(replace(self._current, settings=settings))

    def exclude(self, window_id: str, roi_id: str, reason: str) -> Draft:
        """Exclude a region in the named window, or update its reason."""
        exclusions = {(e.window_id, e.roi_id): e for e in self.exclusions}
        exclusions[window_id, roi_id] = Exclusion(window_id, roi_id, reason.strip())
        return self._edit(replace(self._current, exclusions=tuple(exclusions.values())))

    def exclusion_reason(self, window_id: str | None, roi_id: str) -> str | None:
        """Return the specific reason for excluding this region in this window."""
        return next(
            (
                e.reason
                for e in self.exclusions
                if (e.window_id, e.roi_id) == (window_id, roi_id)
            ),
            None,
        )

    def observation(
        self, window_id: str | None, roi_id: str, channel: str
    ) -> Observation:
        """Build a native observation for a saved window or the full trace."""
        window = None
        if window_id is not None:
            window = next((w for w in self.windows if w.window_id == window_id), None)
            if window is None:
                raise KeyError(window_id)
        column = next(
            (
                c
                for c in self.recording.columns
                if (c.roi_id, c.channel) == (roi_id, channel)
            ),
            None,
        )
        if column is None:
            raise KeyError((channel, roi_id))
        return build_observation(
            self.recording,
            window,
            roi_id,
            ReadoutSpec(
                key=channel,
                label=column.label,
                expr=FromChannel(channel),
                unit=column.unit,
            ),
            exclusion_reason=self.exclusion_reason(window_id, roi_id),
        )

    def _reimport_interval(self, recording: Recording) -> Recording:
        declared = self.recording.timebase.declared_interval_s
        if declared is None or recording.timebase.declared_interval_s is not None:
            return recording
        return replace(
            recording,
            timebase=replace(
                recording.timebase, cadence_s=declared, declared_interval_s=declared
            ),
        )

    def preview_reimport(
        self, recording: Recording, *, use_inferred_interval: bool = False
    ) -> ReimportPlan:
        """Compare identifiers without transferring any decisions."""
        if not use_inferred_interval:
            recording = self._reimport_interval(recording)
        old = {c.roi_id for c in self.recording.columns}
        new = {c.roi_id for c in recording.columns}
        identical = self.recording == replace(
            recording, recording_id=self.recording.recording_id
        )
        named = _named_regions(self.recording) & _named_regions(recording)
        return ReimportPlan(
            added=tuple(sorted(new - old)),
            missing=tuple(sorted(old - new)),
            ambiguous=() if identical else tuple(sorted((old & new) - named)),
            row_roles_need_confirmation=(
                self.recording.source.sha256 != recording.source.sha256
                and bool(recording.source.selection.row_roles)
            ),
        )

    def reimport_recording(
        self,
        recording: Recording,
        *,
        region_mapping: Mapping[str, str | None] | None = None,
        confirm_row_roles: bool = False,
        use_inferred_interval: bool = False,
    ) -> Draft:
        """Stage a replacement source using confirmed old-to-new region matches.

        Map missing or ambiguous IDs explicitly. A None target accepts the
        removal of a region that has no exclusion. Read row overrides from the
        replacement import and confirm them if the source digest changed.
        """
        if not use_inferred_interval:
            recording = self._reimport_interval(recording)
        plan = self.preview_reimport(
            recording, use_inferred_interval=use_inferred_interval
        )
        old = {c.roi_id for c in self.recording.columns}
        new = {c.roi_id for c in recording.columns}
        supplied = dict(region_mapping or {})
        unresolved = (set(plan.missing) | set(plan.ambiguous)) - supplied.keys()
        if unresolved:
            raise ValueError(
                "Map these existing regions explicitly: "
                + ", ".join(sorted(unresolved))
            )
        if plan.row_roles_need_confirmation and not confirm_row_roles:
            raise ValueError("Confirm the row overrides for the replacement source.")
        if supplied.keys() - old:
            raise ValueError("Map only regions from the existing recording.")
        mapping = {roi: supplied.get(roi, roi) for roi in old}
        targets = [roi for roi in mapping.values() if roi is not None]
        if set(targets) - new or len(set(targets)) != len(targets):
            raise ValueError("Choose a distinct replacement region for each match.")
        exclusions = []
        for exclusion in self.exclusions:
            target = mapping[exclusion.roi_id]
            if target is None:
                raise ValueError(
                    f"Map {exclusion.roi_id} to a replacement to keep its exclusion."
                )
            exclusions.append(replace(exclusion, roi_id=target))
        return self._edit(
            replace(
                self._current,
                recording=replace(recording, recording_id=self.recording.recording_id),
                exclusions=tuple(exclusions),
            )
        )
