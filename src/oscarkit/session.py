"""One undoable draft for the settings and curation of every recording."""

from __future__ import annotations

import hashlib
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass, replace

import numpy as np

from oscarkit._changes import PendingChange
from oscarkit._changes import changes as _changes
from oscarkit._curation import (
    ProjectState,
    RecordingDecisions,
    Roi,
    SampleExclusion,
    WindowRoi,
    natural_id,
    source_rois,
)
from oscarkit.compute import analyze
from oscarkit.errors import ProjectError, SettingsError
from oscarkit.io import _named_rois
from oscarkit.model import (
    FromChannel,
    Observation,
    ObservationKey,
    ReadoutSpec,
    Recording,
    RoiOutlines,
    TimeBase,
    Window,
    build_observation,
)
from oscarkit.results import ObservationResult, Status
from oscarkit.settings import ProjectSettings, ReadoutSettings, settings_identity

Exclusion = WindowRoi


def _retain_outlines(
    old: RoiOutlines | None, new: RoiOutlines | None
) -> RoiOutlines | None:
    """Keep a matching original when importing normalized outlines."""
    if (
        old is not None
        and new is not None
        and new._source_bytes is None
        and (old.filename, old.sha256) == (new.filename, new.sha256)
    ):
        return replace(new, _source_bytes=old._source_bytes)
    return new


@dataclass(frozen=True, slots=True, kw_only=True)
class RequestKey:
    """Identify a measurement across edits, including native support and source data."""

    observation: ObservationKey
    bounds_s: tuple[float, float]
    settings_id: str
    source_digest: str
    sampling_interval_s: float
    exclusion_digest: str


@dataclass(frozen=True, slots=True, kw_only=True)
class ProjectMeasurement:
    """A planned observation, its curation and its result when included."""

    key: ObservationKey
    observation: Observation | None
    scopes: tuple[tuple[str, str], ...]
    result: ObservationResult | None
    diagnostic: str | None = None

    @property
    def status(self) -> Status:
        """Return the inclusion outcome or the calculation's support status."""
        if self.diagnostic is not None:
            return Status.ERROR
        return Status.EXCLUDED if self.result is None else self.result.support.status


@dataclass(frozen=True, slots=True)
class ReimportPlan:
    """Identify ROI changes that need a choice before replacing samples."""

    added: tuple[str, ...]
    missing: tuple[str, ...]
    ambiguous: tuple[str, ...]
    row_roles_need_confirmation: bool


@dataclass(frozen=True, slots=True)
class Draft:
    """Edit settings, windows and exclusions without changing the saved revision.

    Each edit returns a new draft. Undo and redo survive a save in the current
    process. Reopening a project starts a history at its saved decisions.
    """

    _current: ProjectState
    _saved: ProjectState
    base_revision: str | None = None
    _undo: tuple[ProjectState, ...] = ()
    _redo: tuple[ProjectState, ...] = ()
    _selected: str | None = None

    @classmethod
    def start(
        cls,
        recording: Recording,
        settings: ReadoutSettings | ProjectSettings | None = None,
        *,
        project_id: str | None = None,
        additional_recordings: tuple[Recording, ...] = (),
        readouts: tuple[ReadoutSpec, ...] | None = None,
        metadata_fields: tuple[str, ...] = (),
        windows: tuple[Window, ...] | None = None,
    ) -> Draft:
        """Start a project with shared readouts, without creating undo history.

        Additional recordings start with their own windows from marks.
        Explicit windows apply to the first recording.

        Supply curated windows or let interior protocol marks start new
        windows. Without interior marks, W1 spans the recording.
        """
        if readouts is None:
            channels = {c.channel: c.unit for c in recording.columns}
            for other in additional_recordings:
                if {c.channel for c in other.columns} != channels.keys():
                    raise ProjectError(
                        f"{other.recording_id} and {recording.recording_id} "
                        "have different channels. Supply shared readouts "
                        "or select workbooks with the same channels."
                    )
            keys = (
                tuple(r.key for r in settings.readouts)
                if isinstance(settings, ProjectSettings)
                else tuple(channels)
            )
            if set(keys) - channels.keys():
                raise ProjectError(
                    "Map each declared readout to an available source channel."
                )
            readouts = tuple(
                ReadoutSpec(key=k, label=k, expr=FromChannel(k), unit=channels[k])
                for k in keys
            )
        if not isinstance(settings, ProjectSettings):
            settings = ProjectSettings.from_readouts(
                {r.key: settings or ReadoutSettings() for r in readouts}
            )
        state = ProjectState(
            project_id or recording.recording_id,
            (
                RecordingDecisions.start(recording, windows),
                *(RecordingDecisions.start(r, None) for r in additional_recordings),
            ),
            settings,
            readouts,
            metadata_fields,
        )
        state.validate()
        return cls(state, state)

    @property
    def project_id(self) -> str:
        """Return the saved project identifier."""
        return self._current.project_id

    @property
    def readouts(self) -> tuple[ReadoutSpec, ...]:
        """Return the declared readout keys, source channels and units."""
        return self._current.readouts

    @property
    def metadata_fields(self) -> tuple[str, ...]:
        """Return the declared recording metadata columns."""
        return self._current.metadata_fields

    @property
    def recordings(self) -> tuple[RecordingDecisions, ...]:
        """Return all imported recordings with their curation."""
        return self._current.recordings

    @property
    def current(self) -> RecordingDecisions:
        """Return the selected recording and its curation."""
        return next(
            (r for r in self.recordings if r.recording.recording_id == self._selected),
            self.recordings[0],
        )

    @property
    def recording(self) -> Recording:
        """Return the selected native recording."""
        return self.current.recording

    def select_recording(self, recording_id: str) -> Draft:
        """Select a recording without changing the saved work or undo history."""
        if not any(r.recording.recording_id == recording_id for r in self.recordings):
            raise KeyError(recording_id)
        return replace(self, _selected=recording_id)

    def add_recording(
        self,
        recording: Recording,
        *,
        metadata: Mapping[str, str] | None = None,
        windows: tuple[Window, ...] | None = None,
    ) -> Draft:
        """Add a recording with explicit windows or the same defaults as start."""
        entry = replace(
            RecordingDecisions.start(recording, windows),
            metadata=tuple((metadata or {}).items()),
        )
        return self._edit(replace(self._current, recordings=(*self.recordings, entry)))

    def _edit_recording(self, updated: RecordingDecisions) -> Draft:
        return self._edit(
            replace(
                self._current,
                recordings=tuple(
                    updated if r is self.current else r for r in self.recordings
                ),
            )
        )

    def set_recording(
        self,
        *,
        include: bool,
        reason: str = "",
        notes: str | None = None,
        metadata: Mapping[str, str] | None = None,
    ) -> Draft:
        """Set inclusion and its reason, and optionally notes and declared metadata."""
        current = self.current
        return self._edit_recording(
            replace(
                current,
                include=include,
                reason=reason,
                notes=current.notes if notes is None else notes,
                metadata=current.metadata
                if metadata is None
                else tuple(metadata.items()),
            )
        )

    def edit_metadata(
        self,
        updates: Mapping[str, Mapping[str, str]] | None = None,
        *,
        add_fields: Sequence[str] = (),
        remove_fields: Sequence[str] = (),
    ) -> Draft:
        """Edit recording metadata across the project in one undoable step.

        Parameters
        ----------
        updates
            Recording IDs mapped to field names and text. An empty string
            clears one value. Omitted cells keep their values.
        add_fields
            New field names to append. Each must be a distinct identifier.
        remove_fields
            Fields to remove together with their values for all recordings.

        Returns
        -------
        Draft
            The updated draft with the same selection.
        """
        updates = updates or {}
        existing = self.metadata_fields
        if isinstance(add_fields, str) or isinstance(remove_fields, str):
            raise ProjectError("Supply a list or tuple of metadata fields.")
        removed = set(remove_fields)
        if (
            len(removed) != len(remove_fields)
            or removed - set(existing)
            or removed.intersection(add_fields)
        ):
            raise ProjectError("Remove only existing fields, once each.")
        fields = tuple(k for k in existing if k not in removed) + tuple(add_fields)
        declared = set(fields)
        if updates.keys() - {d.recording.recording_id for d in self.recordings}:
            raise ProjectError("Use existing recording IDs for metadata edits.")
        entries = []
        for entry in self.recordings:
            edits = updates.get(entry.recording.recording_id, {})
            if edits.keys() - declared:
                raise ProjectError("Use declared metadata fields for recording edits.")
            if edits or removed:
                values = {k: v for k, v in entry.metadata if k not in removed}
                values.update(edits)
                entry = replace(entry, metadata=tuple(values.items()))
            entries.append(entry)
        return self._edit(
            replace(self._current, metadata_fields=fields, recordings=tuple(entries))
        )

    def set_roi_outlines(self, outlines: RoiOutlines | None) -> Draft:
        """Attach verified pixel outlines or remove them from the selected recording."""
        attached = _retain_outlines(self.recording.roi_outlines, outlines)
        recording = replace(self.recording, roi_outlines=attached)
        return self._edit_recording(replace(self.current, recording=recording))

    def set_roi(self, roi: Roi) -> Draft:
        """Edit a source ROI's label, parent, inclusion, reason and notes."""
        if roi.roi_id not in {r.roi_id for r in self.current.rois}:
            raise ProjectError("Choose an existing source ROI.")
        return self._edit_recording(
            replace(
                self.current,
                rois=tuple(
                    roi if r.roi_id == roi.roi_id else r for r in self.current.rois
                ),
            )
        )

    def set_roi_parents(self, updates: Mapping[str, Mapping[str, str | None]]) -> Draft:
        """Apply reviewed parent assignments across recordings as one edit.

        Map recording IDs to ROI IDs and their new parent IDs. Use None to
        clear a parent. Omitted ROIs keep all their decisions. Validate the
        resulting families together so a failed edit changes no recording.
        """
        if updates.keys() - {d.recording.recording_id for d in self.recordings}:
            raise ProjectError("Use existing recording IDs for parent assignments.")
        entries = []
        for entry in self.recordings:
            edits = updates.get(entry.recording.recording_id)
            if edits:
                if edits.keys() - {r.roi_id for r in entry.rois}:
                    raise ProjectError("Choose an existing source ROI.")
                rois = tuple(
                    replace(r, parent_id=edits[r.roi_id]) if r.roi_id in edits else r
                    for r in entry.rois
                )
                entry = replace(entry, rois=rois)
            entries.append(entry)
        return self._edit(replace(self._current, recordings=tuple(entries)))

    def set_sample_exclusions(self, rules: tuple[SampleExclusion, ...]) -> Draft:
        """Replace this recording's explicit full-clock sample rules."""
        return self._edit_recording(replace(self.current, sample_exclusions=rules))

    def set_sampling_interval(self, sampling_interval_s: float | None) -> Draft:
        """Set the selected recording's sampling interval in seconds.

        Pass None to infer it again from the full source clock. This can
        change which samples an after-gap exclusion covers in any window.
        """
        axis = self.recording.timebase
        updated = TimeBase.from_seconds(
            axis.time_s,
            reset_s=axis.elapsed_zero_s if axis.origin == "clock_reset" else None,
            sampling_interval_s=sampling_interval_s,
        )
        recording = replace(self.recording, timebase=updated)
        return self._edit_recording(replace(self.current, recording=recording))

    def settings_for(self, readout: str) -> ReadoutSettings:
        """Resolve shared and local settings for this observation's readout."""
        return self.settings_file.for_readout(readout)

    @property
    def settings_file(self) -> ProjectSettings:
        """Return shared and per-readout settings, with notes."""
        return self._current.settings

    @property
    def windows(self) -> tuple[Window, ...]:
        """Return the decision windows in chronological order."""
        return self.current.windows

    @property
    def exclusions(self) -> tuple[Exclusion, ...]:
        """Return the current exclusions with their reasons."""
        return tuple(r for r in self.current.window_rois if not r.include)

    @property
    def dirty(self) -> bool:
        """Return whether the current decisions differ from the saved ones."""
        return self._current != self._saved

    def pending_changes(self) -> tuple[PendingChange, ...]:
        """List net edits since opening, starting or saving the project."""
        return tuple(_changes(self._saved, self._current))

    @property
    def can_undo(self) -> bool:
        """Return whether the current session has an edit to undo."""
        return bool(self._undo)

    @property
    def can_redo(self) -> bool:
        """Return whether the latest undone edit can be reapplied."""
        return bool(self._redo)

    def _edit(self, state: ProjectState) -> Draft:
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

    def set_window(self, window: Window, *related: Window) -> Draft:
        """Set named windows together, validating their inclusive bounds in one edit."""
        edits = (window, *related)
        names = {w.window_id for w in edits}
        if len(names) != len(edits):
            raise ProjectError("Supply each window only once per edit.")
        kept = tuple(w for w in self.windows if w.window_id not in names)
        return self._edit_recording(replace(self.current, windows=kept + edits))

    def unused_bounds(self) -> tuple[float, float] | None:
        """Find the first stretch of recorded samples outside all windows."""
        clock = self.recording.timebase
        time = clock.time_s
        first = 0
        for window in self.windows:
            span = clock.index_range(window.start_s, window.end_s)
            if first < span.start:
                stop = span.start
                break
            first = span.stop
        else:
            stop = len(time)
        if first == stop:
            return None
        start, end = float(time[first]), float(time[stop - 1])
        if start == end:
            # One unassigned sample still needs a positive span.
            if stop < len(time):
                end += (float(time[stop]) - end) / 2
            else:
                start -= (start - float(time[first - 1])) / 2
        return start, end

    def set_settings(
        self,
        settings: ReadoutSettings | ProjectSettings,
        *,
        readout: str | None = None,
    ) -> Draft:
        """Replace the settings file or update a single readout and shared fields."""
        if isinstance(settings, ReadoutSettings):
            if readout is None and len(self.settings_file.readouts) > 1:
                raise SettingsError("readouts: choose the readout to update.")
            settings = self.settings_file.with_readout(
                readout or self.settings_file.readouts[0].key, settings
            )
        return self._edit(replace(self._current, settings=settings))

    def exclude(self, window_id: str, roi_id: str, reason: str) -> Draft:
        """Exclude an ROI in the named window, keeping any local notes."""
        current = self.window_roi(window_id, roi_id)
        return self.set_window_roi(
            replace(current, include=False, reason=reason.strip())
        )

    def window_roi(self, window_id: str, roi_id: str) -> WindowRoi:
        """Return the local decision, independent of broader exclusions."""
        for row in self.current.window_rois:
            if row.window_id == window_id and row.roi_id == roi_id:
                return row
        if not any(w.window_id == window_id for w in self.windows) or not any(
            r.roi_id == roi_id for r in self.current.rois
        ):
            raise ProjectError("Choose an existing window and ROI.")
        return WindowRoi(window_id, roi_id, include=True)

    def set_window_roi(self, decision: WindowRoi) -> Draft:
        """Set a local decision, omitting included rows without notes or a reason."""
        key = decision.window_id, decision.roi_id
        rows = {(r.window_id, r.roi_id): r for r in self.current.window_rois}
        if decision.include is True and not decision.reason and not decision.notes:
            # Empty rows would incorrectly require a match on later re-import.
            if key not in rows:
                self.window_roi(*key)  # Check both IDs even for a no-op.
                return self
            del rows[key]
        else:
            rows[key] = decision
        return self._edit_recording(
            replace(self.current, window_rois=tuple(rows.values()))
        )

    def _window(self, key: str) -> Window:
        for window in self.windows:
            if window.window_id == key:
                return window
        raise KeyError(key)

    def exclusion_reason(self, window_id: str, roi_id: str) -> str | None:
        """Return all applicable reasons in broad-to-narrow order."""
        scopes = self.current.exclusion_scopes(self._window(window_id), roi_id)
        return "; ".join(reason for _, reason in scopes) or None

    def observation(self, window_id: str, roi_id: str, channel: str) -> Observation:
        """Select native data and the sample mask for a declared readout."""
        spec = next((r for r in self.readouts if r.key == channel), None)
        if spec is None:
            raise KeyError(channel)
        return build_observation(
            self.recording,
            self._window(window_id),
            roi_id,
            spec,
            excluded=self.current.sample_mask(channel, roi_id),
        )

    def measure(
        self,
        window_id: str,
        roi_id: str,
        readout: str,
        *,
        capture_error: bool = False,
    ) -> ProjectMeasurement:
        """Apply curation before measuring an included observation."""
        scopes = self.current.exclusion_scopes(self._window(window_id), roi_id)
        if readout not in {r.key for r in self.readouts}:
            raise KeyError(readout)
        try:
            obs = self.observation(window_id, roi_id, readout)
        except KeyError:
            if not scopes:
                raise
            key = ObservationKey(
                recording_id=self.recording.recording_id,
                window_id=window_id,
                roi_id=roi_id,
                readout=readout,
            )
            return ProjectMeasurement(
                key=key, observation=None, scopes=scopes, result=None
            )
        result = None
        if not scopes:
            try:
                result = analyze(obs, self.settings_for(readout))
            except Exception as exc:
                if not capture_error:
                    raise
                return ProjectMeasurement(
                    key=obs.key,
                    observation=obs,
                    scopes=scopes,
                    result=None,
                    diagnostic=f"{type(exc).__name__}: {exc}",
                )
        return ProjectMeasurement(
            key=obs.key, observation=obs, scopes=scopes, result=result
        )

    def request_key(self, window_id: str, roi_id: str, readout: str) -> RequestKey:
        """Identify the samples, source rows, bounds, settings and exclusions."""
        window = self._window(window_id)
        scopes = self.current.exclusion_scopes(window, roi_id)
        axis = self.recording.timebase
        bounds = (window.start_s, window.end_s)
        source = hashlib.sha256(self.recording.source.sha256.encode())
        digest = hashlib.sha256(repr(scopes).encode())
        try:
            obs = self.observation(window_id, roi_id, readout)
        except KeyError:
            # An excluded ROI may lack the readout's channel. It has no samples.
            if not scopes:
                raise
            key = ObservationKey(
                recording_id=self.recording.recording_id,
                window_id=window_id,
                roi_id=roi_id,
                readout=readout,
            )
        else:
            key = obs.key
            stop = obs.sample_offset + obs.time_s.size
            source.update(np.array([obs.sample_offset, stop]).tobytes())
            source.update(np.asarray(obs.source_rows, dtype=np.int64).tobytes())
            source.update(obs.time_s.tobytes())
            source.update(obs.values.tobytes())
            source.update(obs.unit.encode())
            digest.update(obs.excluded.tobytes())
        return RequestKey(
            observation=key,
            bounds_s=bounds,
            settings_id=settings_identity(self.settings_for(readout)),
            sampling_interval_s=axis.sampling_interval_s,
            source_digest=source.hexdigest(),
            exclusion_digest=digest.hexdigest(),
        )

    def planned(
        self, *, include_pending: bool = False
    ) -> Iterator[tuple[Draft, Window, Roi, ReadoutSpec]]:
        """Iterate feature rows, including explicit exclusions with their reasons.

        Set include_pending for the complete inventory. Unassigned ROIs in
        each recording's pending_roi_parents are available for inspection
        but require a decision before contributing features.
        """
        for entry in self.recordings:
            selected = self.select_recording(entry.recording.recording_id)
            pending = {} if include_pending else entry.pending_roi_parents
            for window in entry.windows:
                for roi in entry.rois:
                    if roi.roi_id in pending:
                        continue
                    for readout in self.readouts:
                        yield selected, window, roi, readout

    def _reimport_interval(self, recording: Recording) -> Recording:
        declared = self.recording.timebase.declared_interval_s
        if declared is None or recording.timebase.declared_interval_s is not None:
            return recording
        return replace(
            recording,
            timebase=replace(
                recording.timebase,
                sampling_interval_s=declared,
                declared_interval_s=declared,
                uses_rounded_interval=False,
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
            recording,
            recording_id=self.recording.recording_id,
            _source_bytes=self.recording._source_bytes,
            roi_outlines=self.recording.roi_outlines,
            # A newly available report cannot move a positional column.
            import_issues=self.recording.import_issues,
        )
        named = _named_rois(self.recording) & _named_rois(recording)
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
        roi_mapping: Mapping[str, str | None] | None = None,
        confirm_row_roles: bool = False,
        use_inferred_interval: bool = False,
    ) -> Draft:
        """Stage a replacement source using confirmed old-to-new ROI matches.

        Map missing or ambiguous IDs explicitly. A None target accepts the
        removal of an ROI that has no exclusion. Read row overrides from the
        replacement import and confirm them if the source digest changed.
        Recheck attached outlines against the replacement workbook boxes.
        """
        if not use_inferred_interval:
            recording = self._reimport_interval(recording)
        plan = self.preview_reimport(
            recording, use_inferred_interval=use_inferred_interval
        )
        old = {c.roi_id for c in self.recording.columns}
        new = {c.roi_id for c in recording.columns}
        supplied = dict(roi_mapping or {})
        unresolved = (set(plan.missing) | set(plan.ambiguous)) - supplied.keys()
        if unresolved:
            raise ValueError(
                "Map these existing ROIs explicitly: " + ", ".join(sorted(unresolved))
            )
        if plan.row_roles_need_confirmation and not confirm_row_roles:
            raise ValueError("Confirm the row overrides for the replacement source.")
        if supplied.keys() - old:
            raise ValueError("Map only ROIs from the existing recording.")
        mapping = {roi: supplied.get(roi, roi) for roi in old}
        targets = [roi for roi in mapping.values() if roi is not None]
        if set(targets) - new or len(set(targets)) != len(targets):
            raise ValueError("Choose a distinct replacement ROI for each match.")

        def transfer(roi_id: str) -> str:
            target = mapping[roi_id]
            if target is None:
                raise ProjectError(
                    f"Map {roi_id} to a replacement to keep its decision."
                )
            return target

        rois = {r.roi_id: r for r in source_rois(recording)}
        for roi in self.current.rois:
            target = mapping[roi.roi_id]
            if target is None:
                if (
                    roi.parent_id
                    or not roi.include
                    or roi.notes
                    or roi.label != roi.roi_id
                ):
                    transfer(roi.roi_id)
                continue
            rois[target] = replace(
                roi,
                roi_id=target,
                label=target if roi.label == roi.roi_id else roi.label,
                parent_id=transfer(roi.parent_id) if roi.parent_id else None,
            )
        rows = tuple(
            replace(r, roi_id=transfer(r.roi_id)) for r in self.current.window_rois
        )
        rules = tuple(
            replace(r, roi_id=transfer(r.roi_id)) if r.roi_id is not None else r
            for r in self.current.sample_exclusions
        )
        # An export can provide the same signals without the raw file.
        # Preserve a verified copy for Save as before the project is reopened.
        previous = self.recording
        old_source, new_source = previous.source, recording.source
        if recording._source_bytes is None and (
            old_source.filename,
            old_source.sha256,
        ) == (
            new_source.filename,
            new_source.sha256,
        ):
            recording = replace(recording, _source_bytes=previous._source_bytes)
        outlines = _retain_outlines(previous.roi_outlines, recording.roi_outlines)
        return self._edit_recording(
            replace(
                self.current,
                recording=replace(
                    recording,
                    recording_id=previous.recording_id,
                    roi_outlines=outlines or previous.roi_outlines,
                ),
                rois=tuple(rois[key] for key in sorted(rois, key=natural_id)),
                window_rois=rows,
                sample_exclusions=rules,
            )
        )
