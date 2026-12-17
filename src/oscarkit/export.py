"""Export versioned measurement tables, provenance and saved project decisions."""

from __future__ import annotations

import csv
import hashlib
import json
import subprocess
import tomllib
from collections.abc import Iterable, Iterator, Mapping
from contextlib import ExitStack
from dataclasses import asdict, dataclass, replace
from importlib.metadata import distribution, version
from importlib.resources import files
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import TYPE_CHECKING
from uuid import uuid4

import numpy as np

from oscarkit._columns import Cell, Column, column_catalog, feature_columns, projected
from oscarkit._curation import Roi
from oscarkit._files import rename_new
from oscarkit._support import contiguous_runs
from oscarkit.compute import ObservationResult
from oscarkit.errors import ProjectError
from oscarkit.model import Observation, ObservationKey, ReadoutSpec, SourceInfo, Window
from oscarkit.results import DetectorEvent, EdgeTiming, Status
from oscarkit.settings import (
    SETTINGS_SCHEMA_VERSION,
    ProjectSettings,
    ReadoutSettings,
    _sections,
    settings_identity,
)

if TYPE_CHECKING:
    from oscarkit.project import Project
    from oscarkit.session import Draft

EXPORT_SCHEMA_VERSION = 2


@dataclass(frozen=True, slots=True)
class _Entry:
    key: ObservationKey
    settings: ReadoutSettings
    raw_unit: str
    observation: Observation | None
    result: ObservationResult | None
    labels: dict[str, Cell]
    inventory: dict[str, Cell]
    source: SourceInfo | None = None
    diagnostic: str | None = None


def _base(entry: _Entry) -> dict[str, Cell]:
    key = entry.key
    unit = (
        "1"
        if entry.settings.resolved_baseline.correction == "fractional"
        else entry.raw_unit
    )
    return {
        "recording_id": key.recording_id,
        "window_id": key.window_id,
        "roi_id": key.roi_id,
        "readout_key": key.readout,
        "raw_unit": entry.raw_unit,
        "unit": unit,
        "settings_id": settings_identity(entry.settings),
        "condition": None,
        "window_start_s": None,
        "window_end_s": None,
        **entry.labels,
    }


def _standalone(result: ObservationResult) -> _Entry:
    obs = result.observation
    return _Entry(obs.key, result.settings, obs.unit, obs, result, {}, {})


def _features(entry: _Entry, columns: tuple[Column, ...]) -> dict[str, Cell]:
    row = _base(entry)
    if entry.result is None:
        row.update(
            status=Status.ERROR if entry.diagnostic is not None else Status.EXCLUDED,
            exclusion_reason=entry.inventory["exclusion_reason"],
        )
    else:
        row.update(
            (column.name, projected(entry.result, column.path))
            for column in columns
            if column.path
        )
    row["diagnostic"] = entry.diagnostic
    row.setdefault("exclusion_reason", None)
    return row


def features(result: ObservationResult) -> dict[str, Cell]:
    """Return the standalone feature row with native scalar types and missing values."""
    return _features(_standalone(result), feature_columns((result.settings,)))


def _provenance() -> dict[str, object]:
    dist = distribution("oscarkit")
    direct = json.loads(dist.read_text("direct_url.json") or "{}")
    if direct.get("vcs_info", {}).get("commit_id"):
        return {"revision": direct["vcs_info"]["commit_id"], "dirty": False}
    root = Path(__file__).resolve().parents[2]
    if (root / ".git").exists() and (root / "src" / "oscarkit" / "export.py").is_file():
        try:
            rev = subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip()
            dirty = bool(
                subprocess.check_output(["git", "status", "--porcelain"], cwd=root)
            )
        except (OSError, subprocess.CalledProcessError):
            pass
        else:
            return {"revision": rev, "dirty": dirty}
    resource = files("oscarkit").joinpath("_build_info.json")
    if resource.is_file():
        metadata: dict[str, object] = json.loads(resource.read_bytes())
        return metadata
    return {"revision": None, "dirty": None}


def _event(event: DetectorEvent, obs: Observation, kind: str) -> dict[str, Cell]:
    row = asdict(event)
    row["record_type"] = kind
    row["sample_index"] = row.pop("sample")
    row["source_row"] = (
        obs.source.sample_rows[event.sample]
        if obs.source is not None and obs.source.sample_rows
        else None
    )
    return row


def _timing_records(
    timing: EdgeTiming, scope: str
) -> Iterator[tuple[str, dict[str, Cell]]]:
    for interval in timing.intervals:
        duration = interval.duration_s
        yield (
            "timing_intervals",
            {
                **asdict(interval),
                "timing_scope": scope,
                "up_to_up_s": duration if interval.crossing == "up" else None,
                "down_to_down_s": duration if interval.crossing == "down" else None,
                "crossing_to_crossing_s": duration,
            },
        )


def _records(
    result: ObservationResult, spectra: bool
) -> Iterator[tuple[str, dict[str, Cell]]]:
    for detector in (result.peak, result.plateau):
        prefix = {"detector": detector.detector}
        for seg in detector.segments:
            segment = {
                k: getattr(seg, k)
                for k in (
                    "segment",
                    "start",
                    "stop",
                    "start_s",
                    "end_s",
                    "status",
                    "analyzed_duration_s",
                    "smoothing",
                    "cutoff_hz",
                    "guide_status",
                    "lower",
                    "upper",
                    "reversal_threshold",
                    "up_threshold",
                    "down_threshold",
                    "initial_state",
                )
            }
            yield (
                "segments",
                {
                    **prefix,
                    **segment,
                    "record_type": "segment",
                    "timing_crossing": seg.timing.crossing,
                    "timing_status": seg.timing.status,
                    "period_supported": seg.timing.period_supported,
                    "runs": json.dumps(seg.runs, separators=(",", ":")),
                    "search_low_hz": seg.search_range_hz[0]
                    if seg.search_range_hz
                    else None,
                    "search_high_hz": seg.search_range_hz[1]
                    if seg.search_range_hz
                    else None,
                },
            )
            for e in seg.events:
                yield "events", _event(e, result.observation, "event")
            for e in seg.extrema:
                yield "points", _event(e, result.observation, "point")
            for c in (*seg.cycles, *seg.rejected_cycles):
                yield (
                    "cycles",
                    {
                        **asdict(c),
                        "record_type": "cycle",
                        **{
                            k: getattr(c, k)
                            for k in (
                                "trough_to_trough_s",
                                "up_to_up_s",
                                "up_to_down_s",
                                "outside_span_s",
                                "up_to_down_fraction",
                            )
                        },
                    },
                )
            for state in seg.states:
                yield "states", {**prefix, "record_type": "state", **asdict(state)}
            yield from _timing_records(seg.timing, "segment")
        yield from _timing_records(detector.timing, "pooled")
    if spectra:
        spec = result.spectrum
        for frequency, density in zip(spec.frequency_hz, spec.psd, strict=True):
            yield (
                "spectra",
                {
                    "estimator": "hann",
                    "estimator_role": "reference",
                    "frequency_hz": float(frequency),
                    "density": float(density),
                    "density_unit": spec.psd_unit,
                },
            )


def _manifest_entry(entry: _Entry) -> dict[str, object]:
    obs, result = entry.observation, entry.result
    source = obs.source if obs is not None else entry.source
    data: dict[str, object] = {
        "observation": {
            "recording_id": entry.key.recording_id,
            "window_id": entry.key.window_id,
            "roi_id": entry.key.roi_id,
            "readout_key": entry.key.readout,
        },
        "diagnostic": entry.diagnostic,
        "settings_id": settings_identity(entry.settings),
        "settings": asdict(entry.settings),
        "raw_unit": entry.raw_unit,
        "unit": _base(entry)["unit"],
        "exclusion_reason": entry.inventory.get("exclusion_reason"),
        "sample_slice": None,
        "source": None
        if source is None
        else {**asdict(source), "attributes": dict(source.attributes)},
        "sampling_interval_s": None,
        "excluded_spans": None,
        "excluded_sample_ranges": None,
    }
    if obs is not None:
        data.update(
            sample_slice=[obs.sample_offset, obs.sample_offset + obs.time_s.size],
            sampling_interval_s=obs.sampling_interval_s,
            excluded_sample_ranges=[
                [obs.sample_offset + int(run[0]), obs.sample_offset + int(run[-1]) + 1]
                for run in contiguous_runs(np.flatnonzero(obs.excluded))
            ],
        )
    if result is None:
        return data
    peak = result.peak
    data.update(
        support_slice=peak.sample_slice,
        reference_segment=peak.reference_segment,
        excluded_spans=[asdict(span) for span in result.support.excluded_spans],
        support_segments=[
            {
                "segment": s.segment,
                "sample_slice": s.sample_slice,
                "observed_slices": s.runs,
                "analyzed_duration_s": s.analyzed_duration_s,
                "filter_grid": asdict(s.filter_grid) if s.filter_grid else None,
                "status": s.status,
            }
            for s in peak.segments
        ],
        baseline_level=result.baseline_level,
        baseline={
            "status": result.baseline.status,
            "n_unfitted": result.baseline.n_unfitted,
            "n_zero_denominator": result.baseline.n_zero_denominator,
            "pieces": [asdict(p) for p in result.baseline.pieces],
        },
    )
    return data


def _cell(value: object) -> object:
    return str(value).lower() if isinstance(value, bool) else value


def _table(
    path: Path, columns: tuple[Column, ...], stack: ExitStack
) -> csv.DictWriter[str]:
    stream = stack.enter_context(path.open("w", encoding="utf8", newline=""))
    writer = csv.DictWriter(
        stream, fieldnames=[c.name for c in columns], lineterminator="\n"
    )
    writer.writeheader()
    return writer


def _project_schema(files: Mapping[str, bytes] | None) -> int | None:
    """Return the schema version of the copied project files."""
    if files is None:
        return None
    project = tomllib.loads(files["project.toml"].decode("utf-8"))
    return int(project["schema_version"])


def _write(
    directory: Path | str,
    entries: Iterable[_Entry],
    readout_settings: Mapping[tuple[str, str], ReadoutSettings],
    *,
    spectra: bool,
    metadata: tuple[str, ...] = (),
    settings: ProjectSettings | None = None,
    project_copy: Mapping[str, bytes] | None = None,
    revision: str | None = None,
) -> Path:
    parent = Path(directory)
    parent.mkdir(parents=True, exist_ok=True)
    destination = parent / f"export-{uuid4().hex}"
    catalog = column_catalog(
        readout_settings.values(),
        metadata,
        project=project_copy is not None,
        spectra=spectra,
    )
    info = []
    seen = set()
    counts = dict.fromkeys(catalog, 0)
    with TemporaryDirectory(dir=parent, prefix=".pending-") as temp:
        stage = Path(temp) / "export"
        stage.mkdir()
        with ExitStack() as stack:
            writers = {
                name: _table(stage / (name + ".csv"), cols, stack)
                for name, cols in catalog.items()
            }

            def write(name: str, row: Mapping[str, object]) -> None:
                writers[name].writerow({k: _cell(v) for k, v in row.items()})
                counts[name] += 1

            for table, columns in catalog.items():
                for col in columns:
                    write(
                        "data_dictionary",
                        {
                            "table": table + ".csv",
                            "name": col.name,
                            "unit": col.unit,
                            "group": col.group,
                            "definition": col.definition,
                            "availability": col.availability,
                        },
                    )
            for entry in entries:
                if entry.key in seen:
                    raise ValueError("Supply one result per distinct observation.")
                seen.add(entry.key)
                base = _base(entry)
                write("features", _features(entry, catalog["features"]))
                if project_copy is not None:
                    write("inventory", {**base, **entry.inventory})
                if entry.result is not None:
                    for table, row in _records(entry.result, spectra):
                        write(table, {**base, **row})
                info.append(_manifest_entry(entry))
        if not seen:
            raise ValueError("Supply at least one observation.")
        for name, data in (project_copy or {}).items():
            target = stage / "project" / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
        readouts = []
        for (key, identity), resolved in readout_settings.items():
            primary = next(
                (
                    b
                    for b in resolved.spectrum.bands
                    if b.name == resolved.spectrum.primary_band
                ),
                None,
            )
            readouts.append(
                {
                    "readout_key": key,
                    "settings_id": identity,
                    "resolved": _sections(resolved),
                    "notes": {n.section: n.text for n in resolved.section_notes},
                    "based_on": resolved.based_on,
                    "relative_primary_denominator": None
                    if primary is None
                    else {
                        "low_hz": primary.low_hz,
                        "high_hz": resolved.spectrum.target_hz[1]
                        if resolved.spectrum.target_hz
                        else "nyquist",
                    },
                }
            )
        manifest = {
            "schema": "oscarkit.export",
            "schema_version": EXPORT_SCHEMA_VERSION,
            "settings_schema_version": SETTINGS_SCHEMA_VERSION,
            "project_schema_version": _project_schema(project_copy),
            "project_revision": revision,
            "package_version": version("oscarkit"),
            "source_control": _provenance(),
            "project_files": {
                k: hashlib.sha256(v).hexdigest()
                for k, v in (project_copy or {}).items()
            },
            "readouts": readouts,
            "settings_based_on": settings.based_on if settings else None,
            "row_counts": counts,
            "observations": info,
        }
        (stage / "manifest.json").write_text(
            json.dumps(manifest, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
            encoding="utf8",
            newline="\n",
        )
        rename_new(stage, destination)
    return destination


def export_results(
    results: ObservationResult | Iterable[ObservationResult],
    directory: Path | str,
    *,
    include_spectra: bool = True,
) -> Path:
    """Export stored results and optional frequency bins into a new directory."""
    items = (results,) if isinstance(results, ObservationResult) else tuple(results)
    readout_settings: dict[tuple[str, str], ReadoutSettings] = {}
    for result in items:
        resolved = result.settings
        key = result.observation.key.readout, settings_identity(resolved)
        prior = readout_settings.get(key)
        if prior is not None:
            # Each observation retains all annotations. Report only shared ones here.
            resolved = replace(
                resolved,
                section_notes=tuple(
                    n for n in prior.section_notes if n in resolved.section_notes
                ),
                based_on=prior.based_on
                if prior.based_on == resolved.based_on
                else None,
            )
        readout_settings[key] = resolved
    return _write(
        directory,
        (_standalone(r) for r in items),
        readout_settings,
        spectra=include_spectra,
    )


def _project_entry(
    draft: Draft, window: Window | None, roi: Roi, readout: ReadoutSpec
) -> _Entry:
    key = window.window_id if window else None
    measured = draft.measure(key, roi.roi_id, readout.key, capture_error=True)
    entry = draft.current
    local = next(
        (r for r in entry.window_rois if r.window_id == key and r.roi_id == roi.roi_id),
        None,
    )
    labels: dict[str, Cell] = {
        "condition": window.condition if window else None,
        "window_start_s": float(window.start_s) if window else None,
        "window_end_s": float(window.end_s) if window else None,
        **{"metadata." + k: dict(entry.metadata).get(k) for k in draft.metadata_fields},
    }
    inventory: dict[str, Cell] = {
        "included": not measured.scopes,
        "exclusion_scopes": ", ".join(s for s, _ in measured.scopes),
        "exclusion_reason": "; ".join(r for _, r in measured.scopes),
        "readout_label": readout.label,
        "roi_label": roi.label,
        "parent_id": roi.parent_id,
        "recording_notes": entry.notes,
        "window_notes": window.note if window else None,
        "roi_notes": roi.notes,
        "window_roi_notes": local.notes if local else None,
    }
    return _Entry(
        measured.key,
        draft.settings_for(readout.key),
        readout.unit,
        measured.observation,
        measured.result,
        labels,
        inventory,
        draft.recording.source,
        measured.diagnostic,
    )


def export_project(
    project: Project,
    directory: Path | str,
    *,
    draft: Draft | None = None,
    include_spectra: bool = True,
    include_samples: bool = False,
) -> Path:
    """Export saved measurements, metadata, curation and a project copy."""
    selected = project.draft if draft is None else draft
    project_copy = project._export_copy(selected, include_samples=include_samples)
    plans = list(selected.planned())
    missing = []
    for view, win, roi, readout in plans:
        if not view.current.exclusion_scopes(win, roi.roi_id) and not any(
            c.roi_id == roi.roi_id and c.channel == readout.expr.channel
            for c in view.recording.columns
        ):
            missing.append(
                "/".join(
                    (
                        view.recording.recording_id,
                        win.window_id if win else "full",
                        roi.roi_id,
                        readout.key,
                    )
                )
            )
    if missing:
        raise ProjectError(
            "Missing source columns for included observations: " + ", ".join(missing)
        )
    readout_settings = {
        (r.key, settings_identity(selected.settings_for(r.key))): selected.settings_for(
            r.key
        )
        for r in selected.readouts
    }
    return _write(
        directory,
        (_project_entry(*p) for p in plans),
        readout_settings,
        spectra=include_spectra,
        metadata=selected.metadata_fields,
        settings=selected.settings_file,
        project_copy=project_copy,
        revision=selected.base_revision,
    )


__all__ = [
    "EXPORT_SCHEMA_VERSION",
    "Column",
    "column_catalog",
    "export_project",
    "export_results",
    "features",
]
