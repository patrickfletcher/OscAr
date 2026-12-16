"""Write an observation's stored results as one complete export."""

from __future__ import annotations

import csv
import json
from collections.abc import Iterable, Mapping
from dataclasses import asdict
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4

from oscarkit._rules import RULE_VERSIONS
from oscarkit.compute import ObservationResult

_KEY = ("recording_id", "window_id", "roi_id", "readout")
_FEATURES = (
    "status",
    "n_events",
    "n_cycles",
    "n_unanalyzed_segments",
    "height_mean",
    "cycle_period_mean_s",
    "cycle_status",
    "half_height_span_fraction",
    "span_status",
    "analyzed_duration_s",
)
_TIMING = (
    "landmark",
    "n_intervals",
    "longest_run",
    "period_mean_s",
    "frequency_hz",
    "cadence_supported",
    "status",
)
_EVENT = (
    "kind",
    "sample_index",
    "source_row",
    "time_s",
    "value",
    "confirmed_s",
    "censored",
    "segment",
    "cycle",
)


def _table(
    path: Path, fields: tuple[str, ...], rows: Iterable[Mapping[str, object]]
) -> None:
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def export_results(
    results: ObservationResult | Iterable[ObservationResult], directory: Path | str
) -> Path:
    """Publish a new run folder containing features, events and the stored settings.

    The returned folder becomes visible after all files are written. Multiple
    runs in the same directory keep their own measurements.
    """
    observations = (
        (results,) if isinstance(results, ObservationResult) else tuple(results)
    )
    keys = {r.observation.key for r in observations}
    if not observations or len(keys) != len(observations):
        raise ValueError("Supply one result per distinct observation.")
    features: list[dict[str, object]] = []
    events: list[dict[str, object]] = []
    manifest = []
    for result in observations:
        obs, peak = result.observation, result.peak
        key = asdict(obs.key)
        trend = result.settings.resolved_baseline.trend
        label = {**key, "unit": result.baseline.unit}
        features.append(
            {
                **label,
                "exclusion_reason": obs.exclusion_reason,
                **{k: getattr(peak, k) for k in _FEATURES},
                **{"timing_" + k: getattr(peak.timing, k) for k in _TIMING},
            }
        )
        for event in peak.events:
            source_row = (
                None
                if obs.source is None
                else obs.source.sample_rows[event.sample_index]
            )
            events.append({**label, **asdict(event), "source_row": source_row})
        source = None
        if obs.source is not None:
            source = {
                "file": obs.source.filename,
                "sha256": obs.source.sha256,
                "reader": obs.source.reader,
                "reader_version": obs.source.reader_version,
                "sheet": obs.source.sheet,
                "header_row": obs.source.header_row,
                "time_unit": obs.source.time_unit,
                "options": json.loads(obs.source.options_json),
            }
        manifest.append(
            {
                "observation": key,
                "unit": result.baseline.unit,
                "raw_unit": obs.unit,
                "source": source,
                "cadence_s": obs.cadence_s,
                "sample_slice": [
                    obs.sample_offset,
                    obs.sample_offset + obs.values.size,
                ],
                "support_slice": peak.sample_slice,
                "reference_segment": peak.reference_segment,
                "peak_rule_versions": peak.rule_versions,
                "footprint_rule": RULE_VERSIONS["excluded_span"]
                if peak.footprints
                else None,
                "footprints": [asdict(f) for f in peak.footprints],
                "support_segments": [
                    {
                        "segment": i,
                        "sample_slice": segment.sample_slice,
                        "observed_slices": segment.observed_slices,
                        "cycles_crossing_exclusions": [
                            asdict(cycle) for cycle in segment.rejected_cycles
                        ],
                        "analyzed_duration_s": segment.analyzed_duration_s,
                        "filter_grid": asdict(segment.filter_grid)
                        if segment.filter_grid is not None
                        else None,
                        "status": segment.status,
                    }
                    for i, segment in enumerate(peak.segments)
                ],
                "exclusion_reason": obs.exclusion_reason,
                "settings": asdict(result.settings),
                "baseline_level": result.baseline_level,
                "baseline": {
                    "status": result.baseline.status,
                    "n_untrended": result.baseline.n_untrended,
                    "n_zero_denominator": result.baseline.n_zero_denominator,
                    "pieces": [asdict(piece) for piece in result.baseline.pieces],
                    "rule": RULE_VERSIONS[f"baseline.{trend.method}"]
                    if trend is not None
                    else None,
                },
            }
        )
    parent = Path(directory)
    parent.mkdir(parents=True, exist_ok=True)
    destination = parent / f"run-{uuid4().hex}"
    with TemporaryDirectory(dir=parent, prefix=".pending-") as temp:
        stage = Path(temp) / "run"
        stage.mkdir()
        timing_fields = tuple("timing_" + k for k in _TIMING)
        _table(
            stage / "features.csv",
            (*_KEY, "unit", *_FEATURES, *timing_fields, "exclusion_reason"),
            features,
        )
        _table(stage / "events.csv", (*_KEY, "unit", *_EVENT), events)
        info = {"package_version": version("oscarkit"), "observations": manifest}
        (stage / "manifest.json").write_text(
            json.dumps(info, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        stage.rename(destination)
    return destination
