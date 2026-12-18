"""Select the native samples shared by the spectrum and event detectors."""

import numpy as np

from oscarkit._baseline import fit_baseline
from oscarkit._support import contiguous_runs, measured_segments, split_segments
from oscarkit.model import Observation
from oscarkit.results import AnalysisSupport, Status, SupportSegment
from oscarkit.settings import ReadoutSettings, require_readout


def find_support(
    observation: Observation, settings: ReadoutSettings | None = None
) -> AnalysisSupport:
    """Fit the requested baseline and select segments once, on the native clock."""
    require_readout(settings)
    settings = settings or ReadoutSettings()
    sampling = settings.sampling
    baseline = fit_baseline(
        observation,
        settings.baseline,
        max_gap_intervals=sampling.max_gap_intervals,
        bridge_max_s=sampling.bridge_max_s,
    )
    t = observation.time_s
    parts, spans = split_segments(
        observation,
        baseline.corrected,
        sampling.max_gap_intervals,
        sampling.bridge_max_s,
    )
    n_segments, n_usable = len(parts), sum(map(len, parts))
    reference = None
    segments = []
    if parts:
        parts, reference = measured_segments(t, parts, settings.support)
    for part in parts:
        runs = contiguous_runs(part)
        segments.append(
            SupportSegment(
                runs=tuple(
                    (
                        int(r[0]) + observation.sample_offset,
                        int(r[-1]) + 1 + observation.sample_offset,
                    )
                    for r in runs
                ),
                start_s=float(t[part[0]]),
                end_s=float(t[part[-1]]),
                observed_duration_s=float(np.sum(np.diff(t[part])[np.diff(part) == 1])),
            )
        )
    status = Status.OK if segments else baseline.status
    if not segments and (baseline.n_unfitted or baseline.n_zero_denominator):
        status = Status.UPSTREAM_UNAVAILABLE
    return AnalysisSupport(
        observation=observation,
        settings=settings,
        baseline=baseline,
        status=status,
        segments=tuple(segments),
        reference_segment=reference,
        excluded_spans=spans,
        n_segments=n_segments,
        n_usable=n_usable,
        n_selected=sum(map(len, parts)),
        n_excluded=int(observation.excluded.sum()),
    )
