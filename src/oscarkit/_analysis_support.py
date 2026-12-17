"""Select the native samples shared by the spectrum and event detectors."""

from dataclasses import dataclass

import numpy as np

from oscarkit._baseline import BaselineResult, fit_trend
from oscarkit._support import (
    ExcludedSpan,
    Indices,
    contiguous_runs,
    measured_blocks,
    observed_blocks,
)
from oscarkit.model import Observation
from oscarkit.results import Status
from oscarkit.settings import AnalysisSettings


@dataclass(frozen=True, slots=True, kw_only=True)
class SupportSegment:
    """A measured segment and its retained native sample ranges."""

    runs: tuple[tuple[int, int], ...]
    start_s: float
    end_s: float
    observed_duration_s: float

    def indices(self, offset: int) -> Indices:
        """Return indices relative to the observation start."""
        return np.concatenate(
            [np.arange(a - offset, b - offset, dtype=np.intp) for a, b in self.runs]
        )


@dataclass(frozen=True, slots=True, kw_only=True)
class AnalysisSupport:
    """Native support before detector filtering and policy selection."""

    observation: Observation
    settings: AnalysisSettings
    baseline: BaselineResult
    status: Status
    segments: tuple[SupportSegment, ...]
    reference_segment: int | None
    excluded_spans: tuple[ExcludedSpan, ...]
    n_segments: int
    n_usable: int
    n_selected: int
    n_excluded: int

    @property
    def observed_duration_s(self) -> float | None:
        """Sum observed time within the selected runs, leaving out all gaps."""
        return (
            sum(s.observed_duration_s for s in self.segments) if self.segments else None
        )


def find_support(
    observation: Observation, settings: AnalysisSettings | None = None
) -> AnalysisSupport:
    """Fit the requested baseline and select segments once, on the native clock."""
    settings = settings or AnalysisSettings()
    baseline = fit_trend(
        observation,
        settings.resolved_baseline,
        max_gap_intervals=settings.max_gap_intervals,
        bridge_max_s=settings.bridge_max_s,
    )
    t = observation.time_s
    blocks, spans = observed_blocks(
        observation,
        baseline.corrected,
        settings.max_gap_intervals,
        settings.bridge_max_s,
    )
    n_segments, n_usable = len(blocks), sum(map(len, blocks))
    reference = None
    segments = []
    if blocks:
        blocks, reference = measured_blocks(t, blocks, settings.support)
    for block in blocks:
        runs = contiguous_runs(block)
        segments.append(
            SupportSegment(
                runs=tuple(
                    (
                        int(r[0]) + observation.sample_offset,
                        int(r[-1]) + 1 + observation.sample_offset,
                    )
                    for r in runs
                ),
                start_s=float(t[block[0]]),
                end_s=float(t[block[-1]]),
                observed_duration_s=float(
                    np.sum(np.diff(t[block])[np.diff(block) == 1])
                ),
            )
        )
    status = Status.OK if segments else baseline.status
    if not segments and (baseline.n_untrended or baseline.n_zero_denominator):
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
        n_selected=sum(map(len, blocks)),
        n_excluded=int(observation.excluded.sum()),
    )
