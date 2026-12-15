"""Loss of timing support, original indices, and peak threshold conventions."""

import numpy as np
import pytest

from oscarkit import analyze
from oscarkit.model import Observation
from oscarkit.settings import AnalysisSettings, DetectorInputSettings, PeakSettings


@pytest.mark.parametrize(
    ("values", "cadence", "status"),
    [
        ([np.nan, np.nan], 1.0, "no_samples"),
        ([1.0], 1.0, "too_few_samples"),
        ([1.0, 2.0], None, "unknown_sampling_interval"),
    ],
)
def test_unavailable_counts(
    values: list[float], cadence: float | None, status: str
) -> None:
    result = analyze(
        Observation.from_arrays(np.arange(len(values)), values, cadence_s=cadence),
        AnalysisSettings(),
    ).peak
    assert result.status == status
    assert result.n_events is None
    assert result.timing.period_mean_s is None


def test_longest_segment_and_original_indices_respect_missing_samples_and_gaps() -> (
    None
):
    times = [0, 1, 2, 6, 7, 8, 9, 10, 11, 12]
    values = [0, 1, 0, 0, 4, 0, 4, 0, 2, np.nan]
    excluded = np.zeros(len(times), dtype=bool)
    excluded[8] = True
    obs = Observation.from_arrays(
        times, values, excluded=excluded, cadence_s=1.0, sample_offset=20
    )
    result = analyze(obs, AnalysisSettings())
    assert result.peak.sample_slice == (23, 28)
    assert result.peak.events[1].sample_index == 24
    assert np.isnan(result.detector_values[8])
    tie = Observation.from_arrays([0, 1, 5, 6], [0, 2, 0, 2], cadence_s=1)
    assert analyze(tie, AnalysisSettings()).peak.sample_slice == (0, 2)


def test_exact_reversal_does_not_confirm_and_flat_top_keeps_first_maximum() -> None:
    obs = Observation.from_arrays([0, 1, 2, 3, 4], [0, 1, 2, 2, 0], cadence_s=1)
    result = analyze(obs, AnalysisSettings(peak=PeakSettings(reversal_fraction=0.5)))
    assert [(e.kind, e.sample_index, e.confirmed_s) for e in result.peak.events] == [
        ("minimum", 0, 2.0),
        ("maximum", 2, 4.0),
        ("minimum", 4, None),
    ]
    flat = analyze(
        obs, AnalysisSettings(detector_input=DetectorInputSettings(minimum_range=2.0))
    )
    assert flat.peak.n_events == 0
    assert flat.peak.status == "below_minimum_range"


def test_falling_edge_timing_and_sampled_crossings() -> None:
    values = np.tile([0, 1, 2, 3, 5, 7, 4, 1], 6)
    time = np.arange(len(values), dtype=float)
    obs = Observation.from_arrays(time, values, cadence_s=1)
    settings = AnalysisSettings(
        detector_input=DetectorInputSettings(interpolate_crossings=False)
    )
    peak = analyze(obs, settings).peak
    assert peak.timing.landmark == "down"
    assert peak.timing.period_mean_s == 8.0
    assert len(peak.timing.intervals) == peak.timing.n_intervals
    for entry in peak.timing.intervals:
        assert entry.start_s == peak.cycles[entry.first_cycle].down_s
        assert entry.end_s == peak.cycles[entry.second_cycle].down_s
    for event in peak.events:
        if event.kind in {"up", "down"}:
            assert event.time_s == time[event.sample_index]
            assert event.value == values[event.sample_index]


def test_wholly_excluded_observation_has_an_unavailable_count() -> None:
    obs = Observation.from_arrays([0, 1], [2, 3], excluded=[True, True], cadence_s=1)
    peak = analyze(obs, AnalysisSettings()).peak
    assert peak.status == "all_excluded"
    assert peak.n_cycles is None
    assert peak.timing.n_intervals is None
