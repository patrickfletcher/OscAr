"""Check the sampling interval and exact window membership on known clocks."""

import numpy as np
import pytest

from oscarkit import DataError, Recording, infer_sampling_interval
from oscarkit.model import window_slice


@pytest.mark.parametrize(
    "step", [0.0001, 0.001, 0.003, 0.01, 0.1, 0.1234567, 0.5, 1, 2, 6, 15]
)
def test_regular_clock_and_missing_ticks(step: float) -> None:
    # A nonzero start and missing ticks do not change the acquisition rate.
    ticks = np.arange(600)
    for kept in (ticks, ticks[ticks % 10 != 0]):
        times = (kept + 17) * step
        assert infer_sampling_interval(times) == pytest.approx(step, rel=1e-12, abs=0)
    assert infer_sampling_interval([0, step]) == step


@pytest.mark.parametrize("rate", [7, 30, 10000])
def test_regular_clock_preserves_the_sampling_frequency(rate: int) -> None:
    # A shortened decimal approximation can move the Nyquist boundary.
    assert infer_sampling_interval(np.arange(2000) / rate) == 1 / rate


def test_jitter_and_gaps() -> None:
    # The two short steps cover 29.9995 s. The last step is a missed tick.
    assert infer_sampling_interval([10, 25.0007, 39.9995, 70]) == pytest.approx(
        29.9995 / 2
    )
    # Independent timestamp errors of 20 and 100 ms on a 2 s clock.
    for jitter in (0.02, 0.1):
        t = 2 * np.arange(600) + np.random.default_rng(2026).normal(0, jitter, 600)
        assert infer_sampling_interval(t) == pytest.approx(2, abs=0.02)


@pytest.mark.parametrize("step", [0.1, 1.0, 2.0])
def test_rounded_export(step: float) -> None:
    # A 1 s clock written in minutes to four places alternates between
    # 0.996 and 1.002 s. The end time is 2 ms short after 599 steps.
    time = np.round(np.arange(600) * step / 60, 4) * 60
    assert infer_sampling_interval(time) == step


@pytest.mark.parametrize(
    "times", [[], [7.0], [0, 0.001, 15.001], [1, 16, 46], [0, 2, 4, 8, 12]]
)
def test_unknown_sampling_interval(times: list[float]) -> None:
    assert infer_sampling_interval(times) is None


def test_a_recording_needs_a_known_sampling_interval() -> None:
    # Steps of 15 s and 30 s occur once each, so no step is most common.
    times = [1.0, 16.0, 46.0]
    with pytest.raises(DataError, match="Declare the sampling interval"):
        Recording.from_arrays(times, {"ratio": {"R1": [1, 2, 3]}}, recording_id="r")
    declared = Recording.from_arrays(
        times, {"ratio": {"R1": [1, 2, 3]}}, recording_id="r", sampling_interval_s=15
    )
    assert declared.timebase.sampling_interval_s == 15.0


def test_adjacent_windows_and_last_sample() -> None:
    times = [30.0, 60.0, 90.0, 120.0]
    assert window_slice(times, 30.0, 90.0) == slice(0, 3)
    assert window_slice(times, 30.0, np.nextafter(90.0, -np.inf)) == slice(0, 2)
    assert window_slice(times, 90.0, 120.0) == slice(2, 4)
    assert window_slice(times, np.nextafter(60.0, np.inf), 90.0) == slice(2, 3)
