"""Check the sampling interval and exact window membership on known clocks."""

import numpy as np
import pytest

from oscarkit import infer_sampling_interval
from oscarkit.model import window_slice


def test_sampling_interval_counts_steps_at_the_acquisition_precision() -> None:
    # The first two steps have different lengths in seconds but the same
    # recorded precision in minutes. A gap cannot change the winning step.
    assert infer_sampling_interval([10.0, 25.0007, 39.9995, 70.0]) == 15.0
    assert infer_sampling_interval([0.0, 0.001, 15.001]) == 15.0


@pytest.mark.parametrize("times", [[], [7.0], [0.0, 0.001], [1.0, 16.0, 46.0]])
def test_unknown_sampling_interval(times: list[float]) -> None:
    assert infer_sampling_interval(times) is None


def test_adjacent_windows_and_last_sample() -> None:
    times = [30.0, 60.0, 90.0, 120.0]
    assert window_slice(times, 30.0, 90.0) == slice(0, 3)
    assert window_slice(times, 30.0, np.nextafter(90.0, -np.inf)) == slice(0, 2)
    assert window_slice(times, 90.0, 120.0) == slice(2, 4)
    assert window_slice(times, np.nextafter(60.0, np.inf), 90.0) == slice(2, 3)
