"""Checks for the recording time axis and the samples visible in a window."""

import numpy as np
import pytest

from oscarkit import infer_cadence
from oscarkit.model import window_slice


def test_cadence_counts_steps_at_the_acquisition_precision() -> None:
    # The first two steps have different lengths in seconds but the same
    # recorded precision in minutes. A gap cannot change the winning step.
    assert infer_cadence([10.0, 25.0007, 39.9995, 70.0]) == 15.0
    assert infer_cadence([0.0, 0.001, 15.001]) == 15.0


@pytest.mark.parametrize("times", [[], [7.0], [0.0, 0.001], [1.0, 16.0, 46.0]])
def test_unknown_cadence(times: list[float]) -> None:
    assert infer_cadence(times) is None


@pytest.mark.parametrize("times", [[1.0, 1.0], [1.0, 0.0], [1.0, np.nan], [[1.0]]])
def test_invalid_recording_axis(times: list[float] | list[list[float]]) -> None:
    with pytest.raises(ValueError, match="Recording times"):
        infer_cadence(times)
    with pytest.raises(ValueError, match="Recording times"):
        window_slice(times, 1.0, 2.0)


def test_adjacent_windows_and_last_sample() -> None:
    times = [30.0, 60.0, 90.0, 120.0]
    assert window_slice(times, 30.0, 90.0) == slice(0, 3)
    assert window_slice(times, 30.0, np.nextafter(90.0, -np.inf)) == slice(0, 2)
    assert window_slice(times, 90.0, 120.0) == slice(2, 4)
    assert window_slice(times, np.nextafter(60.0, np.inf), 90.0) == slice(2, 3)


@pytest.mark.parametrize(
    ("start", "end", "message"),
    [
        (1, 1, "start before"),
        (2, 1, "start before"),
        (0, 2, "inside"),
        (1, np.inf, "finite"),
        (1.1, 1.9, "no recorded sample"),
    ],
)
def test_invalid_window(start: float, end: float, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        window_slice([1.0, 2.0], start, end)
