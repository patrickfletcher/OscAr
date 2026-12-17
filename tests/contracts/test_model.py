"""Checks for the recording time axis and the samples visible in a window."""

import numpy as np
import pytest

from oscarkit import infer_sampling_interval
from oscarkit.model import window_slice


@pytest.mark.parametrize("times", [[1.0, 1.0], [1.0, 0.0], [1.0, np.nan], [[1.0]]])
def test_invalid_recording_axis(times: list[float] | list[list[float]]) -> None:
    with pytest.raises(ValueError, match="Recording times"):
        infer_sampling_interval(times)
    with pytest.raises(ValueError, match="Recording times"):
        window_slice(times, 1.0, 2.0)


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
