"""Recording times and exact window membership for imaging time series."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray


def _time_axis(time_s: ArrayLike) -> NDArray[np.float64]:
    times = np.asarray(time_s, dtype=np.float64)
    if times.ndim != 1 or not np.all(np.isfinite(times)):
        raise ValueError("Recording times must form a finite one-dimensional array.")
    if not np.all(times[1:] > times[:-1]):
        raise ValueError("Recording times must be strictly increasing.")
    return times


def infer_cadence(time_s: ArrayLike) -> float | None:
    """Return the recording's nominal sampling interval in seconds.

    Count steps on the full recording at the original precision of four decimal
    places in minutes. Discard steps that round to zero. A tie or an empty set
    of steps leaves the interval unknown.
    """
    times = _time_axis(time_s)
    steps_min = np.round(np.diff(times / 60.0), decimals=4)
    positive = steps_min[steps_min > 0]
    if not positive.size:
        return None
    values, counts = np.unique(positive, return_counts=True)
    modes = values[counts == counts.max()]
    return float(modes[0] * 60.0) if modes.size == 1 else None


def window_slice(time_s: ArrayLike, start_s: float, end_s: float) -> slice:
    """Return the original indices inside the closed interval in seconds.

    The returned Python slice has an exclusive stop. Both bounds must lie
    within the recording, span positive time and include at least one sample.
    An endpoint between samples keeps its exact position.
    """
    times = _time_axis(time_s)
    if not np.isfinite(start_s) or not np.isfinite(end_s) or start_s >= end_s:
        raise ValueError("Window bounds must be finite and start before they end.")
    if times.size == 0 or start_s < times[0] or end_s > times[-1]:
        raise ValueError("Window bounds must lie inside the recording.")
    first = int(np.searchsorted(times, start_s, side="left"))
    stop = int(np.searchsorted(times, end_s, side="right"))
    if first == stop:
        raise ValueError("The window contains no recorded sample.")
    return slice(first, stop)


@dataclass(frozen=True, slots=True, kw_only=True)
class TimeBase:
    """Original sample times in seconds and the origin for an elapsed-time view."""

    _samples: bytes = field(repr=False)
    elapsed_zero_s: float
    origin: Literal["first_sample", "clock_reset"]
    cadence_s: float | None

    @classmethod
    def from_seconds(
        cls, times: ArrayLike, *, reset_s: float | None = None
    ) -> TimeBase:
        """Retain the source clock, including a nonzero first sample."""
        axis = _time_axis(times)
        if not axis.size:
            raise ValueError("A recording needs at least one sample.")
        return cls(
            _samples=axis.tobytes(),
            cadence_s=infer_cadence(axis),
            elapsed_zero_s=float(axis[0]) if reset_s is None else reset_s,
            origin="first_sample" if reset_s is None else "clock_reset",
        )

    @property
    def time_s(self) -> NDArray[np.float64]:
        """Return an immutable view of the source sample times in seconds."""
        return np.frombuffer(self._samples, dtype=np.float64)

    def index_range(self, start_s: float, end_s: float) -> slice:
        """Return the original sample indices for a closed window."""
        return window_slice(self.time_s, start_s, end_s)


@dataclass(frozen=True, slots=True, kw_only=True)
class SignalColumn:
    """A source column attached to one channel and region of interest."""

    channel: str
    roi_id: str
    source_column: int
    label: str
    unit: str
    _samples: bytes = field(repr=False)

    @property
    def values(self) -> NDArray[np.float64]:
        """Return original measurements in source units, with NaN for missing."""
        return np.frombuffer(self._samples, dtype=np.float64)


@dataclass(frozen=True, slots=True, kw_only=True)
class ProtocolMark:
    """One original marker row on the same source clock as the samples."""

    source_row: int
    time_s: float
    label: str


@dataclass(frozen=True, slots=True, kw_only=True)
class SourceInfo:
    """Decoder, resolved sheet mapping and row provenance for a recording."""

    filename: str
    sha256: str
    reader: str
    reader_version: str
    sheet: str | None
    header_row: int | None
    time_column: int
    time_unit: str
    reset_row: int | None
    sample_rows: tuple[int, ...]
    options_json: str
    wavelengths: tuple[str, ...]
    region_headers: tuple[str, ...]


@dataclass(frozen=True, slots=True, kw_only=True)
class Recording:
    """Immutable sample columns, source marks and recording time base."""

    recording_id: str
    timebase: TimeBase
    columns: tuple[SignalColumn, ...]
    marks: tuple[ProtocolMark, ...]
    source: SourceInfo

    def channel_values(self, channel: str, roi_id: str) -> NDArray[np.float64]:
        """Return the original signal for a named region and channel."""
        for column in self.columns:
            if column.channel == channel and column.roi_id == roi_id:
                return column.values
        raise KeyError((channel, roi_id))
