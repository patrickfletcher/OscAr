"""Recording times and exact window membership for imaging time series."""

from __future__ import annotations

import hashlib
import json
from collections.abc import Mapping
from dataclasses import dataclass, field, replace
from itertools import pairwise
from numbers import Real
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray

from oscarkit._reader_layout import ImportIssue
from oscarkit._sampling import grid_precision, infer_interval
from oscarkit.errors import DataError


def _time_axis(time_s: ArrayLike) -> NDArray[np.float64]:
    times = np.asarray(time_s, dtype=np.float64)
    if times.ndim != 1 or not np.all(np.isfinite(times)):
        raise DataError("Recording times must form a finite one-dimensional array.")
    if not np.all(times[1:] > times[:-1]):
        raise DataError("Recording times must be strictly increasing.")
    return times


def _declared_interval(value: object) -> float:
    if (
        isinstance(value, bool)
        or not isinstance(value, Real)
        or not np.isfinite(float(value))
        or value <= 0
    ):
        raise DataError("Supply a positive, finite declared sampling interval.")
    return float(value)


def infer_sampling_interval(time_s: ArrayLike) -> float | None:
    """Return the recording's nominal sampling interval in seconds.

    Group similar steps across the full recording. A tie between separate
    groups or an empty set of steps leaves the interval unknown.
    """
    return infer_interval(_time_axis(time_s))


def window_slice(time_s: ArrayLike, start_s: float, end_s: float) -> slice:
    """Return the original indices inside the closed interval in seconds.

    The returned Python slice has an exclusive stop. Both bounds must lie
    within the recording, span positive time and include at least one sample.
    An endpoint between samples keeps its exact position.
    """
    times = _time_axis(time_s)
    if not np.isfinite(start_s) or not np.isfinite(end_s) or start_s >= end_s:
        raise DataError("Window bounds must be finite and start before they end.")
    if times.size == 0 or start_s < times[0] or end_s > times[-1]:
        raise DataError("Window bounds must lie inside the recording.")
    first = int(np.searchsorted(times, start_s, side="left"))
    stop = int(np.searchsorted(times, end_s, side="right"))
    if first == stop:
        raise DataError("The window contains no recorded sample.")
    return slice(first, stop)


@dataclass(frozen=True, slots=True, kw_only=True)
class TimeBase:
    """Original sample times in seconds and the origin for an elapsed-time view."""

    _samples: bytes = field(repr=False)
    elapsed_zero_s: float
    origin: Literal["first_sample", "clock_reset"]
    sampling_interval_s: float
    declared_interval_s: float | None = None
    uses_rounded_interval: bool = False
    grid_precision_s: float = field(init=False)

    def __post_init__(self) -> None:
        """Keep export precision available to short windows on this clock."""
        object.__setattr__(
            self,
            "grid_precision_s",
            grid_precision(self.time_s, self.sampling_interval_s),
        )

    @classmethod
    def from_seconds(
        cls,
        times: ArrayLike,
        *,
        reset_s: float | None = None,
        sampling_interval_s: float | None = None,
    ) -> TimeBase:
        """Retain the source clock, including a nonzero first sample.

        Without a declared interval, use the largest group of similar steps.
        """
        axis = _time_axis(times)
        if not axis.size:
            raise DataError("A recording needs at least one sample.")
        if sampling_interval_s is not None:
            sampling_interval_s = _declared_interval(sampling_interval_s)
        interval = (
            sampling_interval_s
            if sampling_interval_s is not None
            else infer_interval(axis)
        )
        if interval is None:
            raise DataError(
                "Declare the sampling interval. The recording has no single "
                "most common group of steps between samples."
            )
        return cls(
            _samples=axis.tobytes(),
            sampling_interval_s=interval,
            declared_interval_s=sampling_interval_s,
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
class SelectedColumn:
    """Requested source name or position and its resolved one-based address."""

    channel: str
    roi_id: str
    column: int
    requested: str | int
    unit: str


@dataclass(frozen=True, slots=True, kw_only=True)
class SourceSelection:
    """Typed column and row choices used to import a table."""

    layout: str
    header: bool
    time_column: str | int
    columns: tuple[SelectedColumn, ...]
    aliases: tuple[tuple[str, str], ...] = ()
    local_roi_ids: tuple[str, ...] = ()
    time_only: Literal["ask", "sample", "mark"] = "ask"
    numeric_marker: Literal["ask", "sample", "mark"] = "ask"
    row_roles: tuple[tuple[int, Literal["sample", "mark"]], ...] = ()
    missing_values: tuple[str, ...] = ()
    dialect: tuple[tuple[str, str], ...] = ()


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
    selection: SourceSelection
    attributes: tuple[tuple[str, tuple[str, ...]], ...] = ()

    @property
    def options_json(self) -> str:
        """Return the original options representation for earlier clients."""
        choice = self.selection
        requested: dict[str, dict[str, str | int]] = {}
        resolved: dict[str, dict[str, int]] = {}
        for col in choice.columns:
            requested.setdefault(col.channel, {})[col.roi_id] = col.requested
            resolved.setdefault(col.channel, {})[col.roi_id] = col.column
        if choice.layout == "explicit":
            selection: dict[str, object] = {
                "mode": "explicit",
                "time_column": choice.time_column,
                "channels": requested,
            }
        else:
            selection = {
                "mode": choice.layout,
                "channel_keys": dict(choice.aliases),
                "local_roi_ids": list(choice.local_roi_ids),
            }
        options = {
            "header": choice.header,
            "time_column": self.time_column,
            "time_unit": self.time_unit,
            "column_selection": selection,
            "channels": resolved,
            "units": {c.channel: c.unit for c in choice.columns},
            "time_only": choice.time_only,
            "numeric_marker": choice.numeric_marker,
            "row_roles": dict(choice.row_roles),
            "missing_values": choice.missing_values,
            **dict(choice.dialect),
        }
        return json.dumps(options, sort_keys=True)

    @property
    def wavelengths(self) -> tuple[str, ...]:
        """Return wavelength names retained by the original layout recognizer."""
        return dict(self.attributes).get("wavelengths", ())

    @property
    def roi_headers(self) -> tuple[str, ...]:
        """Return the ROI header lines retained by the original layout recognizer."""
        return dict(self.attributes).get("roi_headers", ())


def _pixel_pair(values: tuple[int, ...], minimum: int) -> bool:
    return len(values) == 2 and all(type(v) is int and v >= minimum for v in values)


@dataclass(frozen=True, slots=True, kw_only=True)
class RoiOutline:
    """One recorded polygon in image pixel coordinates, before signal matching."""

    source_roi_id: str
    vertices_px: tuple[tuple[int, int], ...]

    def __post_init__(self) -> None:
        """Reject incomplete or degenerate polygons."""
        points = self.vertices_px
        if (
            not self.source_roi_id
            or len(points) < 3
            or any(not _pixel_pair(p, 0) for p in points)
        ):
            raise DataError(
                "An ROI outline needs at least three image pixel coordinates."
            )
        # Close the ring for the shoelace sum. A path that doubles back
        # on itself can have a valid box without enclosing any pixels.
        if not sum(x * v - u * y for (x, y), (u, v) in pairwise((*points, points[0]))):
            raise DataError(f"{self.source_roi_id} has no polygon area.")

    @property
    def box_px(self) -> tuple[int, int, int, int]:
        """Return x, y and inclusive pixel width and height."""
        xs, ys = zip(*self.vertices_px, strict=True)
        x, y = min(xs), min(ys)
        return x, y, max(xs) - x + 1, max(ys) - y + 1


@dataclass(frozen=True, slots=True, kw_only=True)
class RoiOutlines:
    """Recorded shapes with their own source, independent of the measured traces."""

    filename: str
    sha256: str
    reader: str
    reader_version: str
    polygons: tuple[RoiOutline, ...]
    image_size_px: tuple[int, int] | None = None
    coordinates: str = "pixels from top left, x right, y down"
    _source_bytes: bytes | None = field(default=None, repr=False)

    def __post_init__(self) -> None:
        """Check identifiers, provenance and the available frame limits."""
        if (
            not self.filename
            or len(self.sha256) != 64
            or any(c not in "0123456789abcdef" for c in self.sha256)
        ):
            raise DataError("ROI outlines need a source filename and SHA-256 digest.")
        if not self.polygons or len({p.source_roi_id for p in self.polygons}) != len(
            self.polygons
        ):
            raise DataError("Supply one polygon per distinct source ROI number.")
        if self.coordinates != "pixels from top left, x right, y down":
            raise DataError("Unsupported ROI coordinate system.")
        if self.image_size_px is not None:
            if not _pixel_pair(self.image_size_px, 1):
                raise DataError("Supply the image width and height in pixels.")
            width, height = self.image_size_px
            if any(
                x >= width or y >= height
                for p in self.polygons
                for x, y in p.vertices_px
            ):
                raise DataError("ROI coordinates exceed the image dimensions.")


@dataclass(frozen=True, slots=True, kw_only=True)
class RoiBounds:
    """Source box in pixels, with x increasing rightward and y downward."""

    roi_id: str
    source_roi_id: str
    x_px: int
    y_px: int
    width_px: int
    height_px: int
    vertices_px: tuple[tuple[int, int], ...] = ()


@dataclass(frozen=True, slots=True, kw_only=True)
class Recording:
    """Immutable sample columns, source marks and recording time base."""

    recording_id: str
    timebase: TimeBase
    columns: tuple[SignalColumn, ...]
    marks: tuple[ProtocolMark, ...]
    source: SourceInfo
    roi_outlines: RoiOutlines | None = None
    # None distinguishes an unavailable report from a clean import.
    import_issues: tuple[ImportIssue, ...] | None = None
    # Preserve exactly what the reader used, even if the file moves before Save.
    _source_bytes: bytes | None = field(default=None, repr=False)

    @property
    def raw_filenames(self) -> tuple[str, ...]:
        """Return the original files available for this recording on Save as."""
        names = [self.source.filename] if self._source_bytes is not None else []
        if (
            self.roi_outlines is not None
            and self.roi_outlines._source_bytes is not None
        ):
            names.append(self.roi_outlines.filename)
        return tuple(names)

    @classmethod
    def from_arrays(
        cls,
        time_s: ArrayLike,
        signals: Mapping[str, Mapping[str, ArrayLike]],
        *,
        recording_id: str,
        units: Mapping[str, str] | None = None,
        sampling_interval_s: float | None = None,
        marks: tuple[ProtocolMark, ...] = (),
    ) -> Recording:
        """Create a recording from native time and channel-by-ROI arrays."""
        axis = TimeBase.from_seconds(time_s, sampling_interval_s=sampling_interval_s)
        columns: list[SignalColumn] = []
        choices: list[SelectedColumn] = []
        digest = hashlib.sha256(axis.time_s.tobytes())
        for channel, rois in signals.items():
            for roi, values in rois.items():
                array = np.asarray(values, dtype=np.float64)
                if (
                    not channel.strip()
                    or not roi.strip()
                    or array.shape != axis.time_s.shape
                    or np.isinf(array).any()
                ):
                    raise DataError("Supply one finite or missing value per sample.")
                number = len(columns) + 2
                unit = (units or {}).get(channel, "unknown")
                digest.update(json.dumps([channel, roi, unit]).encode())
                digest.update(array.tobytes())
                columns.append(
                    SignalColumn(
                        channel=channel,
                        roi_id=roi,
                        source_column=number,
                        label=roi,
                        unit=unit,
                        _samples=array.tobytes(),
                    )
                )
                choices.append(
                    SelectedColumn(
                        channel=channel,
                        roi_id=roi,
                        column=number,
                        requested=roi,
                        unit=unit,
                    )
                )
        if not columns or not recording_id.strip():
            raise DataError("Supply a recording ID and at least one signal column.")
        source = SourceInfo(
            filename="",
            sha256=digest.hexdigest(),
            reader="arrays",
            reader_version="1",
            sheet=None,
            header_row=None,
            time_column=1,
            time_unit="s",
            reset_row=None,
            sample_rows=(),
            selection=SourceSelection(
                layout="arrays", header=False, time_column=1, columns=tuple(choices)
            ),
        )
        return cls(
            recording_id=recording_id,
            timebase=axis,
            columns=tuple(columns),
            marks=marks,
            source=source,
        )

    def observation(
        self,
        roi_id: str,
        readout: str | ReadoutSpec,
        *,
        window: Window | tuple[float, float] | None = None,
        excluded: ArrayLike | None = None,
    ) -> Observation:
        """Select one readout, optionally between closed bounds in seconds."""
        if isinstance(readout, str):
            col = next(
                (
                    c
                    for c in self.columns
                    if c.channel == readout and c.roi_id == roi_id
                ),
                None,
            )
            if col is None:
                raise KeyError((readout, roi_id))
            readout = ReadoutSpec(
                key=readout,
                label=col.label,
                expr=FromChannel(col.channel),
                unit=col.unit,
            )
        if isinstance(window, tuple):
            window = Window(window_id="window", start_s=window[0], end_s=window[1])
        return build_observation(self, window, roi_id, readout, excluded=excluded)

    def channel_values(self, channel: str, roi_id: str) -> NDArray[np.float64]:
        """Return the original signal for a named ROI and channel."""
        for column in self.columns:
            if column.channel == channel and column.roi_id == roi_id:
                return column.values
        raise KeyError((channel, roi_id))


@dataclass(frozen=True, slots=True, kw_only=True)
class Window:
    """A named closed interval on the recording's source clock."""

    window_id: str
    start_s: float
    end_s: float
    notes: str = ""
    allow_mark_crossing: bool = False
    condition: str = ""
    include: bool = True
    reason: str = ""


@dataclass(frozen=True, slots=True)
class FromChannel:
    """Use the measured values in one source channel."""

    channel: str


@dataclass(frozen=True, slots=True, kw_only=True)
class ReadoutSpec:
    """A named readout of a source channel, including a source-computed ratio."""

    key: str
    label: str
    expr: FromChannel
    unit: str


@dataclass(frozen=True, slots=True, kw_only=True)
class ObservationKey:
    """Identify one recording, window, ROI and readout."""

    recording_id: str
    window_id: str
    roi_id: str
    readout: str


@dataclass(frozen=True, slots=True, kw_only=True)
class Observation:
    """Immutable native samples for one measurement and their recording offset."""

    key: ObservationKey
    unit: str
    sampling_interval_s: float
    sample_offset: int
    _times: bytes = field(repr=False)
    _values: bytes = field(repr=False)
    _excluded: bytes = field(repr=False)
    source: SourceInfo | None = field(default=None, repr=False)
    _grid_precision_s: float | None = field(default=None, repr=False)

    @property
    def grid_precision_s(self) -> float:
        """Use the full recording's clock when a window has too few ticks."""
        if self._grid_precision_s is None:
            return grid_precision(self.time_s, self.sampling_interval_s)
        return self._grid_precision_s

    @classmethod
    def from_arrays(
        cls,
        time_s: ArrayLike,
        values: ArrayLike,
        *,
        sampling_interval_s: float,
        unit: str = "a.u.",
        key: ObservationKey | None = None,
        excluded: ArrayLike | None = None,
        sample_offset: int = 0,
        source: SourceInfo | None = None,
    ) -> Observation:
        """Copy one window and the full recording's sampling interval."""
        times = _time_axis(time_s)
        signal = np.asarray(values, dtype=np.float64)
        if signal.shape != times.shape or np.isinf(signal).any():
            raise DataError("Supply one finite or missing value per sample time.")
        sampling_interval_s = _declared_interval(sampling_interval_s)
        if type(sample_offset) is not int or sample_offset < 0:
            raise DataError("Supply a nonnegative recording sample offset.")
        if (
            source is not None
            and source.sample_rows
            and sample_offset + times.size > len(source.sample_rows)
        ):
            raise DataError("The observation extends beyond the source rows.")
        mask = (
            np.zeros(times.size, dtype=bool)
            if excluded is None
            else np.asarray(excluded)
        )
        if mask.shape != times.shape or mask.dtype != np.bool_:
            raise DataError("Supply a boolean exclusion per sample.")
        identity = key or ObservationKey(
            recording_id="adhoc", window_id="all", roi_id="trace", readout="signal"
        )
        return cls(
            key=identity,
            unit=unit,
            sampling_interval_s=sampling_interval_s,
            sample_offset=sample_offset,
            _times=times.tobytes(),
            _values=signal.tobytes(),
            _excluded=mask.tobytes(),
            source=source,
        )

    @property
    def time_s(self) -> NDArray[np.float64]:
        """Return the original sample times in seconds."""
        return np.frombuffer(self._times, dtype=np.float64)

    @property
    def values(self) -> NDArray[np.float64]:
        """Return the original readout in its declared unit."""
        return np.frombuffer(self._values, dtype=np.float64)

    @property
    def excluded(self) -> NDArray[np.bool_]:
        """Return samples explicitly excluded from this measurement."""
        return np.frombuffer(self._excluded, dtype=np.bool_)

    @property
    def source_rows(self) -> tuple[int, ...]:
        """Return the one-based source rows of these samples, or nothing for arrays."""
        if self.source is None or not self.source.sample_rows:
            return ()
        stop = self.sample_offset + self.time_s.size
        return self.source.sample_rows[self.sample_offset : stop]


def build_observation(
    recording: Recording,
    window: Window | None,
    roi_id: str,
    readout: ReadoutSpec,
    *,
    excluded: ArrayLike | None = None,
) -> Observation:
    """Select a closed window and slice this readout's full-recording mask with it."""
    indices = (
        slice(0, recording.timebase.time_s.size)
        if window is None
        else recording.timebase.index_range(window.start_s, window.end_s)
    )
    values = recording.channel_values(readout.expr.channel, roi_id)
    mask = None if excluded is None else np.asarray(excluded)
    if mask is not None and (mask.shape != values.shape or mask.dtype != np.bool_):
        raise DataError("Supply a boolean exclusion per full-recording sample.")
    key = ObservationKey(
        recording_id=recording.recording_id,
        window_id="full" if window is None else window.window_id,
        roi_id=roi_id,
        readout=readout.key,
    )
    observation = Observation.from_arrays(
        recording.timebase.time_s[indices],
        values[indices],
        key=key,
        unit=readout.unit,
        sampling_interval_s=recording.timebase.sampling_interval_s,
        sample_offset=indices.start,
        excluded=None if mask is None else mask[indices],
        source=recording.source,
    )
    return replace(observation, _grid_precision_s=recording.timebase.grid_precision_s)
