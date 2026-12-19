"""Event identities and labels for hovering over a marker."""

from collections.abc import Iterator
from dataclasses import dataclass

from oscarkit.model import ObservationKey
from oscarkit.results import DetectorEvent, ObservationResult

from .preferences import DisplayPreferences, time_text


@dataclass(frozen=True, slots=True, kw_only=True)
class Point:
    """Keep the window and readout attached to each marker."""

    window: str | None
    observation: ObservationKey
    event: DetectorEvent
    tooltip: str


def event_point_tooltip(x: float, y: float, data: Point) -> str:
    """Return the label captured with the point, independent of the current view."""
    return data.tooltip


def event_points(
    result: ObservationResult,
    window: str | None,
    preferences: DisplayPreferences,
    unit: str,
) -> Iterator[Point]:
    """Filter the returned events and supplementary points by display layer."""
    layers = preferences.layers
    if "events" not in layers:
        return
    key = result.observation.key
    for detector in (result.peak, result.plateau):
        if detector.detector not in layers:
            continue
        for segment in detector.segments:
            for event in (*segment.events, *segment.extrema):
                if event.kind not in layers or (
                    event.censored and "censored" not in layers
                ):
                    continue
                threshold = event.threshold
                label = "Threshold"
                if threshold is None:
                    threshold = segment.reversal_threshold
                    label = "Reversal threshold"
                lines = [
                    f"{detector.detector.capitalize()} detector · {event.kind}",
                    f"Recording {key.recording_id} · "
                    f"Window {window or 'Full recording'}",
                    f"ROI {key.roi_id} · {key.readout}",
                    f"Sample {event.sample} · Time {time_text(event.time_s, unit)} · "
                    f"Value {event.value:.6g} {detector.unit}",
                ]
                if threshold is not None:
                    lines.append(f"{label} {threshold:.6g} {detector.unit}")
                elif (
                    segment.up_threshold is not None
                    and segment.down_threshold is not None
                ):
                    lines.append(
                        f"Up and down thresholds {segment.up_threshold:.6g} and "
                        f"{segment.down_threshold:.6g} {detector.unit}"
                    )
                cycle = str(event.cycle) if event.cycle is not None else "unassigned"
                lines.append(f"Segment {event.segment} · Cycle {cycle}")
                if event.censored:
                    lines.append(
                        "Censored · unconfirmed"
                        if event.confirmed_s is None
                        else "Censored"
                    )
                if event.confirmed_s is not None:
                    lines.append(f"Confirmed at {time_text(event.confirmed_s, unit)}")
                yield Point(
                    window=window,
                    observation=key,
                    event=event,
                    tooltip="\n".join(lines),
                )
