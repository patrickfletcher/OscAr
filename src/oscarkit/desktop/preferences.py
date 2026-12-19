"""Local, display-only choices. All stored bounds use the source clock in seconds."""

from dataclasses import dataclass
from typing import Final

from oscarkit.model import ReadoutSpec
from oscarkit.results import ObservationResult, Status

DEFAULT_LAYERS: Final = frozenset(
    {
        "fit_y",
        "smooth",
        "context",
        "baseline",
        "detector",
        "events",
        "peak",
        "maximum",
        "minimum",
        "censored",
    }
)
TIME_UNITS: Final = {"s": 1.0, "min": 60.0, "ms": 0.001}


def readout_names(readouts: tuple[ReadoutSpec, ...]) -> dict[str, str]:
    """Keep readable labels unless they would make a choice ambiguous."""
    names = {
        r.key: r.key if r.label == r.key else f"{r.label} ({r.key})" for r in readouts
    }
    if len(set(names.values())) != len(names):
        return {r.key: r.key for r in readouts}
    return names


@dataclass(frozen=True, slots=True, kw_only=True)
class DisplayPreferences:
    """Use the file's time unit unless the user selects one explicitly."""

    layers: frozenset[str] = DEFAULT_LAYERS
    time_unit: str = "source"

    def unit(self, source: str) -> str:
        """Resolve a label for the current recording."""
        return source if self.time_unit == "source" else self.time_unit


@dataclass(frozen=True, slots=True, kw_only=True)
class RecordingView:
    """Remember zoom and window following independently for each recording."""

    time_range_s: tuple[float, float] | None = None
    follow: bool = False


def time_text(seconds: float, unit: str) -> str:
    """Label a time on the displayed scale."""
    return f"{seconds / TIME_UNITS[unit]:.6g} {unit}"


def frequency_scale(time_unit: str) -> tuple[float, str]:
    """Convert Hz for the settings, plots and measurement summary."""
    return (60.0, "cycles/min") if time_unit == "min" else (1.0, "Hz")


def status_text(result: ObservationResult, status: Status) -> str:
    """Show the failed baseline when it prevented a downstream measurement."""
    if (
        status == Status.UPSTREAM_UNAVAILABLE
        and result.support.reference_segment is None
    ):
        cause = result.baseline.status
        if cause not in (Status.OK, Status.NOT_REQUESTED):
            return cause.description
    return status.description
