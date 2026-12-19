"""Local, display-only choices. All stored bounds use the source clock in seconds."""

from dataclasses import dataclass
from typing import Final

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
