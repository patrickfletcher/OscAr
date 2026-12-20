"""Display the detector's state intervals without estimating new crossings."""

from dataclasses import dataclass
from typing import Any, override

from PySide6.QtCore import QLineF, QPointF, Qt
from PySide6.QtGui import QColor, QPainter

from oscarkit.model import ObservationKey
from oscarkit.results import ObservationResult, StateInterval

from .preferences import status_text, time_text
from .style import PlotStyle, pen
from .trace_strip import TraceStrip


@dataclass(frozen=True, slots=True)
class PlateauWindow:
    """Keep the original interval objects and the window they belong to."""

    key: ObservationKey
    states: tuple[StateInterval, ...]
    unit: str
    start_s: float
    end_s: float
    missing: str

    @classmethod
    def from_result(cls, result: ObservationResult, unit: str) -> "PlateauWindow":
        """Use exactly the states returned for the current window and ROI."""
        obs = result.observation
        states = result.plateau.states
        return cls(
            obs.key,
            states,
            unit,
            float(obs.time_s[0]),
            float(obs.time_s[-1]),
            "" if states else status_text(result, result.plateau.status),
        )

    def tip(self, state: StateInterval | None) -> str:
        """Explain which boundaries can contribute to complete state widths."""
        key = self.key
        name = f"{key.readout} · ROI {key.roi_id} · Window {key.window_id}"
        if state is None:
            return f"{name}\nNo plateau states · {self.missing}"
        start = time_text(state.start_s, self.unit)
        end = time_text(state.end_s, self.unit)
        if state.state == "unknown":
            detail = "Starts between thresholds. No high or low state yet."
        elif state.left_censored or state.right_censored:
            where = (
                "Both ends"
                if state.left_censored and state.right_censored
                else "Start"
                if state.left_censored
                else "End"
            )
            detail = f"{where} uncertain · omitted from mean {state.state}-state width"
        else:
            detail = (
                f"State width · {time_text(state.end_s - state.start_s, self.unit)}"
            )
        return f"{name}\n{state.state.capitalize()} · {start} to {end}\n{detail}"


type PlateauRow = tuple[PlateauWindow, ...]


class PlateauStrip(TraceStrip[PlateauRow]):
    """Keep the high and low levels independent of the signal's vertical scale."""

    caption = "Plateau · high\nPlateau · low"
    axes = ("Left · high\nLeft · low", "Right · high\nRight · low")
    help_text = (
        "Dotted line · unknown state\nOpen circle · uncertain boundary (censored)\n"
        "Blank · no state reported"
    )

    def __init__(self, raw: Any, style: PlotStyle, index: int = 0) -> None:
        super().__init__(raw, style, index)
        self.setAccessibleName("Plateau states")

    def _level(self, state: StateInterval) -> float:
        if state.state == "unknown":
            return 0.0
        return self._height * (-0.23 if state.state == "high" else 0.23)

    @override
    def _tip(self, guide: PlateauRow, x: int, dy: float) -> str | None:
        for window in guide:
            if not self._x(window.start_s) - 0.5 <= x <= self._x(window.end_s) + 0.5:
                continue
            if not window.states:
                return window.tip(None)
            # At a shared edge, the pointer's height distinguishes the two states.
            hits = [
                s
                for s in window.states
                if self._x(s.start_s) - 0.5 <= x <= self._x(s.end_s) + 0.5
            ]
            if hits:
                return window.tip(min(hits, key=lambda s: abs(dy - self._level(s))))
        return None

    @override
    def _draw_row(self, p: QPainter, guide: PlateauRow, color: str, y: float) -> None:
        solid = pen(color, 2)
        solid.setCapStyle(Qt.PenCapStyle.FlatCap)
        dotted = pen(color, 2, Qt.PenStyle.DotLine)
        edge = pen(color, 1.4)
        p.setBrush(QColor(self._style.background))
        for window in guide:
            previous = None
            for state in window.states:
                x, end = self._x(state.start_s), self._x(state.end_s)
                level = y + self._level(state)
                p.setPen(dotted if state.state == "unknown" else solid)
                p.drawLine(QLineF(x, level, end, level))
                p.setPen(edge)
                # Clip only the painter. A zoom boundary cannot create a transition.
                if state.left_censored:
                    p.drawEllipse(QPointF(x, level), 3, 3)
                elif (
                    previous is not None
                    and not previous.right_censored
                    and previous.segment == state.segment
                    and previous.end_s == state.start_s
                ):
                    p.drawLine(QLineF(x, y + self._level(previous), x, level))
                if state.right_censored:
                    p.drawEllipse(QPointF(end, level), 3, 3)
                previous = state
