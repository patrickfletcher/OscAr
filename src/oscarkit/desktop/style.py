"""Visual roles shared by the trace panels and comparison view."""

from dataclasses import dataclass

from PySide6.QtCore import Qt
from PySide6.QtGui import QColor, QPen


@dataclass(frozen=True, slots=True, kw_only=True)
class PlotStyle:
    """Keep colors and redundant line and marker cues together."""

    background: str = "#ffffff"
    foreground: str = "#283d4c"
    readouts: tuple[str, ...] = ("#116782", "#983b40", "#00785e", "#745192")
    baseline: str = "#b36913"
    detector: str = "#6a51a3"
    context: str = "#afbdc6"
    parent: str = "#7a909e"
    selected_roi: str = "#966400"
    excluded: str = "#af522b"
    bridge: str = "#773db4"
    window: str = "#508e9f"
    peak: str = "#b2182b"
    plateau: str = "#2166ac"
    focus: str = "#212a32"
    marker_size: int = 9

    @classmethod
    def for_theme(cls, *, dark: bool) -> "PlotStyle":
        """Keep the same cues in both plot themes."""
        if not dark:
            return cls()
        return cls(
            background="#15232f",
            foreground="#e8f0f4",
            readouts=("#69d5ef", "#ffb097", "#6fe3ba", "#caafff"),
            baseline="#f4c35e",
            detector="#d0acff",
            context="#627989",
            parent="#bfd0db",
            selected_roi="#ffdb66",
            excluded="#ffb45e",
            bridge="#deaaff",
            peak="#ff8395",
            plateau="#81bcff",
            focus="#ffffff",
            window="#8bd1e2",
        )

    def raw(self, index: int, *, overlay: bool = False) -> QPen:
        """Distinguish overlaid readouts by pattern. Separate traces stay solid."""
        pattern = (
            Qt.PenStyle.DashDotLine if overlay and index == 1 else Qt.PenStyle.SolidLine
        )
        return pen(self.readouts[index % len(self.readouts)], 2.1, pattern)

    def corrected(self, index: int, *, behind: bool, overlay: bool = False) -> QPen:
        """Leave the unsmoothed samples visible behind the detector input."""
        line = self.raw(index, overlay=overlay)
        if behind:
            color = line.color()
            color.setAlpha(118)
            line.setColor(color)
            line.setWidthF(3.2)
        return line

    def detector_pen(self, index: int, *, overlay: bool = False) -> QPen:
        """Distinguish the detector trace by weight even when colors coincide."""
        if not overlay:
            return pen(self.detector, 1.5)
        line = self.raw(index, overlay=True)
        line.setWidthF(1.5)
        return line


def pen(color: str, width: float, pattern: Qt.PenStyle = Qt.PenStyle.SolidLine) -> QPen:
    """Keep the line width in screen pixels under zoom."""
    line = QPen(QColor(color), width, pattern)
    line.setCosmetic(True)
    return line
