"""Compare the same samples with independent vertical axes."""

import pyqtgraph as pg  # type: ignore[import-untyped]
from PySide6 import QtWidgets as W

from .plots import Bounds, EventMarkers, ReadoutPlots, fit_curves_y, panel
from .preferences import TIME_UNITS
from .style import PlotStyle


class _DualAxis:
    def __init__(self, style: PlotStyle, *, corrected: bool) -> None:
        self.plot = panel(style)
        self.plot.showAxis("right")
        self.bounds = pg.LinearRegionItem(
            movable=False,
            brush=pg.mkBrush(80, 142, 159, 28),
            pen=style.window,
        )
        self.plot.addItem(self.bounds, ignoreBounds=True)
        self.bounds.setZValue(-3)
        left = self.plot.getViewBox()
        right = pg.ViewBox(enableMenu=False)
        self.plot.scene().addItem(right)
        self.plot.getAxis("right").linkToView(right)
        # Put the dash-dot curve above the solid line when traces coincide.
        right.setZValue(1)
        right.setMouseEnabled(x=False, y=False)
        right.setXLink(left)
        self.views = (left, right)
        left.sigResized.connect(self._resize)
        self._resize()
        self.curves = []
        self.markers: list[EventMarkers] = []
        self._scaled: set[int] = set()
        self._centered = [False, False]
        for i, (side, view) in enumerate(
            zip(("left", "right"), self.views, strict=True)
        ):
            curve = pg.PlotDataItem(connect="finite", pen=style.raw(i, overlay=True))
            view.addItem(curve)
            self.curves.append(curve)
            if corrected:
                markers = EventMarkers(style, overlay_index=i)
                view.addItem(markers)
                self.markers.append(markers)
            axis = self.plot.getAxis(side)
            axis.setWidth(96)
            axis.setPen(style.readouts[i])
            axis.setTextPen(style.readouts[i])
            axis.enableAutoSIPrefix(False)
        self.plot.setToolTip("Read each trace on its own vertical axis.")

    def _resize(self) -> None:
        left, right = self.views
        right.setGeometry(left.sceneBoundingRect())
        right.linkedViewChanged(left, right.XAxis)

    def draw(
        self,
        sources: tuple[ReadoutPlots, ...],
        *,
        corrected: bool,
        unit: str,
        smooth: bool,
    ) -> None:
        self.plot.getAxis("bottom").setScale(1 / TIME_UNITS[unit])
        self.plot.setLabel("bottom", f"Source time ({unit})")
        for index, source in enumerate(sources):
            layer = source.corrected_line if corrected else source.raw_line
            x, y = layer.getData()
            if x is None:
                self.curves[index].clear()
            else:
                self.curves[index].setData(x, y, antialias=smooth)
            plot = source.corrected if corrected else source.raw
            label = plot.getAxis("left").labelText
            side = ("left", "right")[index]
            self.plot.setLabel(
                side,
                f"{source.spec.label} · {label}",
                color=source.plot_style.readouts[index],
            )
            self._centered[index] = corrected and source.baseline.xData is not None

    def fit_y(self, bounds: Bounds | None, *, refit: bool) -> None:
        for i, view in enumerate(self.views):
            if refit or i not in self._scaled:
                items = [self.curves[i]]
                if self.markers:
                    items.append(self.markers[i])
                if fit_curves_y(view, items, bounds, symmetric=self._centered[i]):
                    self._scaled.add(i)
                else:
                    self._scaled.discard(i)


class ReadoutOverlay(W.QWidget):
    """Use the existing raw and corrected curves for the two-readout view."""

    def __init__(self, style: PlotStyle) -> None:
        super().__init__()
        layout = W.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        self.caption = W.QLabel()
        self.caption.setWordWrap(True)
        layout.addWidget(self.caption)
        self.raw = _DualAxis(style, corrected=False)
        self.corrected = _DualAxis(style, corrected=True)
        self.corrected.plot.setXLink(self.raw.plot)
        layout.addWidget(self.raw.plot, 1)
        layout.addWidget(self.corrected.plot, 1)

    def show_points(self, sources: tuple[ReadoutPlots, ...]) -> None:
        """Use the same filtered points as the separate readouts."""
        for markers, source in zip(self.corrected.markers, sources, strict=True):
            markers.draw(source.points)

    def draw(
        self,
        sources: tuple[ReadoutPlots, ...],
        unit: str,
        layers: frozenset[str],
        bounds: tuple[float, float] | None,
    ) -> None:
        """Clear pending results, preserving both vertical scales when locked."""
        first, second = sources
        self.show_points(sources)
        self.caption.setText(
            f"Left axis · {first.spec.label} (solid)      Right axis · "
            f"{second.spec.label} (dash-dot)     |     Independent scales"
        )
        for axis, corrected in ((self.raw, False), (self.corrected, True)):
            axis.bounds.setVisible(bounds is not None)
            if bounds:
                axis.bounds.setRegion(bounds)
            axis.draw(
                sources,
                corrected=corrected,
                unit=unit,
                smooth="smooth" in layers,
            )

    def fit_y(self, bounds: Bounds | None, *, refit: bool) -> None:
        """Fit each readout independently, centering baseline corrections on zero."""
        for axis in (self.raw, self.corrected):
            axis.fit_y(bounds, refit=refit)
