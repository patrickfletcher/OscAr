"""Compare the same samples with independent vertical axes."""

import pyqtgraph as pg  # type: ignore[import-untyped]
from PySide6 import QtWidgets as W

from .plots import ReadoutPlots, panel
from .preferences import TIME_UNITS
from .style import PlotStyle


class _DualAxis:
    def __init__(self, style: PlotStyle) -> None:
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
        for i, (side, view) in enumerate(
            zip(("left", "right"), self.views, strict=True)
        ):
            curve = pg.PlotDataItem(connect="finite", pen=style.raw(i))
            view.addItem(curve)
            self.curves.append(curve)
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
        fit: bool,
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
            view = self.views[index]
            if fit:
                view.enableAutoRange(axis="y", enable=True)
                view.updateAutoRange()
            view.enableAutoRange(axis="y", enable=False)


class ReadoutOverlay(W.QWidget):
    """Use the existing raw and corrected curves for the two-readout view."""

    def __init__(self, style: PlotStyle) -> None:
        super().__init__()
        layout = W.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        self.caption = W.QLabel()
        self.caption.setWordWrap(True)
        layout.addWidget(self.caption)
        self.raw = _DualAxis(style)
        self.corrected = _DualAxis(style)
        self.corrected.plot.setXLink(self.raw.plot)
        layout.addWidget(self.raw.plot, 1)
        layout.addWidget(self.corrected.plot, 1)
        self._initialized = False

    def draw(
        self,
        sources: tuple[ReadoutPlots, ...],
        unit: str,
        layers: frozenset[str],
        bounds: tuple[float, float] | None,
    ) -> None:
        """Clear pending results, preserving both vertical scales when locked."""
        first, second = sources
        self.caption.setText(
            f"Left axis · {first.spec.label} (solid)      Right axis · "
            f"{second.spec.label} (dash-dot)     |     Independent scales"
        )
        fit = not self._initialized or ("fit_y" in layers and "lock" not in layers)
        for axis, corrected in ((self.raw, False), (self.corrected, True)):
            axis.bounds.setVisible(bounds is not None)
            if bounds:
                axis.bounds.setRegion(bounds)
            axis.draw(
                sources,
                corrected=corrected,
                unit=unit,
                fit=fit,
                smooth="smooth" in layers,
            )
        self._initialized = self._initialized or all(
            curve.getData()[0] is not None for curve in self.corrected.curves
        )
