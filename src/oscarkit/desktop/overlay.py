"""Compare the same samples with independent vertical axes."""

from typing import Any, Literal

import pyqtgraph as pg  # type: ignore[import-untyped]
from PySide6 import QtWidgets as W
from PySide6.QtCore import Qt

from .guides import TraceGuides
from .model import InspectorModel
from .plateau_strip import PlateauStrip
from .plots import Bounds, EventMarkers, ReadoutPlots, fit_curves_y, panel, time_axes
from .segment_strip import ExcludedMarkers, SegmentStrip
from .spectrum import SpectrumPanel
from .style import PlotStyle, pen


class _DualAxis:
    def __init__(self, style: PlotStyle) -> None:
        self.style = style
        self.plot = panel(style)
        self.plot.showAxis("right")
        left = self.plot.getViewBox()
        right = pg.ViewBox(enableMenu=False)
        self.plot.scene().addItem(right)
        self.plot.getAxis("right").linkToView(right)
        # Keep the right axis above the shared window shading.
        right.setZValue(1)
        right.setMouseEnabled(x=False, y=False)
        right.setXLink(left)
        self.views = (left, right)
        left.sigResized.connect(self._resize)
        self._resize()
        for i, side in enumerate(("left", "right")):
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


def _copy_curve(source: Any, target: Any, smooth: bool) -> None:
    x, y = source.getData()
    if x is None or not source.isVisible():
        target.clear()
    else:
        target.setData(x, y, antialias=smooth)


class _TraceAxes(_DualAxis):
    def __init__(
        self, style: PlotStyle, role: Literal["raw", "corrected", "detector"]
    ) -> None:
        super().__init__(style)
        self.role = role
        self.curves = []
        self.baselines = []
        self.inputs = []
        self.markers: list[EventMarkers] = []
        self._scaled: set[int] = set()
        self._centered = [False, False]
        for i, view in enumerate(self.views):
            curve = pg.PlotDataItem(connect="finite", pen=style.raw(i))
            view.addItem(curve)
            self.curves.append(curve)
            if role == "raw":
                fit = pg.PlotDataItem(
                    connect="finite",
                    pen=pen(style.readouts[i], 1.6, Qt.PenStyle.DashLine),
                )
                view.addItem(fit)
                self.baselines.append(fit)
            if role == "corrected":
                filtered = pg.PlotDataItem(
                    connect="finite", pen=style.detector_pen(i, overlay=True)
                )
                view.addItem(filtered)
                self.inputs.append(filtered)
            if role != "raw":
                markers = EventMarkers(style, overlay_index=i)
                view.addItem(markers)
                self.markers.append(markers)

    def draw(self, sources: tuple[ReadoutPlots, ...], *, smooth: bool) -> None:
        for i, source in enumerate(sources):
            if self.role == "raw":
                plot, layer = source.raw, source.raw_line
                _copy_curve(source.baseline, self.baselines[i], smooth)
            elif self.role == "corrected":
                plot, layer = source.corrected, source.corrected_line
                filtered = self.inputs[i]
                _copy_curve(source.detector_line, filtered, smooth)
                self.curves[i].setPen(
                    self.style.corrected(i, behind=filtered.xData is not None)
                )
            else:
                plot, layer = source.detector, source.input_line
            _copy_curve(layer, self.curves[i], smooth)
            side = ("left", "right")[i]
            label = plot.getAxis("left").labelText
            axis = self.plot.getAxis(side)
            if axis.labelText != label:
                self.plot.setLabel(side, label, color=self.style.readouts[i])
                axis.resizeEvent(None)
            self._centered[i] = self.role != "raw" and source.baseline.xData is not None

    def fit_y(self, bounds: Bounds | None, *, refit: bool) -> None:
        for i, view in enumerate(self.views):
            if refit or i not in self._scaled:
                items = [self.curves[i]]
                if self.baselines:
                    items.append(self.baselines[i])
                if self.inputs:
                    items.append(self.inputs[i])
                if self.markers:
                    items.append(self.markers[i])
                if fit_curves_y(view, items, bounds, symmetric=self._centered[i]):
                    self._scaled.add(i)
                else:
                    self._scaled.discard(i)


class ReadoutOverlay(W.QWidget):
    """Use the same curves and window guides for the two-readout view."""

    def __init__(self, style: PlotStyle) -> None:
        super().__init__()
        layout = W.QVBoxLayout(self)
        self._stack = layout
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(2)
        self.caption = W.QLabel()
        self.caption.setTextFormat(Qt.TextFormat.PlainText)
        self.caption.setWordWrap(True)
        layout.addWidget(self.caption)
        self.raw = _TraceAxes(style, "raw")
        self.strip = SegmentStrip(self.raw.plot, style)
        self.excluded_samples = (ExcludedMarkers(style), ExcludedMarkers(style))
        for view, markers in zip(self.raw.views, self.excluded_samples, strict=True):
            view.addItem(markers, ignoreBounds=True)
        self.corrected = _TraceAxes(style, "corrected")
        self.detector = _TraceAxes(style, "detector")
        self._traces = (self.raw, self.corrected, self.detector)
        self.frequency: _DualAxis | None = None
        self.spectra: tuple[SpectrumPanel, ...] = ()
        self.guides = TraceGuides(tuple(axis.plot for axis in self._traces), style)
        for axis in self._traces:
            if axis is not self.raw:
                axis.plot.setXLink(self.raw.plot)
            layout.addWidget(axis.plot, 1)
            if axis is self.raw:
                layout.addWidget(self.strip)
        self.plateau = PlateauStrip(self.raw.plot, style)
        layout.addWidget(self.plateau)

    def show_recording(self, model: InspectorModel) -> None:
        """Update shared bounds before a drag or a pending measurement."""
        self.guides.draw(model)
        separate = "separate" in model.preferences.layers
        time_axes(self.guides.panels, separate, model.time_unit, self.raw.style)
        show = "spectrum" in model.preferences.layers
        if show and self.frequency is None:
            # Only the frequency axis is shared. The densities can have
            # different units and peaks, and one can be unavailable.
            self.frequency = _DualAxis(self.raw.style)
            self.spectra = tuple(
                SpectrumPanel(self.frequency.plot, self.raw.style, i, overlay_view=view)
                for i, view in enumerate(self.frequency.views)
            )
            captions = W.QHBoxLayout()
            for spectrum in self.spectra:
                captions.addWidget(spectrum.caption, 1)
            self._stack.addLayout(captions)
            self._stack.addWidget(self.frequency.plot, 1)
        if self.frequency:
            self.frequency.plot.setVisible(show)
            for spectrum in self.spectra:
                spectrum.caption.setVisible(show)
            if show:
                self.spectra[0].frequency_axis(model)

    def show_annotations(
        self, sources: tuple[ReadoutPlots, ...], layers: frozenset[str]
    ) -> None:
        """Follow each detector input with its own markers and states."""
        self.strip.display(tuple(s.support for s in sources), "segments" in layers)
        for markers, source in zip(self.excluded_samples, sources, strict=True):
            markers.draw(source.support)
        self.plateau.display(
            tuple(source.states for source in sources), "states" in layers
        )
        active = self.corrected if self.detector.plot.isHidden() else self.detector
        for axis in (self.corrected, self.detector):
            for markers, source in zip(axis.markers, sources, strict=True):
                if axis is active:
                    markers.draw(source.points)
                elif markers.data.size:
                    markers.draw([])

    def draw(self, sources: tuple[ReadoutPlots, ...], layers: frozenset[str]) -> None:
        """Clear pending results, preserving both vertical scales when locked."""
        first, second = sources
        self.show_annotations(sources, layers)
        for axis in self._traces:
            if not axis.plot.isHidden():
                axis.draw(sources, smooth="smooth" in layers)
        caption = (
            f"Left · {first.name}    Right · {second.name}    |    Independent scales"
        )
        if any(b.xData is not None for b in self.raw.baselines):
            caption += "     |     Dashed lines · fitted baselines"
        elif any(s.baseline.xData is not None for s in sources):
            caption += "     |     Fitted baselines hidden"
        self.caption.setText(caption)

    def fit_y(self, bounds: Bounds | None, *, refit: bool) -> None:
        """Fit each readout independently, centering baseline corrections on zero."""
        for axis in self._traces:
            if not axis.plot.isHidden():
                axis.fit_y(bounds, refit=refit)
