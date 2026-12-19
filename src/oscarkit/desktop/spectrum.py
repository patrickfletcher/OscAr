"""Display returned Hann densities and peak support for the active window."""

from typing import Any

import numpy as np
import pyqtgraph as pg  # type: ignore[import-untyped]
from PySide6 import QtWidgets as W
from PySide6.QtCore import Qt
from PySide6.QtGui import QColor

from oscarkit.model import ObservationKey

from .model import InspectorModel
from .preferences import frequency_scale, status_text, time_text
from .style import PlotStyle, pen


class SpectrumPanel:
    """Keep the prototype's active spectrum independent of time-axis zoom."""

    def __init__(
        self, plot: Any, style: PlotStyle, index: int, *, overlay_view: Any = None
    ) -> None:
        self.plot = plot
        self._overlay = overlay_view is not None
        self.view = overlay_view if self._overlay else plot.getViewBox()
        self._side = "right" if self._overlay and index else "left"
        self._style = style
        self.caption = W.QLabel()
        self.caption.setTextFormat(Qt.TextFormat.PlainText)
        self.caption.setWordWrap(True)
        color = style.readouts[index] if self._overlay else style.foreground
        self.plot.setLabel(self._side, "Density", color=color)
        self.curve = pg.PlotDataItem(pen=style.raw(index, overlay=self._overlay))
        self.view.addItem(self.curve)
        self.curve.setZValue(5)
        self.marker = pg.PlotDataItem(
            pen=None,
            symbol="d" if self._side == "right" else "o",
            symbolSize=11 if self._overlay and index == 0 else 8,
            symbolPen=pen(color if self._overlay else style.focus, 1.5),
            symbolBrush=style.background,
        )
        self.view.addItem(self.marker)
        self.marker.setZValue(10)
        self.search = self._region(fixed=False)
        self.bands: list[Any] = []
        self.peers: dict[str, Any] = {}
        self._extent: float | None = None
        self._height: float | None = None

    def _region(self, *, fixed: bool) -> Any:
        color = self._style.baseline if fixed else self._style.window
        fill = QColor(color)
        # Each readout contributes its own supported range in the overlay.
        fill.setAlpha((30 if fixed else 18) // (2 if self._overlay else 1))
        outline = pen(
            color, 1, Qt.PenStyle.DashLine if fixed else Qt.PenStyle.SolidLine
        )
        region = pg.LinearRegionItem(movable=False, brush=fill, pen=outline)
        region.setZValue(-4 if fixed else -5)
        self.plot.addItem(region, ignoreBounds=True)
        return region

    def frequency_axis(self, model: InspectorModel, *, refit: bool = False) -> None:
        """Set the linked axis once per clock, before any readout arrives."""
        factor, _ = frequency_scale(model.time_unit)
        extent = factor * 0.5 / model.draft.recording.timebase.sampling_interval_s
        if np.isfinite(extent) and (refit or extent != self._extent):
            self._extent = extent
            self.plot.setXRange(0, extent, padding=0.015)

    def fit_density(self) -> None:
        """Reset the independent vertical scale of this readout."""
        if self._height is not None:
            self.view.setYRange(-0.045 * self._height, 1.12 * self._height, padding=0)

    def draw(
        self, model: InspectorModel, key: str, completed: set[ObservationKey]
    ) -> None:
        """Draw one readout from the same measurement as the detector traces."""
        s = model.selection
        peers = (
            not self._overlay
            and bool(model.parent_id)
            and "context" in model.preferences.layers
        )
        # Other windows can add markers to the traces. Leave this spectrum
        # and its zoom alone when none of its curves changed.
        if completed and not any(
            (s.window_id is None or obs.window_id == s.window_id)
            and (obs.roi_id == s.roi_id or peers)
            for obs in completed
        ):
            return
        measurement = model.measurement(s.window_id, s.roi_id, key)
        label = f"{s.window_id or 'Full recording'} · Spectrum"
        if self._overlay:
            label = f"{self._side.title()} · {model.readout_names[key]} · {label}"
        factor, unit = frequency_scale(model.time_unit)
        axis = f"Frequency ({unit})"
        if self.plot.getAxis("bottom").labelText != axis:
            self.plot.setLabel("bottom", axis, color=self._style.foreground)
        self.marker.clear()
        self.search.hide()
        for band in self.bands:
            band.hide()
        for curve in self.peers.values():
            curve.clear()
        result = measurement.result if measurement else None
        if result is None or not result.spectrum.frequency_hz.size:
            self.curve.clear()
            self._height = None
            if result is not None:
                reason = status_text(result, result.spectrum.status)
            elif measurement:
                reason = measurement.diagnostic or "Excluded"
            elif model.moving_bounds:
                reason = "Preview"
            else:
                reason = (
                    "Pending"
                    if model.request(s.window_id, s.roi_id, key)
                    else "Missing channel"
                )
            self.caption.setText(f"{label} · {reason}")
            self.caption.setToolTip("")
            return

        spec = result.spectrum
        # Express both axes in the same frequency unit. The product of
        # density and bin width must stay invariant under the unit change.
        density = (
            spec.psd_unit.replace("/Hz", "/(cycles/min)")
            if factor == 60
            else spec.psd_unit
        )
        smooth = "smooth" in model.preferences.layers
        self.curve.opts["antialias"] = smooth
        self.curve.setData(spec.frequency_hz * factor, spec.psd / factor)
        high = float(np.max(spec.psd))
        # Compare the same family as on the corrected traces. Only show
        # comparisons with a spectrum for this window and the same units.
        if peers:
            for roi in model.comparison_rois:
                m = model.measurement(s.window_id, roi, key)
                if not m or not m.result:
                    continue
                peer = m.result.spectrum
                if peer.unit != spec.unit or not peer.frequency_hz.size:
                    continue
                if roi not in self.peers:
                    self.peers[roi] = self.plot.plot()
                curve = self.peers[roi]
                line = (
                    pen(self._style.parent, 1.4, Qt.PenStyle.DashLine)
                    if roi == model.parent_id
                    else pen(self._style.context, 1)
                )
                curve.setData(
                    peer.frequency_hz * factor,
                    peer.psd / factor,
                    pen=line,
                    antialias=smooth,
                )
                high = max(high, float(np.max(peer.psd)))
        self._height = high / factor if high > 0 else 1.0
        self.fit_density()
        peak = spec.adaptive
        details = ["Hann spectrum of the reference segment before detector smoothing."]
        if (
            peak.low_hz is not None
            and peak.high_hz is not None
            and peak.low_hz < peak.high_hz
        ):
            self.search.setRegion((peak.low_hz * factor, peak.high_hz * factor))
            self.search.show()
            details.append(
                f"Search · {peak.low_hz * factor:.6g} to "
                f"{peak.high_hz * factor:.6g} {unit}"
            )
        for i, band in enumerate(spec.bands):
            if i == len(self.bands):
                self.bands.append(self._region(fixed=True))
            region = self.bands[i]
            region.setRegion((band.low_hz * factor, band.high_hz * factor))
            region.show()
            details.append(
                f"{band.name} · {band.low_hz * factor:.6g} to "
                f"{band.high_hz * factor:.6g} {unit} · {band.status.description}"
            )
        if (
            peak.frequency_hz is not None
            and peak.density is not None
            and peak.spectral_period_s is not None
        ):
            self.marker.setData([peak.frequency_hz * factor], [peak.density / factor])
            summary = (
                f"Peak period {time_text(peak.spectral_period_s, model.time_unit)}"
            )
            if peak.near_edge:
                summary += " · Near edge"
        else:
            summary = status_text(result, peak.status)
        self.caption.setText(f"{label} ({density}) · {summary}")
        self.caption.setToolTip("\n".join(details))
