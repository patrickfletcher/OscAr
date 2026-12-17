"""Compose the numerical steps for one observation on its original clock."""

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from oscarkit._agreement import Agreement, event_spectrum_agreement
from oscarkit._analysis_support import AnalysisSupport
from oscarkit._analysis_support import find_support as find_support
from oscarkit._baseline import BaselineResult
from oscarkit._baseline import fit_trend as fit_trend
from oscarkit._detect import PreparedDetectorInput as PreparedDetectorInput
from oscarkit._detect import detect_peaks as detect_peaks
from oscarkit._detect import detect_plateaus as detect_plateaus
from oscarkit._detect import prepare_detector_input as prepare_detector_input
from oscarkit._rules import RULE_VERSIONS
from oscarkit._spectrum import SpectrumResult
from oscarkit._spectrum import estimate_spectrum as estimate_spectrum
from oscarkit._summaries import SampleSummary, summarize_samples
from oscarkit.model import Observation
from oscarkit.results import DetectorResult
from oscarkit.settings import AnalysisSettings

__all__ = [
    "ObservationResult",
    "PreparedDetectorInput",
    "analyze",
    "detect_peaks",
    "detect_plateaus",
    "estimate_spectrum",
    "find_support",
    "fit_trend",
    "prepare_detector_input",
]


@dataclass(frozen=True, slots=True, kw_only=True)
class ObservationResult:
    """The prepared observation and both detectors' measurements."""

    prepared: PreparedDetectorInput
    peak: DetectorResult
    plateau: DetectorResult
    samples: SampleSummary
    peak_agreement: Agreement
    plateau_agreement: Agreement
    detector_difference_cells: float | None

    def features(self) -> dict[str, str | float | int | bool | None]:
        """Return the same scalar feature row that a standalone export writes."""
        from oscarkit.export import features

        return features(self)

    @property
    def rule_versions(self) -> tuple[str, ...]:
        """Return the calculation rules used for these measurements."""
        baseline = self.settings.resolved_baseline
        rules = (
            [RULE_VERSIONS["baseline." + baseline.trend.method]]
            if baseline.trend is not None
            else []
        )
        if baseline.correction == "fractional":
            rules.append(RULE_VERSIONS["baseline.fractional"])
        return tuple(
            dict.fromkeys(
                (
                    *rules,
                    *self.spectrum.rule_versions,
                    *self.peak.rule_versions,
                    *self.plateau.rule_versions,
                    RULE_VERSIONS["samples.summary"],
                    RULE_VERSIONS["agreement"],
                )
            )
        )

    @property
    def support(self) -> AnalysisSupport:
        """Return the selected support shared by every method."""
        return self.prepared.support

    @property
    def spectrum(self) -> SpectrumResult:
        """Return the unsmoothed reference spectrum."""
        return self.prepared.spectrum

    @property
    def observation(self) -> Observation:
        """Return the native input and its recording identity."""
        return self.prepared.observation

    @property
    def settings(self) -> AnalysisSettings:
        """Return the settings supplied to the calculation."""
        return self.prepared.settings

    @property
    def baseline(self) -> BaselineResult:
        """Return the baseline used to prepare detector input."""
        return self.prepared.baseline

    @property
    def baseline_level(self) -> float | None:
        """Return the fitted level when one constant was fitted."""
        pieces = self.baseline.pieces
        if len(pieces) == 1 and len(pieces[0].coefficients) == 1:
            return pieces[0].coefficients[0]
        return None

    @property
    def detector_values(self) -> NDArray[np.float64]:
        """Return the corrected trace when unsmoothed, or the selected filter output.

        The prepared input exposes exactly the samples supplied to both detectors.
        """
        if (
            self.settings.detector_input.lowpass_cutoff_hz is None
            and not self.settings.detector_input.spectrum_guided
        ):
            return self.baseline.corrected.copy()
        return self.prepared.values.copy()


def analyze(
    observation: Observation, settings: AnalysisSettings | None = None
) -> ObservationResult:
    """Prepare the selected segments once and measure both detectors on them."""
    prepared = prepare_detector_input(observation, settings)
    peak, plateau = detect_peaks(prepared), detect_plateaus(prepared)
    peak_hz, plateau_hz = peak.timing.frequency_hz, plateau.timing.frequency_hz
    duration = prepared.spectrum.native_duration_s
    difference = (
        abs(peak_hz - plateau_hz) * duration
        if peak_hz is not None and plateau_hz is not None and duration is not None
        else None
    )
    return ObservationResult(
        prepared=prepared,
        peak=peak,
        plateau=plateau,
        samples=summarize_samples(prepared.support),
        peak_agreement=event_spectrum_agreement(peak, prepared.spectrum),
        plateau_agreement=event_spectrum_agreement(plateau, prepared.spectrum),
        detector_difference_cells=difference,
    )
