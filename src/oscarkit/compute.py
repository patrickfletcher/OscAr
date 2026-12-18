"""Compose the numerical steps for one observation on its original clock."""

from oscarkit._agreement import event_spectrum_agreement
from oscarkit._analysis_support import find_support as find_support
from oscarkit._baseline import fit_baseline as fit_baseline
from oscarkit._detect import detect_peaks as detect_peaks
from oscarkit._detect import detect_plateaus as detect_plateaus
from oscarkit._detect import prepare_detector_input as prepare_detector_input
from oscarkit._spectrum import estimate_spectrum as estimate_spectrum
from oscarkit._summaries import summarize_samples
from oscarkit.model import Observation
from oscarkit.results import ObservationResult, PreparedDetectorInput
from oscarkit.settings import ProjectSettings, ReadoutSettings

__all__ = [
    "ObservationResult",
    "PreparedDetectorInput",
    "analyze",
    "detect_peaks",
    "detect_plateaus",
    "estimate_spectrum",
    "find_support",
    "fit_baseline",
    "prepare_detector_input",
]


def analyze(
    observation: Observation, settings: ReadoutSettings | ProjectSettings | None = None
) -> ObservationResult:
    """Prepare the selected segments once and measure both detectors on them.

    Project settings resolve to the observation's readout.
    """
    if isinstance(settings, ProjectSettings):
        settings = settings.for_readout(observation.key.readout)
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
