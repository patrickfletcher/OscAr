"""Display choices for steady-state windows. Each choice names one export field."""

from dataclasses import dataclass
from enum import Enum


class Feature(Enum):
    """Keep the table, plots and availability selector on the same quantity."""

    RAW_MEAN = "raw_mean", "Raw mean", "Raw mean"
    RAW_MEDIAN = "raw_median", "Raw median", "Raw median"
    SPREAD = "spread_p95_p5", "Spread", "Corrected spread · P95 - P5"
    RANGE = "signal_range", "Signal range", "Corrected signal range · P100 - P0"
    AMPLITUDE = "peak_amplitude_mean", "Peak amplitude", "Peak · mean amplitude"
    PEAK_INTERVAL = (
        "peak_crossing_to_crossing_mean_s",
        "Peak interval",
        "Peak · mean crossing interval",
    )
    PLATEAU_INTERVAL = (
        "plateau_crossing_to_crossing_mean_s",
        "Plateau interval",
        "Plateau · mean crossing interval",
    )
    TROUGH = (
        "peak_trough_to_trough_mean_s",
        "Trough to trough",
        "Peak · mean trough-to-trough interval",
    )
    OCCUPANCY = (
        "plateau_high_state_occupancy",
        "High-state occupancy",
        "Plateau · high-state occupancy",
    )
    FRACTION = (
        "plateau_up_to_down_fraction_mean",
        "Cycle fraction",
        "Plateau · mean up-to-down fraction",
    )
    POWER = "spectrum_total_power", "Total power", "Reference spectrum · total power"
    PERIOD = (
        "adaptive_spectral_period_s",
        "Spectral period",
        "Adaptive peak · spectral period",
    )
    REFERENCE_PEAK = (
        "peak_agreement_reference_crossing_to_crossing_mean_s",
        "Ref. peak interval",
        "Reference · peak crossing interval and harmonic",
    )
    REFERENCE_PLATEAU = (
        "plateau_agreement_reference_crossing_to_crossing_mean_s",
        "Ref. plateau interval",
        "Reference · plateau crossing interval and harmonic",
    )

    def __init__(self, column: str, label: str, title: str) -> None:
        self.column = column
        self.label = label
        self.title = title


CROSSINGS = (Feature.PEAK_INTERVAL, Feature.PLATEAU_INTERVAL)
RAW = (Feature.RAW_MEAN, Feature.RAW_MEDIAN)
SAMPLES = (*RAW, Feature.SPREAD, Feature.RANGE)
REFERENCE_INTERVALS = (Feature.REFERENCE_PEAK, Feature.REFERENCE_PLATEAU)
SPECTRUM = (Feature.POWER, Feature.PERIOD, *REFERENCE_INTERVALS)


@dataclass(frozen=True, slots=True)
class Bundle:
    """The first member takes focus if the previous feature leaves the table."""

    hint: str
    members: tuple[Feature, ...]


BUNDLES = {
    "Overview": Bundle(
        "Did level, variation or timing change?",
        (*CROSSINGS, Feature.RAW_MEAN, Feature.SPREAD),
    ),
    "Level and variation": Bundle(
        "Did the level shift, or did the pulses get larger?",
        (*SAMPLES, Feature.AMPLITUDE),
    ),
    "Cycles and plateaus": Bundle(
        "Did the cycles slow down or spend more time high?",
        (Feature.OCCUPANCY, Feature.AMPLITUDE, Feature.TROUGH, *CROSSINGS),
    ),
    "Spectrum and timing": Bundle(
        "H1 matches the crossing frequency. H2 matches twice that frequency.",
        (Feature.PERIOD, Feature.POWER, *REFERENCE_INTERVALS),
    ),
}
# Preserve the inspection order independently of the layout of the table.
INSPECT = (*CROSSINGS, *(f for f in Feature if f not in CROSSINGS))


@dataclass(frozen=True, slots=True)
class Heading:
    """Resolve catalog units once per readout, before filtering observations."""

    feature: Feature
    unit: str
    tooltip: str

    @property
    def name(self) -> str:
        """Include the unit on both the table and plot."""
        return self.feature.label + (f" ({self.unit})" if self.unit else "")
