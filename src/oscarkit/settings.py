"""Explicit settings for measurements available in the headless package."""

from dataclasses import dataclass, field
from math import isfinite
from typing import Literal


@dataclass(frozen=True, slots=True, kw_only=True)
class PolynomialTrend:
    """Fit a constant, line or quadratic on retained native samples."""

    degree: int = 0
    method: Literal["polynomial"] = field(default="polynomial", init=False)

    def __post_init__(self) -> None:
        """Limit the degree to the fitted methods supported by the package."""
        if type(self.degree) is not int or self.degree not in (0, 1, 2):
            raise ValueError("Polynomial degree must be 0, 1 or 2.")


@dataclass(frozen=True, slots=True, kw_only=True)
class AnchoredButterworthTrend:
    """Fit a quadratic anchor and low-pass filter its residual in both directions."""

    transition_hz: float
    max_interpolation_gap_s: float
    grid_interval_s: float | None = None
    order: int = 3
    anchor_degree: int = 2
    edge: str = "gustafsson"
    method: Literal["anchored_butterworth"] = field(
        default="anchored_butterworth", init=False
    )

    def __post_init__(self) -> None:
        """Check filter and grid settings in seconds and hertz."""
        for value in (self.transition_hz, self.max_interpolation_gap_s):
            if type(value) is bool or not isfinite(value) or value <= 0:
                raise ValueError(
                    "Frequency and interpolation gap must be positive and finite."
                )
        if self.grid_interval_s is not None:
            if (
                type(self.grid_interval_s) is bool
                or not isfinite(self.grid_interval_s)
                or self.grid_interval_s <= 0
            ):
                raise ValueError("Grid interval must be positive and finite.")
            if self.transition_hz >= 0.5 / self.grid_interval_s:
                raise ValueError("Transition frequency must be below grid Nyquist.")
        if type(self.order) is not int or self.order < 1:
            raise ValueError("Filter order must be a positive integer.")
        if (
            type(self.anchor_degree) is not int
            or self.anchor_degree != 2
            or self.edge != "gustafsson"
        ):
            raise ValueError(
                "The anchored filter uses a quadratic and Gustafsson edges."
            )


@dataclass(frozen=True, slots=True, kw_only=True)
class BaselineSettings:
    """Specify the trend estimate independently of the reported signal units."""

    trend: PolynomialTrend | AnchoredButterworthTrend | None = None
    correction: Literal["none", "subtract", "fractional"] = "none"
    split: Literal["never", "at_breaks", "when_excluded"] = "never"

    def __post_init__(self) -> None:
        """Require a fitted trend for either correction."""
        if self.trend is not None and not isinstance(
            self.trend, (PolynomialTrend, AnchoredButterworthTrend)
        ):
            raise ValueError("Choose a supported trend.")
        if self.correction not in ("none", "subtract", "fractional"):
            raise ValueError("Choose none, subtract or fractional for correction.")
        if self.trend is None and self.correction != "none":
            raise ValueError("A baseline correction needs a fitted trend.")
        if self.split not in ("never", "at_breaks", "when_excluded"):
            raise ValueError("Choose never, at_breaks or when_excluded for trend fits.")


def validate_sampling(max_gap_intervals: float, bridge_max_s: float) -> None:
    """Check the shared limits for original acquisition gaps and marked exclusions."""
    if not isfinite(max_gap_intervals) or max_gap_intervals < 1:
        raise ValueError("Maximum gap must be finite and at least one interval.")
    if not isfinite(bridge_max_s) or bridge_max_s < 0:
        raise ValueError("Maximum bridge width must be finite and nonnegative.")


@dataclass(frozen=True, slots=True, kw_only=True)
class FrequencyBand:
    """A named, positive frequency interval in hertz."""

    name: str
    low_hz: float
    high_hz: float

    def __post_init__(self) -> None:
        """Validate the name and frequency range."""
        if not self.name or not self.name.isidentifier():
            raise ValueError("Give each frequency band an identifier.")
        _frequency_bounds(self.low_hz, self.high_hz)


def _frequency_bounds(low: float, high: float) -> None:
    if not 0 < low < high or not isfinite(high):
        raise ValueError("Band edges must be increasing, positive and finite in hertz.")


@dataclass(frozen=True, slots=True, kw_only=True)
class SpectrumSettings:
    """Reference spectrum, search support and named fixed frequency bands."""

    detrend: Literal["none", "constant", "linear"] = "constant"
    target_hz: tuple[float, float] | None = None
    bands: tuple[FrequencyBand, ...] = ()
    primary_band: str = "primary"
    minimum_cycles: float = 2.0
    limited_cycles: float = 3.0
    strong_cycles: float = 5.0
    minimum_samples_per_cycle: float = 5.0

    def __post_init__(self) -> None:
        """Validate frequency ranges and duration requirements."""
        if self.detrend not in ("none", "constant", "linear"):
            raise ValueError("Choose none, constant or linear for spectral detrending.")
        if self.target_hz is not None:
            _frequency_bounds(*self.target_hz)
            object.__setattr__(self, "target_hz", tuple(self.target_hz))
        bands = tuple(self.bands)
        if not all(isinstance(b, FrequencyBand) for b in bands):
            raise ValueError("Supply FrequencyBand objects for spectral bands.")
        if len({b.name for b in bands}) != len(bands):
            raise ValueError("Each named frequency band needs a unique name.")
        object.__setattr__(self, "bands", bands)
        if (
            not 0 < self.minimum_cycles <= self.limited_cycles <= self.strong_cycles
            or not isfinite(self.strong_cycles)
        ):
            raise ValueError(
                "Spectral support tiers need increasing positive, finite cycle counts."
            )
        if (
            not isfinite(self.minimum_samples_per_cycle)
            or self.minimum_samples_per_cycle < 2
        ):
            raise ValueError(
                "Supply at least two samples per cycle for the spectral search."
            )


@dataclass(frozen=True, slots=True, kw_only=True)
class AgreementSettings:
    """Harmonics and resolution-cell tolerance for comparing frequencies."""

    half_cells: float = 0.5
    harmonics: tuple[int, ...] = (1, 2, 3)

    def __post_init__(self) -> None:
        """Validate the harmonic search and tolerance."""
        harmonics = tuple(self.harmonics)
        if (
            not harmonics
            or any(type(h) is not int or h < 1 for h in harmonics)
            or tuple(sorted(set(harmonics))) != harmonics
        ):
            raise ValueError("Supply increasing, distinct positive integer harmonics.")
        object.__setattr__(self, "harmonics", harmonics)
        if not isfinite(self.half_cells) or self.half_cells <= 0:
            raise ValueError(
                "The tolerance in resolution cells must be positive and finite."
            )


@dataclass(frozen=True, slots=True, kw_only=True)
class PeakSettings:
    """Reversal threshold and span level for peak cycles."""

    reversal_fraction: float = 0.35
    minimum_reversal: float = 0.0
    span_level: float = 0.5

    def __post_init__(self) -> None:
        """Check the limits of the reversal rule and span level."""
        if not (0 < self.reversal_fraction < 1 and 0 < self.span_level < 1):
            raise ValueError(
                "Reversal fraction and span level must lie strictly between 0 and 1."
            )
        if not isfinite(self.minimum_reversal) or self.minimum_reversal < 0:
            raise ValueError("Minimum reversal must be finite and nonnegative.")


@dataclass(frozen=True, slots=True, kw_only=True)
class PlateauSettings:
    """Up and down thresholds in fractions of the range or detector signal units."""

    threshold_method: Literal["relative_range", "absolute"] = "relative_range"
    up_threshold: float = 0.5
    down_threshold: float = 0.4

    def __post_init__(self) -> None:
        """Require ordered, finite thresholds and fractions in the unit interval."""
        if self.threshold_method not in ("relative_range", "absolute"):
            raise ValueError(
                "Choose relative_range or absolute for plateau thresholds."
            )
        if any(
            isinstance(v, bool) or not isfinite(v)
            for v in (self.up_threshold, self.down_threshold)
        ):
            raise ValueError("Plateau thresholds must be finite numbers.")
        if self.down_threshold > self.up_threshold:
            raise ValueError("The down threshold must be at or below the up threshold.")
        if self.threshold_method == "relative_range" and not (
            0 <= self.down_threshold <= self.up_threshold <= 1
        ):
            raise ValueError("Relative plateau thresholds must lie between 0 and 1.")


@dataclass(frozen=True, slots=True, kw_only=True)
class DetectorInputSettings:
    """Range anchors, amplitude floor and crossing convention for native samples."""

    range_percentiles: tuple[float, float] = (0.0, 100.0)
    minimum_range: float = 0.0
    interpolate_crossings: bool = True
    lowpass_cutoff_hz: float | None = None
    spectrum_guided: bool = False
    guide_multiplier: float = 4.0
    guide_nyquist_fraction: float = 0.8

    def __post_init__(self) -> None:
        """Check the range anchors, floor and crossing convention."""
        low, high = self.range_percentiles
        if not 0 <= low < high <= 100:
            raise ValueError(
                "Range percentiles must be increasing and lie between 0 and 100."
            )
        object.__setattr__(self, "range_percentiles", (low, high))
        if (
            isinstance(self.minimum_range, (str, bool))
            or not isfinite(self.minimum_range)
            or self.minimum_range < 0
        ):
            raise ValueError(
                "Minimum range must be a finite nonnegative number, such as 0."
            )
        if type(self.interpolate_crossings) is not bool:
            raise ValueError("Interpolate crossings must be boolean.")
        if type(self.spectrum_guided) is not bool:
            raise ValueError("Spectrum-guided smoothing must be boolean.")
        if self.spectrum_guided and self.lowpass_cutoff_hz is not None:
            raise ValueError(
                "Choose either a fixed cutoff or spectrum-guided smoothing."
            )
        if (
            not isfinite(self.guide_multiplier)
            or self.guide_multiplier <= 0
            or not 0 < self.guide_nyquist_fraction < 1
        ):
            raise ValueError(
                "Use a positive guide multiplier and a Nyquist fraction below one."
            )
        cutoff = self.lowpass_cutoff_hz
        if cutoff is not None and (
            isinstance(cutoff, (bool, str)) or not isfinite(cutoff) or cutoff <= 0
        ):
            raise ValueError(
                "The detector cutoff must be positive and finite in hertz."
            )


@dataclass(frozen=True, slots=True, kw_only=True)
class SupportSettings:
    """Choose which segments supply detector measurements."""

    policy: Literal["longest_segment", "all_segments"] = "longest_segment"

    def __post_init__(self) -> None:
        """Reject unknown policies when loading settings."""
        if self.policy not in {"longest_segment", "all_segments"}:
            raise ValueError("Choose longest_segment or all_segments for support.")


@dataclass(frozen=True, slots=True, kw_only=True)
class AnalysisSettings:
    """Settings for measurements on the selected segments of an observation."""

    baseline: Literal["none", "constant_subtract"] | BaselineSettings = "none"
    max_gap_intervals: float = 1.5
    bridge_max_s: float = 0.0
    step_tolerance_s: float = 1.2
    minimum_intervals: int = 2
    detector_input: DetectorInputSettings = field(default_factory=DetectorInputSettings)
    peak: PeakSettings = field(default_factory=PeakSettings)
    plateau: PlateauSettings = field(default_factory=PlateauSettings)
    support: SupportSettings = field(default_factory=SupportSettings)
    spectrum: SpectrumSettings = field(default_factory=SpectrumSettings)
    agreement: AgreementSettings = field(default_factory=AgreementSettings)

    def __post_init__(self) -> None:
        """Check the settings sections and the sampling and timing limits."""
        for name, section, expected in (
            ("spectrum", self.spectrum, SpectrumSettings),
            ("agreement", self.agreement, AgreementSettings),
            ("peak", self.peak, PeakSettings),
            ("plateau", self.plateau, PlateauSettings),
            ("detector_input", self.detector_input, DetectorInputSettings),
            ("support", self.support, SupportSettings),
        ):
            if not isinstance(section, expected):
                raise ValueError(f"Supply {expected.__name__} for {name}.")
        if not isinstance(self.baseline, BaselineSettings) and self.baseline not in (
            "none",
            "constant_subtract",
        ):
            raise ValueError("Supply baseline settings or a supported baseline name.")
        validate_sampling(self.max_gap_intervals, self.bridge_max_s)
        if (
            isinstance(self.step_tolerance_s, bool)
            or not isfinite(self.step_tolerance_s)
            or self.step_tolerance_s < 0
        ):
            raise ValueError("Sampling step tolerance must be finite and nonnegative.")
        if type(self.minimum_intervals) is not int or self.minimum_intervals < 1:
            raise ValueError("Minimum intervals must be a positive integer.")

    @property
    def resolved_baseline(self) -> BaselineSettings:
        """Resolve the two original recipe names without rewriting saved settings."""
        if isinstance(self.baseline, BaselineSettings):
            return self.baseline
        if self.baseline == "constant_subtract":
            return BaselineSettings(trend=PolynomialTrend(), correction="subtract")
        return BaselineSettings()
