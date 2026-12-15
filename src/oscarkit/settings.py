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
class PeakSettings:
    """Reversal threshold and the level used for a pulse's active span."""

    reversal_fraction: float = 0.35
    minimum_reversal: float = 0.0
    active_level: float = 0.5

    def __post_init__(self) -> None:
        """Check the limits of the reversal rule and active level."""
        if not (0 < self.reversal_fraction < 1 and 0 < self.active_level < 1):
            raise ValueError(
                "Reversal fraction and active level must lie strictly between 0 and 1."
            )
        if not isfinite(self.minimum_reversal) or self.minimum_reversal < 0:
            raise ValueError("Minimum reversal must be finite and nonnegative.")


@dataclass(frozen=True, slots=True, kw_only=True)
class DetectorInputSettings:
    """Range anchors, amplitude floor and crossing convention for native samples."""

    range_percentiles: tuple[float, float] = (0.0, 100.0)
    minimum_range: float = 0.0
    interpolate_crossings: bool = True
    lowpass_cutoff_hz: float | None = None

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
        cutoff = self.lowpass_cutoff_hz
        if cutoff is not None and (
            isinstance(cutoff, (bool, str)) or not isfinite(cutoff) or cutoff <= 0
        ):
            raise ValueError(
                "The detector cutoff must be positive and finite in hertz."
            )


@dataclass(frozen=True, slots=True, kw_only=True)
class SupportSettings:
    """Choose which uninterrupted stretches supply peak measurements."""

    policy: Literal["longest_segment", "all_segments"] = "longest_segment"

    def __post_init__(self) -> None:
        """Reject unknown policies when loading settings."""
        if self.policy not in {"longest_segment", "all_segments"}:
            raise ValueError("Choose longest_segment or all_segments for support.")


@dataclass(frozen=True, slots=True, kw_only=True)
class AnalysisSettings:
    """Settings for native peak measurements on the selected observed stretches."""

    baseline: Literal["none", "constant_subtract"] | BaselineSettings = "none"
    max_gap_intervals: float = 1.5
    bridge_max_s: float = 0.0
    minimum_intervals: int = 2
    detector_input: DetectorInputSettings = field(default_factory=DetectorInputSettings)
    peak: PeakSettings = field(default_factory=PeakSettings)
    support: SupportSettings = field(default_factory=SupportSettings)

    def __post_init__(self) -> None:
        """Check the baseline and support settings."""
        if not isinstance(self.baseline, BaselineSettings) and self.baseline not in (
            "none",
            "constant_subtract",
        ):
            raise ValueError("Supply baseline settings or a supported baseline name.")
        validate_sampling(self.max_gap_intervals, self.bridge_max_s)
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
