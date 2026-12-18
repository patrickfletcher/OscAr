"""Explicit settings for measurements available in the headless package."""

from __future__ import annotations

import hashlib
import json
import tomllib
from collections.abc import Mapping
from dataclasses import asdict, dataclass, field, replace
from importlib.resources import files
from math import isfinite
from numbers import Real
from pathlib import Path
from typing import Any, Literal

from oscarkit._settings_fields import SETTING_FIELDS, FieldInfo
from oscarkit.errors import SettingsError


def _real(value: object, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, Real) or not isfinite(value):
        raise SettingsError(f"{name}: expected a finite number.")
    return float(value)


def _numbers(owner: object, *names: str) -> None:
    for name in names:
        value = getattr(owner, name)
        if value is not None:
            object.__setattr__(owner, name, _real(value, name))


def _pair(values: tuple[float, float], name: str) -> tuple[float, float]:
    if len(values) != 2:
        raise SettingsError(f"{name}: expected two limits.")
    return _real(values[0], name), _real(values[1], name)


@dataclass(frozen=True, slots=True, kw_only=True)
class PolynomialFit:
    """Fit a constant, line or quadratic on retained native samples."""

    degree: int = 0
    method: Literal["polynomial"] = field(default="polynomial", init=False)

    def __post_init__(self) -> None:
        """Limit the degree to the fitted methods supported by the package."""
        if type(self.degree) is not int or self.degree not in (0, 1, 2):
            raise SettingsError("Polynomial degree must be 0, 1 or 2.")


@dataclass(frozen=True, slots=True, kw_only=True)
class AnchoredButterworthFit:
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
        _numbers(self, "transition_hz", "max_interpolation_gap_s", "grid_interval_s")
        for value in (self.transition_hz, self.max_interpolation_gap_s):
            if type(value) is bool or not isfinite(value) or value <= 0:
                raise SettingsError(
                    "Frequency and interpolation gap must be positive and finite."
                )
        if self.grid_interval_s is not None:
            if (
                type(self.grid_interval_s) is bool
                or not isfinite(self.grid_interval_s)
                or self.grid_interval_s <= 0
            ):
                raise SettingsError("Grid interval must be positive and finite.")
            if self.transition_hz >= 0.5 / self.grid_interval_s:
                raise SettingsError("Transition frequency must be below grid Nyquist.")
        if type(self.order) is not int or self.order < 1:
            raise SettingsError("Filter order must be a positive integer.")
        if (
            type(self.anchor_degree) is not int
            or self.anchor_degree != 2
            or self.edge != "gustafsson"
        ):
            raise SettingsError(
                "The anchored filter uses a quadratic and Gustafsson edges."
            )


@dataclass(frozen=True, slots=True, kw_only=True)
class BaselineSettings:
    """Specify the baseline fit independently of the reported signal units."""

    fit: PolynomialFit | AnchoredButterworthFit | None = None
    correction: Literal["none", "subtract", "fractional"] = "none"
    split: Literal["never", "at_breaks", "when_excluded"] = "never"

    def __post_init__(self) -> None:
        """Require a baseline fit for either correction."""
        if self.fit is not None and not isinstance(
            self.fit, (PolynomialFit, AnchoredButterworthFit)
        ):
            raise SettingsError("Choose a supported baseline fit.")
        if self.correction not in ("none", "subtract", "fractional"):
            raise SettingsError("Choose none, subtract or fractional for correction.")
        if self.fit is None and self.correction != "none":
            raise SettingsError("A baseline correction needs a baseline fit.")
        if self.split not in ("never", "at_breaks", "when_excluded"):
            raise SettingsError(
                "Choose never, at_breaks or when_excluded for baseline fits."
            )


def validate_sampling(max_gap_intervals: float, bridge_max_s: float) -> None:
    """Check the shared limits for original acquisition gaps and marked exclusions."""
    if not isfinite(max_gap_intervals) or max_gap_intervals < 1:
        raise SettingsError(
            "sampling.max_gap_intervals: supply at least one finite interval."
        )
    if not isfinite(bridge_max_s) or bridge_max_s < 0:
        raise SettingsError("sampling.bridge_max_s: supply a finite nonnegative width.")


@dataclass(frozen=True, slots=True, kw_only=True)
class FrequencyBand:
    """A named, positive frequency interval in hertz."""

    name: str
    low_hz: float
    high_hz: float

    def __post_init__(self) -> None:
        """Validate the name and frequency range."""
        _numbers(self, "low_hz", "high_hz")
        if not self.name or not self.name.isidentifier():
            raise SettingsError("Give each frequency band an identifier.")
        _frequency_bounds(self.low_hz, self.high_hz)


def _frequency_bounds(low: float, high: float) -> None:
    if not 0 < low < high or not isfinite(high):
        raise SettingsError(
            "Band edges must be increasing, positive and finite in hertz."
        )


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
        if not self.primary_band.isidentifier():
            raise SettingsError("primary_band: name the band with an identifier.")
        _numbers(
            self,
            "minimum_cycles",
            "limited_cycles",
            "strong_cycles",
            "minimum_samples_per_cycle",
        )
        if self.target_hz is not None:
            object.__setattr__(self, "target_hz", _pair(self.target_hz, "target_hz"))
        if self.detrend not in ("none", "constant", "linear"):
            raise SettingsError(
                "Choose none, constant or linear for spectral detrending."
            )
        if self.target_hz is not None:
            _frequency_bounds(*self.target_hz)
            object.__setattr__(self, "target_hz", tuple(self.target_hz))
        bands = tuple(self.bands)
        if not all(isinstance(b, FrequencyBand) for b in bands):
            raise SettingsError("Supply FrequencyBand objects for spectral bands.")
        if len({b.name for b in bands}) != len(bands):
            raise SettingsError("Each named frequency band needs a unique name.")
        object.__setattr__(self, "bands", bands)
        if (
            not 0 < self.minimum_cycles <= self.limited_cycles <= self.strong_cycles
            or not isfinite(self.strong_cycles)
        ):
            raise SettingsError(
                "Spectral support tiers need increasing positive, finite cycle counts."
            )
        if (
            not isfinite(self.minimum_samples_per_cycle)
            or self.minimum_samples_per_cycle < 2
        ):
            raise SettingsError(
                "Supply at least two samples per cycle for the spectral search."
            )


@dataclass(frozen=True, slots=True, kw_only=True)
class AgreementSettings:
    """Harmonics and resolution-cell tolerance for comparing frequencies."""

    half_cells: float = 0.5
    harmonics: tuple[int, ...] = (1, 2, 3)

    def __post_init__(self) -> None:
        """Validate the harmonic search and tolerance."""
        _numbers(self, "half_cells")
        harmonics = tuple(self.harmonics)
        if (
            not harmonics
            or any(type(h) is not int or h < 1 for h in harmonics)
            or tuple(sorted(set(harmonics))) != harmonics
        ):
            raise SettingsError(
                "Supply increasing, distinct positive integer harmonics."
            )
        object.__setattr__(self, "harmonics", harmonics)
        if not isfinite(self.half_cells) or self.half_cells <= 0:
            raise SettingsError(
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
        _numbers(self, "reversal_fraction", "minimum_reversal", "span_level")
        if not (0 < self.reversal_fraction < 1 and 0 < self.span_level < 1):
            raise SettingsError(
                "Reversal fraction and span level must lie strictly between 0 and 1."
            )
        if not isfinite(self.minimum_reversal) or self.minimum_reversal < 0:
            raise SettingsError("Minimum reversal must be finite and nonnegative.")


@dataclass(frozen=True, slots=True, kw_only=True)
class PlateauSettings:
    """Up and down thresholds in fractions of the range or detector signal units."""

    threshold_method: Literal["relative_range", "absolute"] = "relative_range"
    up_threshold: float = 0.5
    down_threshold: float = 0.4

    def __post_init__(self) -> None:
        """Require ordered, finite thresholds and fractions in the unit interval."""
        _numbers(self, "up_threshold", "down_threshold")
        if self.threshold_method not in ("relative_range", "absolute"):
            raise SettingsError(
                "Choose relative_range or absolute for plateau thresholds."
            )
        if any(
            isinstance(v, bool) or not isfinite(v)
            for v in (self.up_threshold, self.down_threshold)
        ):
            raise SettingsError("Plateau thresholds must be finite numbers.")
        if self.down_threshold > self.up_threshold:
            raise SettingsError(
                "The down threshold must be at or below the up threshold."
            )
        if self.threshold_method == "relative_range" and not (
            0 <= self.down_threshold <= self.up_threshold <= 1
        ):
            raise SettingsError("Relative plateau thresholds must lie between 0 and 1.")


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
        _numbers(
            self,
            "minimum_range",
            "guide_multiplier",
            "guide_nyquist_fraction",
            "lowpass_cutoff_hz",
        )
        object.__setattr__(
            self,
            "range_percentiles",
            _pair(self.range_percentiles, "range_percentiles"),
        )
        low, high = self.range_percentiles
        if not 0 <= low < high <= 100:
            raise SettingsError(
                "Range percentiles must be increasing and lie between 0 and 100."
            )
        object.__setattr__(self, "range_percentiles", (low, high))
        if (
            isinstance(self.minimum_range, (str, bool))
            or not isfinite(self.minimum_range)
            or self.minimum_range < 0
        ):
            raise SettingsError(
                "Minimum range must be a finite nonnegative number, such as 0."
            )
        if type(self.interpolate_crossings) is not bool:
            raise SettingsError("Interpolate crossings must be boolean.")
        if type(self.spectrum_guided) is not bool:
            raise SettingsError("Spectrum-guided smoothing must be boolean.")
        if self.spectrum_guided and self.lowpass_cutoff_hz is not None:
            raise SettingsError(
                "Choose either a fixed cutoff or spectrum-guided smoothing."
            )
        if (
            not isfinite(self.guide_multiplier)
            or self.guide_multiplier <= 0
            or not 0 < self.guide_nyquist_fraction < 1
        ):
            raise SettingsError(
                "Use a positive guide multiplier and a Nyquist fraction below one."
            )
        cutoff = self.lowpass_cutoff_hz
        if cutoff is not None and (
            isinstance(cutoff, (bool, str)) or not isfinite(cutoff) or cutoff <= 0
        ):
            raise SettingsError(
                "The detector cutoff must be positive and finite in hertz."
            )


@dataclass(frozen=True, slots=True, kw_only=True)
class SupportSettings:
    """Choose which segments supply detector measurements, and qualify timing."""

    policy: Literal["longest_segment", "all_segments"] = "longest_segment"
    minimum_intervals: int = 2

    def __post_init__(self) -> None:
        """Reject unknown policies and counts when loading settings."""
        if self.policy not in {"longest_segment", "all_segments"}:
            raise SettingsError("Choose longest_segment or all_segments for support.")
        if type(self.minimum_intervals) is not int or self.minimum_intervals < 1:
            raise SettingsError("support.minimum_intervals: use a positive integer.")


@dataclass(frozen=True, slots=True, kw_only=True)
class SamplingSettings:
    """Project-wide gap, bridge and clock diagnostic thresholds."""

    max_gap_intervals: float = 1.5
    bridge_max_s: float = 0.0
    step_tolerance_s: float = 1.2

    def __post_init__(self) -> None:
        """Check the gap and bridge limits and the clock tolerance."""
        _numbers(self, "max_gap_intervals", "bridge_max_s", "step_tolerance_s")
        validate_sampling(self.max_gap_intervals, self.bridge_max_s)
        if not isfinite(self.step_tolerance_s) or self.step_tolerance_s < 0:
            raise SettingsError(
                "sampling.step_tolerance_s: use a finite nonnegative tolerance."
            )


@dataclass(frozen=True, slots=True, kw_only=True)
class ReadoutSettings:
    """Resolved settings for one readout: shared project and readout sections."""

    baseline: BaselineSettings = field(default_factory=BaselineSettings)
    sampling: SamplingSettings = field(default_factory=SamplingSettings)
    support: SupportSettings = field(default_factory=SupportSettings)
    detector_input: DetectorInputSettings = field(default_factory=DetectorInputSettings)
    peak: PeakSettings = field(default_factory=PeakSettings)
    plateau: PlateauSettings = field(default_factory=PlateauSettings)
    spectrum: SpectrumSettings = field(default_factory=SpectrumSettings)
    agreement: AgreementSettings = field(default_factory=AgreementSettings)

    section_notes: tuple[SectionNote, ...] = field(
        default=(), compare=False, repr=False
    )
    based_on: str | None = field(default=None, compare=False, repr=False)

    def __post_init__(self) -> None:
        """Require one settings object of the right type for each section."""
        for name, section, expected in (
            ("baseline", self.baseline, BaselineSettings),
            ("sampling", self.sampling, SamplingSettings),
            ("support", self.support, SupportSettings),
            ("detector_input", self.detector_input, DetectorInputSettings),
            ("peak", self.peak, PeakSettings),
            ("plateau", self.plateau, PlateauSettings),
            ("spectrum", self.spectrum, SpectrumSettings),
            ("agreement", self.agreement, AgreementSettings),
        ):
            if not isinstance(section, expected):
                raise SettingsError(f"Supply {expected.__name__} for {name}.")


def require_readout(settings: object) -> None:
    """Refuse project settings where one readout's settings are needed."""
    if isinstance(settings, ProjectSettings):
        raise SettingsError(
            "readouts: pass settings.for_readout(key), the settings of one readout."
        )


_SHARED = ("sampling", "support", "spectrum", "agreement")
_LOCAL = ("baseline", "detector_input", "peak", "plateau")
_INTEGER = {
    "degree",
    "order",
    "anchor_degree",
    "minimum_intervals",
    "harmonics",
}


@dataclass(frozen=True, slots=True, kw_only=True)
class ReadoutConfig:
    """The four processing sections specific to one declared readout."""

    key: str
    baseline: BaselineSettings = field(default_factory=BaselineSettings)
    detector_input: DetectorInputSettings = field(default_factory=DetectorInputSettings)
    peak: PeakSettings = field(default_factory=PeakSettings)
    plateau: PlateauSettings = field(default_factory=PlateauSettings)


@dataclass(frozen=True, slots=True, kw_only=True)
class SectionNote:
    """A reason attached to one shared or readout settings section."""

    section: str
    text: str
    readout: str | None = None


@dataclass(frozen=True, slots=True, kw_only=True)
class ProjectSettings:
    """Shared settings and independent processing choices for each readout."""

    readouts: tuple[ReadoutConfig, ...]
    sampling: SamplingSettings = field(default_factory=SamplingSettings)
    support: SupportSettings = field(default_factory=SupportSettings)
    spectrum: SpectrumSettings = field(default_factory=SpectrumSettings)
    agreement: AgreementSettings = field(default_factory=AgreementSettings)
    notes: tuple[SectionNote, ...] = ()
    based_on: str | None = None

    def __post_init__(self) -> None:
        """Check declarations, note scopes and every readout's resolved settings."""
        keys = {r.key for r in self.readouts}
        if (
            not keys
            or len(keys) != len(self.readouts)
            or any(not k.strip() for k in keys)
        ):
            raise SettingsError(
                "readouts: declare a distinct, nonempty key for each readout."
            )
        scopes = {(n.readout, n.section) for n in self.notes}
        if len(scopes) != len(self.notes) or any(
            (
                n.section not in _SHARED
                if n.readout is None
                else n.readout not in keys or n.section not in _LOCAL
            )
            or not isinstance(n.text, str)
            for n in self.notes
        ):
            raise SettingsError("note: name a unique declared settings section.")
        object.__setattr__(
            self,
            "notes",
            tuple(sorted(self.notes, key=lambda n: (n.readout or "", n.section))),
        )
        if self.based_on is not None and not isinstance(self.based_on, str):
            raise SettingsError("based_on: expected a preset name.")
        for key in keys:
            self.for_readout(key)

    def for_readout(self, key: str) -> ReadoutSettings:
        """Resolve a declared readout with the project's shared settings."""
        for local in self.readouts:
            if local.key == key:
                return ReadoutSettings(
                    baseline=local.baseline,
                    detector_input=local.detector_input,
                    peak=local.peak,
                    plateau=local.plateau,
                    sampling=self.sampling,
                    support=self.support,
                    spectrum=self.spectrum,
                    agreement=self.agreement,
                    section_notes=tuple(
                        n for n in self.notes if n.readout in (None, key)
                    ),
                    based_on=self.based_on,
                )
        raise SettingsError(f"readouts: unknown readout {key!r}.")

    @classmethod
    def from_readouts(cls, settings: Mapping[str, ReadoutSettings]) -> ProjectSettings:
        """Collect each readout's settings, requiring the project sections to agree."""
        if not settings:
            raise SettingsError("readouts: supply settings for at least one readout.")
        first = next(iter(settings.values()))
        shared = _project_parts(first)
        if any(_project_parts(value) != shared for value in settings.values()):
            raise SettingsError(
                "project: shared sections must agree for every readout."
            )
        notes: dict[tuple[str | None, str], SectionNote] = {}
        for key, readout in settings.items():
            for note in readout.section_notes:
                scoped = replace(
                    note, readout=key if note.readout is not None else None
                )
                prior = notes.setdefault((scoped.readout, scoped.section), scoped)
                if prior != scoped:
                    raise SettingsError(
                        "Shared section notes must agree across readouts."
                    )
        return cls(
            readouts=tuple(_local(k, v) for k, v in settings.items()),
            notes=tuple(notes.values()),
            based_on=first.based_on
            if all(r.based_on == first.based_on for r in settings.values())
            else None,
            **shared,
        )

    def with_readout(self, key: str, value: ReadoutSettings) -> ProjectSettings:
        """Apply one readout's settings, notes and preset name.

        Shared sections and their notes change for the whole project, local
        sections and notes for this readout only.
        """
        self.for_readout(key)
        kept = tuple(n for n in self.notes if n.readout not in (None, key))
        notes = tuple(
            replace(n, readout=None if n.readout is None else key)
            for n in value.section_notes
        )
        return replace(
            self,
            **_project_parts(value),
            readouts=tuple(
                _local(key, value) if r.key == key else r for r in self.readouts
            ),
            notes=kept + notes,
            based_on=value.based_on,
        )


def _project_parts(value: ReadoutSettings) -> dict[str, Any]:
    return {
        "sampling": value.sampling,
        "support": value.support,
        "spectrum": value.spectrum,
        "agreement": value.agreement,
    }


def _local(key: str, value: ReadoutSettings) -> ReadoutConfig:
    return ReadoutConfig(
        key=key,
        baseline=value.baseline,
        detector_input=value.detector_input,
        peak=value.peak,
        plateau=value.plateau,
    )


def _sections(settings: ReadoutSettings) -> dict[str, dict[str, Any]]:
    det = asdict(settings.detector_input)
    guided = det.pop("spectrum_guided")
    det["smoothing"] = (
        "spectrum_guided"
        if guided
        else ("fixed" if det["lowpass_cutoff_hz"] is not None else "off")
    )
    return {
        "sampling": asdict(settings.sampling),
        "support": asdict(settings.support),
        "spectrum": {"estimator": "hann", **asdict(settings.spectrum)},
        "agreement": asdict(settings.agreement),
        "baseline": asdict(settings.baseline),
        "detector_input": det,
        "peak": asdict(settings.peak),
        "plateau": asdict(settings.plateau),
    }


def _canonical(value: Any, name: str = "") -> Any:
    if isinstance(value, dict):
        return {k: _canonical(v, k) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_canonical(v, name) for v in value]
    if type(value) in (float, int) and name not in _INTEGER:
        return float(value).hex()
    return value


def settings_identity(settings: ReadoutSettings) -> str:
    """Hash the canonical settings of one readout."""
    require_readout(settings)
    data = json.dumps(
        _canonical(_sections(settings)),
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=False,
    )
    return "s1:" + hashlib.sha256(data.encode("utf-8")).hexdigest()


def _toml(value: Any) -> str:
    if isinstance(value, dict):
        return (
            "{ "
            + ", ".join(
                f"{_toml(k)} = {_toml(v)}" for k, v in value.items() if v is not None
            )
            + " }"
        )
    if isinstance(value, (list, tuple)):
        return "[" + ", ".join(map(_toml, value)) + "]"
    return json.dumps(value, ensure_ascii=False, allow_nan=False).replace(
        "\x7f", "\\u007f"
    )


def settings_text(settings: ProjectSettings) -> str:
    """Write the TOML sections, including section notes and preset provenance."""
    lines = []
    if settings.based_on is not None:
        lines.append("based_on = " + _toml(settings.based_on))
    notes = {(n.readout, n.section): n.text for n in settings.notes}
    for i, readout in enumerate(settings.readouts):
        for name, fields in _sections(settings.for_readout(readout.key)).items():
            shared = name in _SHARED
            if shared and i:
                continue
            prefix = "project" if shared else "readouts." + _toml(readout.key)
            lines.extend(("", f"[{prefix}.{name}]"))
            for key, value in fields.items():
                if value is not None:
                    lines.append(f"{key} = {_toml(value)}")
            note = notes.get((None if shared else readout.key, name))
            if note is not None:
                lines.append("note = " + _toml(note))
    return "\n".join(lines).lstrip("\n") + "\n"


def save_settings(settings: ProjectSettings, path: Path | str) -> None:
    """Write shared and per-readout settings to a UTF-8 TOML file."""
    Path(path).write_text(settings_text(settings), encoding="utf-8", newline="\n")


def _table(value: object, name: str) -> dict[str, Any]:
    if not isinstance(value, dict):
        raise SettingsError(f"{name}: expected a table.")
    return dict(value)


def _known(fields: dict[str, Any], names: tuple[str, ...], path: str) -> None:
    for key in fields.keys() - set(names):
        raise SettingsError(f"{path}.{key}: unknown settings field.")


def _check_file_fields(values: dict[str, Any], path: str) -> None:
    """Check catalog types before validating relationships between fields."""
    for key, value in values.items():
        field_path = f"{path}.{key}"
        if field_path == "baseline.fit":
            if value is not None:
                _check_file_fields(_table(value, field_path), field_path)
            continue
        info = SETTING_FIELDS.get(field_path)
        if info is None:
            raise SettingsError(f"{field_path}: unknown settings field.")
        if field_path == "spectrum.bands":
            valid = isinstance(value, (list, tuple))
            if valid:
                for band in value:
                    _check_file_fields(_table(band, field_path), field_path)
        elif key in ("target_hz", "range_percentiles"):
            valid = (
                isinstance(value, (list, tuple))
                and len(value) == 2
                and all(type(v) in (int, float) and isfinite(v) for v in value)
            )
        elif key == "harmonics":
            valid = isinstance(value, (list, tuple)) and all(
                type(v) is int for v in value
            )
        elif key in _INTEGER:
            valid = type(value) is int
        elif key == "interpolate_crossings":
            valid = type(value) is bool
        elif key in (
            "method",
            "edge",
            "estimator",
            "detrend",
            "primary_band",
            "name",
            "smoothing",
            "correction",
            "split",
            "policy",
            "threshold_method",
        ):
            valid = isinstance(value, str) and bool(value)
        else:
            valid = type(value) in (int, float) and isfinite(value)
        if not valid:
            raise SettingsError(f"{field_path} ({info.label}): expected {info.domain}.")


def _read_section(name: str, data: dict[str, Any]) -> Any:
    try:
        if name == "sampling":
            return SamplingSettings(**data)
        if name == "support":
            return SupportSettings(**data)
        if name == "spectrum":
            if data.pop("estimator", "hann") != "hann":
                raise SettingsError("estimator: choose hann.")
            bands = tuple(FrequencyBand(**b) for b in data.pop("bands", ()))
            return SpectrumSettings(bands=bands, **data)
        if name == "agreement":
            return AgreementSettings(**data)
        if name == "baseline":
            fit = data.pop("fit", None)
            if fit is not None:
                fields = _table(fit, "fit")
                method = fields.pop("method", None)
                if method == "polynomial":
                    fit = PolynomialFit(**fields)
                elif method == "anchored_butterworth":
                    fit = AnchoredButterworthFit(**fields)
                else:
                    raise SettingsError(
                        "fit.method: choose polynomial or anchored_butterworth."
                    )
            return BaselineSettings(fit=fit, **data)
        if name == "detector_input":
            mode = data.pop("smoothing", None)
            if mode is not None:
                if mode not in ("off", "fixed", "spectrum_guided") or (
                    mode == "fixed"
                ) != (data.get("lowpass_cutoff_hz") is not None):
                    raise SettingsError(
                        "smoothing: only fixed smoothing takes a cutoff."
                    )
                data["spectrum_guided"] = mode == "spectrum_guided"
            return DetectorInputSettings(**data)
        if name == "peak":
            return PeakSettings(**data)
        return PlateauSettings(**data)
    except (TypeError, ValueError) as exc:
        if str(exc).startswith(f"{name}."):
            raise SettingsError(str(exc)) from exc
        fields_text = ", ".join(f"{name}.{key}" for key in data) or name
        raise SettingsError(f"{fields_text}: {exc}") from exc


def _parse_sections(
    project: dict[str, Any], readouts: dict[str, Any], based_on: str | None
) -> ProjectSettings:
    notes: list[SectionNote] = []

    def sections(
        table: dict[str, Any], names: tuple[str, ...], key: str | None
    ) -> dict[str, Any]:
        _known(table, names, "project" if key is None else f"readouts.{key}")
        result: dict[str, Any] = {}
        for name in names:
            values = _table(table.get(name, {}), name)
            if "note" in values:
                notes.append(
                    SectionNote(section=name, readout=key, text=values.pop("note"))
                )
            prefix = "project" if key is None else f"readouts.{key}"
            try:
                _check_file_fields(values, name)
            except SettingsError as exc:
                raise SettingsError(f"{prefix}.{exc}") from exc
            try:
                result[name] = _read_section(name, values)
            except SettingsError as exc:
                raise SettingsError(f"{prefix}.{exc}") from exc
        return result

    shared = sections(project, _SHARED, None)
    configs = tuple(
        ReadoutConfig(key=k, **sections(_table(v, k), _LOCAL, k))
        for k, v in readouts.items()
    )
    return ProjectSettings(
        **shared, readouts=configs, notes=tuple(notes), based_on=based_on
    )


def parse_settings(text: str) -> ProjectSettings:
    """Read a settings document."""
    try:
        data = tomllib.loads(text)
        _known(data, ("project", "readouts", "based_on"), "settings")
        if "based_on" in data and not isinstance(data["based_on"], str):
            raise SettingsError("based_on: expected a preset name.")
        return _parse_sections(
            _table(data.get("project", {}), "project"),
            _table(data.get("readouts", {}), "readouts"),
            data.get("based_on"),
        )
    except (ValueError, TypeError) as exc:
        raise SettingsError(str(exc)) from exc


def load_settings(path: Path | str) -> ProjectSettings:
    """Load project and readout sections from a settings file."""
    return parse_settings(Path(path).read_text(encoding="utf-8-sig"))


def load_preset(name: str) -> ProjectSettings:
    """Load a named settings file shipped with OscarKit."""
    if name != "demo":
        raise SettingsError(f"preset: unknown preset {name!r}.")
    return parse_settings(
        files("oscarkit")
        .joinpath("example", "settings.toml")
        .read_text(encoding="utf-8")
    )


def check_settings(
    settings: ReadoutSettings, sampling_interval_s: float
) -> tuple[str, ...]:
    """List frequency limits for a known sampling interval in seconds."""
    if not isfinite(sampling_interval_s) or sampling_interval_s <= 0:
        raise SettingsError("sampling_interval_s: supply a positive, finite interval.")
    nyquist = 0.5 / sampling_interval_s
    checks = [
        (f"spectrum.bands.{b.name}", b.high_hz, False) for b in settings.spectrum.bands
    ]
    if settings.spectrum.target_hz is not None:
        checks.append(("spectrum.target_hz", settings.spectrum.target_hz[1], False))
    cutoff = settings.detector_input.lowpass_cutoff_hz
    if cutoff is not None:
        checks.append(("detector_input.lowpass_cutoff_hz", cutoff, True))
    fit = settings.baseline.fit
    if isinstance(fit, AnchoredButterworthFit) and fit.grid_interval_s is None:
        checks.append(("baseline.fit.transition_hz", fit.transition_hz, True))
    target = settings.spectrum.target_hz
    capped = tuple(
        f"spectrum.bands.{band.name}: exceeds the target limit of {target[1]:g} Hz."
        for band in settings.spectrum.bands
        if target is not None
        and target[1] < nyquist
        and target[1] < band.high_hz <= nyquist
    )
    return capped + tuple(
        f"{name}: reaches or exceeds the sampling limit of {nyquist:g} Hz."
        for name, value, strict in checks
        if value > nyquist or (strict and value == nyquist)
    )


__all__ = [
    "SETTING_FIELDS",
    "AgreementSettings",
    "AnchoredButterworthFit",
    "BaselineSettings",
    "DetectorInputSettings",
    "FieldInfo",
    "FrequencyBand",
    "PeakSettings",
    "PlateauSettings",
    "PolynomialFit",
    "ProjectSettings",
    "ReadoutConfig",
    "ReadoutSettings",
    "SamplingSettings",
    "SectionNote",
    "SpectrumSettings",
    "SupportSettings",
    "check_settings",
    "load_preset",
    "load_settings",
    "parse_settings",
    "save_settings",
    "settings_identity",
    "settings_text",
]
