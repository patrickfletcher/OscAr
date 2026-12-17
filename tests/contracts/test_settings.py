"""Check which filter settings the public constructor accepts."""

import tomllib
from dataclasses import replace
from pathlib import Path
from typing import cast

import numpy as np
import pytest

from oscarkit import analyze
from oscarkit.errors import SettingsError
from oscarkit.model import Observation
from oscarkit.settings import (
    SETTING_FIELDS,
    AnalysisSettings,
    AnchoredButterworthTrend,
    BaselineSettings,
    DetectorInputSettings,
    FrequencyBand,
    PlateauSettings,
    PolynomialTrend,
    ProjectSettings,
    SectionNote,
    SpectrumSettings,
    SupportSettings,
    check_settings,
    load_preset,
    load_settings,
    parse_settings,
    save_settings,
    settings_identity,
    settings_text,
)


def test_filter_rejects_an_invalid_recipe() -> None:
    with pytest.raises(ValueError, match="Nyquist"):
        AnchoredButterworthTrend(
            transition_hz=0.5, grid_interval_s=1, max_interpolation_gap_s=1
        )
    with pytest.raises(ValueError, match="finite"):
        AnchoredButterworthTrend(transition_hz=0.1, max_interpolation_gap_s=np.nan)
    with pytest.raises(ValueError, match="positive integer"):
        AnchoredButterworthTrend(transition_hz=0.1, max_interpolation_gap_s=1, order=0)


def test_plateau_threshold_domains() -> None:
    # Fractions of a range include the endpoints. Absolute levels can be negative.
    assert PlateauSettings(up_threshold=1, down_threshold=0).down_threshold == 0
    assert (
        PlateauSettings(
            threshold_method="absolute", up_threshold=-2, down_threshold=-2
        ).up_threshold
        == -2
    )
    with pytest.raises(ValueError, match="between 0 and 1"):
        PlateauSettings(down_threshold=-0.1)
    with pytest.raises(ValueError, match="at or below"):
        PlateauSettings(threshold_method="absolute", up_threshold=-2, down_threshold=-1)
    with pytest.raises(ValueError, match="finite"):
        PlateauSettings(up_threshold=np.nan)
    with pytest.raises(ValueError, match="PeakSettings for peak"):
        AnalysisSettings(peak=PlateauSettings())  # type: ignore[arg-type]


def test_two_readout_file_round_trip_and_identity(tmp_path: Path) -> None:
    # Each corrected value follows from a constant baseline of 4 signal units.
    base = AnalysisSettings(
        baseline=BaselineSettings(trend=PolynomialTrend(), correction="subtract"),
        support=SupportSettings(policy="all_segments"),
        max_gap_intervals=2,
        spectrum=SpectrumSettings(
            bands=(FrequencyBand(name="slow", low_hz=0.01, high_hz=0.1),)
        ),
    )
    fractional = replace(
        base, baseline=replace(base.resolved_baseline, correction="fractional")
    )
    file = replace(
        ProjectSettings.from_readouts({"ratio": base, "intensity.1": fractional}),
        notes=(
            SectionNote(section="sampling", text="One source clock."),
            SectionNote(
                readout="intensity.1",
                section="baseline",
                text="Express change as a fraction.",
            ),
        ),
    )
    path = tmp_path / "settings.toml"
    save_settings(path, file)
    saved = load_settings(path)
    assert saved == file
    obs = Observation.from_arrays([0, 1, 2], [2, 4, 6], cadence_s=1)
    np.testing.assert_array_equal(
        analyze(obs, saved.for_readout("ratio")).baseline.corrected, [-2, 0, 2]
    )
    np.testing.assert_array_equal(
        analyze(obs, saved.for_readout("intensity.1")).baseline.corrected,
        [-0.5, 0, 0.5],
    )
    assert settings_identity(base) != settings_identity(fractional)
    other = replace(file, notes=(), based_on="trial").for_readout("ratio")
    assert settings_identity(other) == settings_identity(
        replace(base, max_gap_intervals=2.0)
    )
    changed = file.with_readout("ratio", replace(base, bridge_max_s=3))
    assert changed.for_readout("intensity.1") == replace(fractional, bridge_max_s=3)
    assert "intensity.1" in path.read_text(encoding="utf8")


def test_preset_identity_and_legacy_normalization() -> None:
    # The shipped demo's version-one identity is a cross-platform file contract.
    demo = load_preset("demo").for_readout("ratio")
    assert (
        settings_identity(demo)
        == "s1:cb6b205bc3271a2be0d64a9a87e68b9f6ec742843f3f1dbd35616d41985c30b8"
    )
    legacy = parse_settings(
        'baseline = "constant_subtract"\n[peak]\nactive_level = 0.25'
    )
    canonical = parse_settings(settings_text(legacy)).for_readout("signal")
    assert canonical.resolved_baseline == BaselineSettings(
        trend=PolynomialTrend(), correction="subtract"
    )
    assert canonical.peak.span_level == 0.25
    assert settings_identity(canonical) == settings_identity(
        legacy.for_readout("signal")
    )
    with pytest.raises(SettingsError, match="schema_version"):
        parse_settings('schema = "oscarkit.settings"\nschema_version = 2')
    with pytest.raises(SettingsError, match=r"peak\.minimum_reversal"):
        parse_settings("[peak]\nminimum_reversal = true")
    with pytest.raises(SettingsError, match="unknown readout"):
        legacy.for_readout("missing")


def test_catalog_and_observation_warnings() -> None:
    # A 2 s sampling interval gives a Nyquist limit of 0.25 Hz.
    recipe = AnalysisSettings(
        detector_input=DetectorInputSettings(lowpass_cutoff_hz=0.25),
        spectrum=SpectrumSettings(
            bands=(FrequencyBand(name="wide", low_hz=0.1, high_hz=0.3),)
        ),
    )
    assert {s.split(":")[0] for s in check_settings(recipe, 2)} == {
        "detector_input.lowpass_cutoff_hz",
        "spectrum.bands.wide",
    }
    assert not check_settings(recipe, 1)
    capped = replace(recipe, spectrum=replace(recipe.spectrum, target_hz=(0.01, 0.1)))
    assert any("target limit" in warning for warning in check_settings(capped, 1))
    data = tomllib.loads(
        settings_text(ProjectSettings.from_readouts({"trace": recipe}))
    )
    for sections in (data["project"], data["readouts"]["trace"]):
        for section, values in sections.items():
            for field in values:
                info = SETTING_FIELDS[f"{section}.{field}"]
                assert all((info.label, info.unit, info.domain, info.help))


def test_native_number_and_legacy_readout_binding() -> None:
    # 1.75 is exactly representable both in file TOML and a NumPy scalar.
    recipe = AnalysisSettings(max_gap_intervals=cast(float, np.float32(1.75)))
    file = ProjectSettings.from_readouts({"a": recipe})
    assert settings_identity(
        parse_settings(settings_text(file)).for_readout("a")
    ) == settings_identity(recipe)
    with pytest.raises(SettingsError, match="max_gap_intervals"):
        AnalysisSettings(max_gap_intervals=True)
    legacy = parse_settings('baseline = "constant_subtract"', legacy_readout=("a", "b"))
    assert legacy.for_readout("a") == legacy.for_readout("b")
    with pytest.raises(SettingsError, match=r"sampling\.max_gap_intervals"):
        parse_settings("max_gap_intervals = 0.5")
    assert SETTING_FIELDS["baseline.note"].unit == "text"
