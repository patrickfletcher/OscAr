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
    AnchoredButterworthFit,
    BaselineSettings,
    DetectorInputSettings,
    FrequencyBand,
    PlateauSettings,
    PolynomialFit,
    ProjectSettings,
    ReadoutSettings,
    SamplingSettings,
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


def test_filter_rejects_invalid_settings() -> None:
    with pytest.raises(ValueError, match="Nyquist"):
        AnchoredButterworthFit(
            transition_hz=0.5, grid_interval_s=1, max_interpolation_gap_s=1
        )
    with pytest.raises(ValueError, match="finite"):
        AnchoredButterworthFit(transition_hz=0.1, max_interpolation_gap_s=np.nan)
    with pytest.raises(ValueError, match="positive integer"):
        AnchoredButterworthFit(transition_hz=0.1, max_interpolation_gap_s=1, order=0)


def test_primary_band_needs_an_identifier() -> None:
    # A file written with an empty name would not open again.
    with pytest.raises(SettingsError, match="primary_band"):
        SpectrumSettings(primary_band="")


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
        ReadoutSettings(peak=PlateauSettings())  # type: ignore[arg-type]


def test_two_readout_file_round_trip_and_identity(tmp_path: Path) -> None:
    # Each corrected value follows from a constant baseline of 4 signal units.
    base = ReadoutSettings(
        baseline=BaselineSettings(fit=PolynomialFit(), correction="subtract"),
        support=SupportSettings(policy="all_segments"),
        sampling=SamplingSettings(max_gap_intervals=2),
        spectrum=SpectrumSettings(
            bands=(FrequencyBand(name="slow", low_hz=0.01, high_hz=0.1),)
        ),
    )
    fractional = replace(base, baseline=replace(base.baseline, correction="fractional"))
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
    save_settings(file, path)
    saved = load_settings(path)
    assert saved == file
    obs = Observation.from_arrays([0, 1, 2], [2, 4, 6], sampling_interval_s=1)
    np.testing.assert_array_equal(
        analyze(obs, saved.for_readout("ratio")).baseline.corrected, [-2, 0, 2]
    )
    np.testing.assert_array_equal(
        analyze(obs, saved.for_readout("intensity.1")).baseline.corrected,
        [-0.5, 0, 0.5],
    )
    # Project settings resolve to the observation's readout.
    keyed = replace(obs, key=replace(obs.key, readout="ratio"))
    assert analyze(keyed, saved) == analyze(keyed, saved.for_readout("ratio"))
    with pytest.raises(SettingsError, match="unknown readout"):
        analyze(obs, saved)
    assert settings_identity(base) != settings_identity(fractional)
    other = replace(file, notes=(), based_on="trial").for_readout("ratio")
    assert settings_identity(other) == settings_identity(
        replace(base, sampling=SamplingSettings(max_gap_intervals=2.0))
    )
    wider = SamplingSettings(max_gap_intervals=2, bridge_max_s=3)
    changed = file.with_readout("ratio", replace(base, sampling=wider))
    assert changed.for_readout("intensity.1") == replace(fractional, sampling=wider)
    assert "intensity.1" in path.read_text(encoding="utf8")


def test_preset_identity_and_file_errors() -> None:
    # The shipped demo's identity is a cross-platform file contract.
    demo = load_preset("demo")
    assert (
        settings_identity(demo.for_readout("ratio"))
        == "s1:918ee8f0fd09bd164f0adb5cdcfdbc416cf3a14a4169428c0a48994e0c789240"
    )
    for text, match in (
        ("schema_version = 2\n[project.sampling]\nbridge_max_s = 0", "schema_version"),
        ('[readouts.a.baseline]\ntrend = { method = "polynomial" }', "baseline.trend"),
        ("[readouts.a.peak]\nminimum_reversal = true", "a.peak.minimum_reversal"),
        (
            "[project.sampling]\nmax_gap_intervals = 0.5",
            "^project.sampling.max_gap_intervals: supply",
        ),
    ):
        with pytest.raises(SettingsError, match=match.replace(".", r"\.")):
            parse_settings(text)
    with pytest.raises(SettingsError, match="unknown readout"):
        demo.for_readout("missing")
    with pytest.raises(SettingsError, match="for_readout"):
        settings_identity(demo)  # type: ignore[arg-type]


def test_catalog_and_observation_warnings() -> None:
    # A 2 s sampling interval gives a Nyquist limit of 0.25 Hz.
    resolved = ReadoutSettings(
        detector_input=DetectorInputSettings(lowpass_cutoff_hz=0.25),
        spectrum=SpectrumSettings(
            bands=(FrequencyBand(name="wide", low_hz=0.1, high_hz=0.3),)
        ),
    )
    assert {s.split(":")[0] for s in check_settings(resolved, 2)} == {
        "detector_input.lowpass_cutoff_hz",
        "spectrum.bands.wide",
    }
    assert not check_settings(resolved, 1)
    capped = replace(
        resolved, spectrum=replace(resolved.spectrum, target_hz=(0.01, 0.1))
    )
    assert any("target limit" in warning for warning in check_settings(capped, 1))
    data = tomllib.loads(
        settings_text(ProjectSettings.from_readouts({"trace": resolved}))
    )
    for sections in (data["project"], data["readouts"]["trace"]):
        for section, values in sections.items():
            for field in values:
                info = SETTING_FIELDS[f"{section}.{field}"]
                assert all((info.label, info.unit, info.domain, info.help))


def test_native_numbers_keep_the_identity() -> None:
    # 1.75 is exactly representable both in file TOML and a NumPy scalar.
    native = SamplingSettings(max_gap_intervals=cast(float, np.float32(1.75)))
    resolved = ReadoutSettings(sampling=native)
    file = ProjectSettings.from_readouts({"a": resolved})
    assert settings_identity(
        parse_settings(settings_text(file)).for_readout("a")
    ) == settings_identity(resolved)
    with pytest.raises(SettingsError, match="max_gap_intervals"):
        SamplingSettings(max_gap_intervals=True)
    assert SETTING_FIELDS["baseline.note"].unit == "text"
