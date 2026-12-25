"""Check saved result rows against known designs and the serialized export."""

import csv
from dataclasses import replace
from pathlib import Path

import pytest
from tests.desktop.traces import create_feature_project, create_segment_project

from oscarkit import Draft, ExcludedTimeSpan, Project, Recording, Status
from oscarkit.desktop.feature_pairs import Axes, Group
from oscarkit.desktop.feature_sets import CROSSINGS, Feature
from oscarkit.desktop.results_model import (
    Outcome,
    Scope,
    by_condition,
    by_recording,
    diagnostics,
    observations,
    paired,
)
from oscarkit.settings import BaselineSettings, PolynomialFit, ReadoutSettings

_RATIO = Scope(readout="ratio", children=False)


def test_short_windows_across_recordings_keep_timing_without_a_spectrum(
    tmp_path: Path,
) -> None:
    # Nine samples fall below the ten needed for a spectrum. The alternating
    # levels still give a spread of one and crossings every two seconds.
    wave = [2, 3, 2, 3, 2, 3, 2, 3, 2]
    first = Recording.from_arrays(
        list(range(9)),
        {"ratio": {"R1": wave, "R2": wave, "R3": wave}},
        recording_id="first",
    )
    second = Recording.from_arrays(
        list(range(9)), {"ratio": {"R1": wave}}, recording_id="second"
    )
    mask = ExcludedTimeSpan(
        readout="ratio", roi_id="R3", start_s=0, end_s=8, reason="Movement"
    )
    draft = Draft.start(first).set_sample_exclusions((mask,)).add_recording(second)
    project = Project.create(tmp_path / "project", draft)
    saved = Project.open(project.path)
    summary = diagnostics(observations(saved.draft, _RATIO))
    one, two, masked, other = summary.planned.rows
    assert summary.planned == summary.measured
    assert summary.excluded.value == summary.failed.value == 0
    # With fitting off, the fit summary is absent even on usable samples.
    assert summary.baseline_fit[Status.NOT_REQUESTED] == summary.measured
    short = summary.spectrum[Status.TOO_FEW_SAMPLES]
    assert short.value == 3
    assert short.rows == (one, two, other)
    assert summary.baseline_processing[Status.OK] == summary.support[Status.OK] == short
    sources = by_recording(short.rows)
    assert tuple(sources) == ("first", "second")
    assert sources["first"].rows == (one, two)
    assert sources["second"].rows == (other,)
    for row in short.rows:
        assert row.measurement
        assert row.measurement.samples.spread_p95_p5 == 1
        assert row.measurement.peak.mean_s == pytest.approx(2)
        assert row.outcome(Feature.PEAK_INTERVAL) == Outcome.AVAILABLE
        assert row.value(Feature.REFERENCE_PEAK) == pytest.approx(2)
        assert row.value(Feature.POWER) is row.value(Feature.PERIOD) is None
        assert row.measurement.reference.peak_agreement.agrees is None
    # A mask over the entire window still gives a measurement record.
    assert summary.excluded_samples.rows == (masked,)
    assert summary.support[Status.ALL_EXCLUDED].rows == (masked,)
    assert summary.spectrum[Status.ALL_EXCLUDED].rows == (masked,)
    groups = Axes().partition(summary.planned.rows)
    assert groups[Group.Y_ONLY] == (one, two, other)
    assert groups[Group.NEITHER] == (masked,)
    # Both recordings use W1/R1. Check every contributing key in export order.
    run = saved.export(tmp_path / "export")
    with (run / "features.csv").open(newline="", encoding="utf8") as file:
        exported = [
            (e["recording_id"], e["window_id"], e["roi_id"], e["readout_key"])
            for e in csv.DictReader(file)
            if e["spectrum_status"] == "too_few_samples"
        ]
    assert [
        (r.key.recording_id, r.key.window_id, r.key.roi_id, r.key.readout)
        for r in short.rows
    ] == exported


def test_partial_baseline_loss_counts_observations_not_samples(tmp_path: Path) -> None:
    # Fit each piece separately. One sample cannot support a line. The two
    # zeros fit a line but give zero divisors. Only the final piece survives.
    values = [3, float("nan"), 0, 0, float("nan"), 4, 4, 4]
    recording = Recording.from_arrays(
        list(range(len(values))), {"ratio": {"R1": values}}, recording_id="pieces"
    )
    settings = ReadoutSettings(
        baseline=BaselineSettings(
            fit=PolynomialFit(degree=1), correction="fractional", split="at_breaks"
        )
    )
    project = Project.create(tmp_path / "pieces", Draft.start(recording, settings))
    rows = tuple(observations(project.draft, _RATIO))
    (row,) = rows
    assert row.measurement
    m = row.measurement
    assert (m.unfitted, m.zero_denominator, m.usable) == (1, 2, 3)
    summary = diagnostics(rows)
    assert summary.baseline_processing[Status.OK].rows == rows
    assert summary.unfitted_samples.rows == summary.zero_denominators.rows == rows
    assert summary.zero_denominators.value == 1
    assert summary.multiple_segments.value == 0
    assert row.outcome(Feature.SPREAD) == Outcome.AVAILABLE


def test_fit_failure_without_correction_leaves_the_signal(tmp_path: Path) -> None:
    # The one finite point cannot determine a line. Without subtraction
    # or division that point still contributes its recorded value.
    recording = Recording.from_arrays(
        [0, 1], {"ratio": {"R1": [8, float("nan")]}}, recording_id="one"
    )
    settings = ReadoutSettings(baseline=BaselineSettings(fit=PolynomialFit(degree=1)))
    project = Project.create(tmp_path / "project", Draft.start(recording, settings))
    summary = diagnostics(observations(project.draft, _RATIO))
    assert summary.baseline_processing[Status.FIT_FAILED] == summary.measured
    assert (
        summary.corrected[Status.OK] == summary.support[Status.OK] == summary.measured
    )
    (row,) = summary.measured.rows
    assert row.measurement
    assert row.measurement.samples.raw_mean == 8


def test_window_values_and_counts_have_separate_support(tmp_path: Path) -> None:
    project = create_feature_project(tmp_path / "project")
    saved = Project.open(project.path)
    rows = tuple(observations(saved.draft, Scope(readout="intensity", children=False)))
    indexed = {(r.key.window_id, r.key.roi_id): r for r in rows}
    level, spread = Feature.RAW_MEAN, Feature.SPREAD
    # The zero fit cannot divide the measured zeros. The other flat trace
    # has a nonzero divisor and a measured spread of zero.
    zero = indexed["W1", "R2"]
    assert zero.measurement
    assert zero.measurement.samples.raw_mean == 0
    assert zero.measurement.samples.n_observed == 240
    assert zero.measurement.samples.corrected_status == Status.ZERO_DENOMINATOR
    assert zero.outcome(level) == Outcome.AVAILABLE
    assert zero.outcome(spread) == Outcome.UNAVAILABLE
    flat = indexed["W3", "R1"]
    assert flat.measurement
    assert flat.measurement.samples.spread_p95_p5 == 0
    assert flat.outcome(spread) == Outcome.AVAILABLE
    assert flat.value(Feature.POWER) == 0
    assert flat.value(Feature.PERIOD) is None
    assert flat.value(Feature.OCCUPANCY) is None
    # Seven excursions among 240 samples leave both percentiles at the
    # same level. The troughs enclose one cycle and the range is 5 - 1.
    pulse = indexed["W2", "R4"].measurement
    assert pulse
    assert pulse.peak.cycles == 1
    assert pulse.peak.mean_s is None
    assert pulse.samples.spread_p95_p5 == 0
    assert pulse.samples.signal_range == pytest.approx(4 / (714 / 240))
    brief = indexed["W2", "R4"]
    assert brief.value(Feature.RANGE) == brief.value(Feature.AMPLITUDE)
    assert brief.value(Feature.TROUGH) == 4  # minima at offsets 118 and 122
    assert brief.value(Feature.PEAK_INTERVAL) is None
    assert brief.value(Feature.REFERENCE_PEAK) is None
    assert brief.value(Feature.PERIOD) is not None
    assert pulse.reference.peak.near_edge
    # Pairing must keep all three windows separate. The single pulse has
    # only a spectral period, while the two flat signals supply neither.
    groups = Axes().partition(rows)
    assert groups[Group.X_ONLY] == (brief,)
    assert groups[Group.NEITHER] == (zero, flat)
    assert groups[Group.EXCLUDED] == (indexed["W2", "R3"],)
    assert len(groups[Group.FUNDAMENTAL]) == 8
    assert sum(map(len, groups.values())) == len(rows)
    # A zero counts. Two unitless columns need not share a scale.
    axes = Axes(Feature.SPREAD, Feature.OCCUPANCY)
    assert not axes.shared_scale
    assert axes.group(flat) == Group.X_ONLY
    assert axes.group(brief) == Group.BOTH
    # The first segment has 60 twos and 60 fours. The second
    # has 119 tens. Both enter the spread even under longest_segment.
    split = indexed["W1", "R4"].measurement
    assert split
    assert (split.segments, split.usable, split.selected) == (2, 239, 120)
    mean = (120 * 3 + 119 * 10) / 239
    assert split.samples.raw_mean == pytest.approx(mean)
    assert split.samples.spread_p95_p5 == pytest.approx(8 / mean)
    assert split.samples.reference_spread_p95_p5 == pytest.approx(2 / mean)

    # Count both A windows. Only one of their eight spreads is missing.
    a, b = by_condition(rows, spread, None)
    assert tuple(c.value for c in a.counts) == (8, 0, 0, 1, 7, 4)
    assert a.counts[3].rows == (zero,)
    assert tuple(c.value for c in b.counts) == (4, 1, 0, 0, 3, 3)
    for feature, n in ((level, 9), (spread, 8), (Feature.PEAK_INTERVAL, 4)):
        paired_rows = paired(rows, feature, None, "A", "B", minimum=False)
        assert len(paired_rows.rows) == n
        assert (zero in paired_rows.rows) == (feature == level)
    with pytest.raises(ValueError, match="Only crossing intervals"):
        paired(rows, level, None, "A", "B", minimum=True)


def test_window_rows_match_the_fractional_export(tmp_path: Path) -> None:
    saved = create_feature_project(tmp_path / "project")
    rows = tuple(observations(saved.draft, Scope(readout="intensity", children=False)))
    indexed = {(r.key.window_id, r.key.roi_id): r for r in rows}
    summary = diagnostics(rows)
    assert summary.planned.value == 12
    assert summary.excluded.rows == (indexed["W2", "R3"],)
    assert summary.measured.value == 11
    # A fitted zero leaves the raw level available. Only the division fails.
    zero = indexed["W1", "R2"]
    assert summary.raw[Status.OK] == summary.baseline_fit[Status.OK] == summary.measured
    assert summary.baseline_processing[Status.ZERO_DENOMINATOR].rows == (zero,)
    assert summary.corrected[Status.ZERO_DENOMINATOR].rows == (zero,)
    assert summary.support[Status.UPSTREAM_UNAVAILABLE].rows == (zero,)
    assert summary.zero_denominators.rows == (zero,)
    # The gap splits R4. Only the longer segment supplies timing.
    assert summary.missing_samples.rows == (indexed["W1", "R4"],)
    assert (
        summary.multiple_segments
        == summary.partial_selection
        == summary.missing_samples
    )
    run = saved.export(tmp_path / "export")
    with (run / "features.csv").open(newline="", encoding="utf8") as file:
        for f in csv.DictReader(file):
            row = indexed.pop((f["window_id"], f["roi_id"]))
            for feature in Feature:
                raw = f[feature.column]
                assert row.value(feature) == (float(raw) if raw else None)
                if row.measurement is not None:
                    _, reason = row.measurement.reading(feature)
                    assert bool(reason) == (not raw)
            if (m := row.measurement) is None:
                assert f["status"] == "excluded"
                assert f["raw_mean"] == f["spread_p95_p5"] == ""
                continue
            assert (m.raw_unit, m.unit) == (f["raw_unit"], f["unit"]) == ("counts", "1")
            assert m.samples.raw_status == f["raw_status"]
            assert m.samples.corrected_status == f["corrected_status"]
            assert m.samples.baseline_status == f["baseline_status"]
            assert m.support == f["support_status"]
            assert m.spectrum == f["spectrum_status"]
            assert m.unfitted == int(f["n_unfitted"])
            assert m.zero_denominator == int(f["n_zero_denominator"])
            assert m.samples.n_observed == int(f["n_observed"])
            assert m.segments == int(f["support_n_segments"])
            assert m.usable == int(f["support_n_usable"])
            for name in ("raw_mean", "spread_p95_p5", "signal_range"):
                expected = float(f[name]) if f[name] else None
                assert getattr(m.samples, name) == expected
    assert not indexed


def test_available_mean_below_the_minimum(tmp_path: Path) -> None:
    project = create_segment_project(tmp_path / "project")
    excluded = project.draft.exclude("W2", "R1", "Moved")
    with pytest.raises(ValueError, match="Save"):
        tuple(observations(excluded, _RATIO))
    project.save(excluded)
    rows = tuple(observations(Project.open(project.path).draft, _RATIO))
    first, rest, skip, wash = rows
    # The 120 s sine has one plateau interval in R2 before the wash.
    # A break separates the two peak cycles. R1 loses 14 samples.
    assert first.measurement
    assert first.measurement.excluded == 14
    assert rest.measurement
    assert rest.measurement.plateau.mean_s == pytest.approx(120)
    assert rest.measurement.plateau.intervals == 1
    assert rest.measurement.peak.cycles == 2
    assert "break" in rest.measurement.peak.reason
    assert skip.scopes == (("window_roi", "Moved"),)
    assert wash.measurement
    assert wash.measurement.plateau.mean_s == pytest.approx(120)
    plateau = Feature.PLATEAU_INTERVAL
    assert [
        tuple(c.value for c in g.counts) for g in by_condition(rows, plateau, None)
    ] == [
        (2, 0, 0, 1, 1, 0, 1),
        (2, 1, 0, 0, 1, 1, 1),
    ]
    both = paired(rows, plateau, None, "Rest", "Wash", minimum=False)
    assert both.value == 1
    assert both.rows == (rest, wash)
    assert paired(rows, plateau, None, "Rest", "Wash", minimum=True).value == 0
    assert (
        paired(rows, Feature.PEAK_INTERVAL, None, "Rest", "Wash", minimum=False).value
        == 0
    )


def test_distinct_and_paired_ids(manufactured_project: Project) -> None:
    # East has three children in each of two windows. East and south
    # share an animal ID, but the same ROI name means different ROIs.
    draft = manufactured_project.draft
    rows = tuple(observations(draft, _RATIO))
    children = tuple(observations(draft, replace(_RATIO, children=True)))
    assert (len(rows), len(children)) == (26, 6)
    assert {r.parent for r in children} == {"R1", "R2"}
    assert not {r.key for r in children}.intersection(r.key for r in rows)
    # Only east has A and D together. Both top-level ROIs contribute.
    peak = Feature.PEAK_INTERVAL
    both = paired(rows, peak, None, "A", "D", minimum=True)
    assert both.value == 2
    assert {r.key.recording_id for r in both.rows} == {"east"}
    animal = paired(rows, peak, "animal", "A", "D", minimum=True)
    assert animal.value == 1
    assert len(animal.rows) == 7
    assert {r.key.recording_id for r in animal.rows} == {"east", "south"}
    # Add one repeated exposure and a missing ID, retaining all values.
    a = next(r for r in animal.rows if r.condition == "A")
    repeat = replace(a, key=replace(a.key, window_id="repeat"))
    missing = replace(a, key=replace(a.key, window_id="unknown"), metadata=())
    more = (*animal.rows, repeat, missing)
    group = next(g for g in by_condition(more, peak, "animal") if g.label == "A")
    assert group.counts[-1].value == 1
    assert group.missing_ids == 1
    assert group.counts[-1].rows[-1] == repeat
    result = paired(more, peak, "animal", "A", "D", minimum=False)
    assert result.value == 1
    assert result.rows == (*animal.rows, repeat)
    with pytest.raises(ValueError, match="different"):
        paired(rows, peak, None, "A", "A", minimum=False)


def test_saved_rows_match_inventory_and_feature_export(tmp_path: Path) -> None:
    project = create_segment_project(tmp_path / "project")
    project.save(project.draft.exclude("W2", "R1", "Moved"))
    saved = Project.open(project.path)
    run = saved.export(tmp_path / "export")
    observed = {
        (r.key.recording_id, r.key.window_id, r.key.roi_id, r.key.readout): r
        for key in ("ratio", "intensity")
        for r in observations(saved.draft, Scope(readout=key, children=False))
    }
    assert len(observed) == 8
    with (run / "inventory.csv").open(newline="", encoding="utf8") as file:
        inventory = list(csv.DictReader(file))
    with (run / "features.csv").open(newline="", encoding="utf8") as file:
        features = list(csv.DictReader(file))
    for entry, feature in zip(inventory, features, strict=True):
        ids = ("recording_id", "window_id", "roi_id", "readout_key")
        key = (
            entry["recording_id"],
            entry["window_id"],
            entry["roi_id"],
            entry["readout_key"],
        )
        assert key == tuple(feature[k] for k in ids)
        row = observed.pop(key)
        assert row.settings_id == entry["settings_id"] == feature["settings_id"]
        assert row.condition == entry["condition"]
        if entry["included"] == "false":
            assert feature["status"] == "excluded"
            assert "; ".join(r for _, r in row.scopes) == feature["exclusion_reason"]
            assert ", ".join(s for s, _ in row.scopes) == entry["exclusion_scopes"]
            assert row.measurement is None
            continue
        measured = row.measurement
        assert measured is not None
        assert measured.samples.baseline_status == feature["baseline_status"]
        assert measured.support == feature["support_status"]
        assert measured.spectrum == feature["spectrum_status"]
        assert measured.selected == int(feature["support_n_selected"])
        assert measured.usable == int(feature["support_n_usable"])
        assert measured.excluded == int(feature["support_n_excluded"])
        assert measured.observed_s == float(feature["support_observed_duration_s"])
        for detector, prefix in zip(CROSSINGS, ("peak", "plateau"), strict=True):
            item = row.interval(detector)
            assert item is not None
            expected = feature[f"{prefix}_crossing_to_crossing_mean_s"]
            assert item.mean_s == (float(expected) if expected else None)
            assert item.cycles == int(feature[f"{prefix}_n_cycles"])
            assert item.intervals == int(feature[f"{prefix}_timing_n_intervals"])
            assert item.longest == int(feature[f"{prefix}_timing_longest_run"])
            assert (
                str(item.enough).lower()
                == feature[f"{prefix}_timing_enough_adjacent_intervals"]
            )
    assert not observed


def test_failed_measurements_are_separate_from_unavailable_values(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def fail(*args: object) -> None:
        raise RuntimeError("Manufactured failure")

    project = create_segment_project(tmp_path / "project")
    project.save(project.draft.exclude("W2", "R1", "Moved"))
    monkeypatch.setattr("oscarkit.session.analyze", fail)
    rows = tuple(observations(project.draft, _RATIO))
    assert [r.outcome(Feature.PEAK_INTERVAL) for r in rows] == [
        Outcome.FAILED,
        Outcome.FAILED,
        Outcome.EXCLUDED,
        Outcome.FAILED,
    ]
    assert rows[0].failure == "RuntimeError: Manufactured failure"
    summary = diagnostics(rows)
    assert summary.failed.rows == (rows[0], rows[1], rows[3])
    assert summary.excluded.rows == (rows[2],)
    groups = Axes().partition(rows)
    assert groups[Group.FAILED] == summary.failed.rows
    assert groups[Group.EXCLUDED] == summary.excluded.rows
    assert summary.measured.value == 0
    assert not summary.support
    assert not summary.spectrum


def test_missing_channel_can_still_have_an_exclusion(tmp_path: Path) -> None:
    recording = Recording.from_arrays(
        [0, 1, 2],
        {"a": {"R1": [1, 1, 1]}, "b": {"R2": [2, 1, 1]}},
        recording_id="sparse",
    )
    project = Project.create(tmp_path / "project", Draft.start(recording))
    scope = Scope(readout="b", children=False)
    missing, measured = observations(project.draft, scope)
    assert missing.outcome(Feature.PEAK_INTERVAL) == Outcome.FAILED
    assert "Missing channel" in missing.failure
    assert measured.measurement is not None
    saved = project.save(project.draft.exclude("W1", "R1", "No channel"))
    excluded, _ = observations(saved, scope)
    assert excluded.outcome(Feature.PEAK_INTERVAL) == Outcome.EXCLUDED
    assert not excluded.failure
