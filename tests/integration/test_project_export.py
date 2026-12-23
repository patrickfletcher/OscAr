"""Verify the saved project, measurement tables and public export entry points."""

import csv
import json
import os
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from tests.desktop.exporting import finish_export
from tests.workbooks import write_book

from oscarkit import (
    Draft,
    ExcludedTimeSpan,
    LayoutOptions,
    Project,
    ProjectError,
    Recording,
    analyze,
    export_results,
    read_workbook,
)
from oscarkit.model import Observation
from oscarkit.results import ObservationResult
from oscarkit.settings import (
    FrequencyBand,
    ProjectSettings,
    ReadoutSettings,
    SectionNote,
    SpectrumSettings,
    SupportSettings,
)


def rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream))


def test_unassigned_small_roi_has_inventory_but_no_feature_rows(tmp_path: Path) -> None:
    # R3 is outside both larger boxes. Its area is a quarter of R1's.
    # R4 has no box. All four ROIs have two readouts in both windows.
    excel = pytest.importorskip("openpyxl")
    path = tmp_path / "shapes.xlsx"
    data: list[list[object]] = [
        ["Region 1: [Location: (0, 0), Size: (100, 100)]"],
        ["Region 2: [Location: (140, 0), Size: (90, 90)]"],
        ["Region 3: [Location: (300, 0), Size: (50, 50)]"],
        ["Time (s)", *(f"R{i} {c}" for i in range(1, 5) for c in ("R1", "R2"))],
        *([i, *range(8)] for i in range(30)),
    ]
    data.insert(19, [14.5])
    write_book(path, {"Signals": data})
    rec = read_workbook(
        path, LayoutOptions(time_only="mark"), recording_id="run"
    ).recording
    project = Project.create(tmp_path / "saved", Draft.start(rec))
    draft = Project.open(project.path).draft
    assert set(draft.current.pending_roi_parents) == {"R3"}
    assert draft.measure("W1", "R3", "R1").result is not None  # inspect the trace
    assert len(list(draft.planned())) == 12
    assert len(list(draft.planned(include_pending=True))) == 16
    output = project.export(tmp_path, include_workbook=True, include_spectra=True)
    inventory = rows(output / "inventory.csv")
    held = [r for r in inventory if r["parent_review"]]
    assert len(held) == 4
    assert {r["roi_id"] for r in held} == {"R3"}
    assert {r["included"] for r in held} == {"false"}
    assert {r["exclusion_reason"] for r in held} == {""}
    assert len(rows(output / "features.csv")) == 12
    for table in ("features", "events", "segments", "spectra"):
        assert all(r["roi_id"] != "R3" for r in rows(output / f"{table}.csv"))
    book = excel.load_workbook(output / "features.xlsx", read_only=True)
    try:
        header, *values = book["Features"].values
        assert len(values) == 12
        assert {r[header.index("roi_id")] for r in values} == {"R1", "R2", "R4"}
    finally:
        book.close()
    linked = draft.set_roi_parents({"run": {"R3": "R1"}})
    assert not linked.current.pending_roi_parents
    assert len(list(linked.planned())) == 16
    assert (
        linked.undo().current.pending_roi_parents == draft.current.pending_roi_parents
    )
    excluded = draft.set_roi(
        replace(draft.current.rois[2], include=False, reason="Ambiguous parent")
    )
    project.save(excluded)
    output = Project.open(project.path).export(tmp_path)
    audit = [r for r in rows(output / "features.csv") if r["roi_id"] == "R3"]
    assert len(audit) == 4
    assert {r["status"] for r in audit} == {"excluded"}
    assert {r["exclusion_reason"] for r in audit} == {"Ambiguous parent"}


def test_child_size_reference_is_local_to_one_recording(tmp_path: Path) -> None:
    # No fourfold difference here. R3 is as small as R2, a known child of
    # R1 only in A. R4 has the same size as R1 and stays at the top level.
    path = tmp_path / "boxes.xlsx"
    data: list[list[object]] = [
        [f"Region {i}: [Location: ({100 * i}, 0), Size: ({s}, {s})]"]
        for i, s in enumerate((80, 55, 55, 80, 45), 1)
    ]
    data += [
        ["Time (s)", "R1 R1", "R2 R1", "R3 R1", "R4 R1", "R5 R1"],
        [0, 1, 2, 3, 4, 5],
        [1, 2, 3, 4, 5, 6],
    ]
    write_book(path, {"Signals": data})
    rec = read_workbook(path, recording_id="A").recording
    draft = Draft.start(rec, additional_recordings=(replace(rec, recording_id="B"),))
    linked = draft.set_roi_parents({"A": {"R2": "R1"}})
    assert set(linked.current.pending_roi_parents) == {"R3", "R5"}
    nested = linked.set_roi_parents({"A": {"R5": "R2"}})
    assert set(nested.current.pending_roi_parents) == {"R3"}
    assert not linked.select_recording("B").current.pending_roi_parents
    assert not linked.undo().current.pending_roi_parents


def test_feature_workbook_preserves_types_and_csv(tmp_path: Path) -> None:
    # Excel infers a formula from the note and an error from the treatment.
    # The original recording, ROI and metadata IDs also need their leading zeros.
    excel = pytest.importorskip("openpyxl")
    rec = Recording.from_arrays(
        np.arange(12.0),
        {"signal": {"003": np.full(12, 2.5), "004": np.arange(12)}},
        recording_id="007",
    )
    values = {"note": "=1+1", "treatment": "#N/A", "genotype": "+/+", "donor": "001"}
    draft = Draft.start(rec).edit_metadata({"007": values}, add_fields=tuple(values))
    project = Project.create(tmp_path / "saved", draft.exclude("W1", "004", "=1+1"))
    direct = project.export(tmp_path / "csv")
    assert not (direct / "features.xlsx").exists()
    folder = project.export(tmp_path / "both", include_workbook=True)
    for path in direct.rglob("*"):
        if path.is_file():
            assert (folder / path.relative_to(direct)).read_bytes() == path.read_bytes()
    features = rows(folder / "features.csv")
    book = excel.load_workbook(folder / "features.xlsx", data_only=False)
    try:
        sheet = book["Features"]
        header, measured, excluded = sheet.rows
        assert [cell.value for cell in header] == list(features[0])
        fields = [cell.value for cell in header]
        assert all(cell.data_type == "s" for cell in header)
        for cells in (measured, excluded):
            for name, text in values.items():
                cell = cells[fields.index(f"metadata.{name}")]
                assert (cell.value, cell.data_type) == (text, "s")
            recording = cells[fields.index("recording_id")]
            assert (recording.value, recording.data_type) == ("007", "s")
            assert all(cell.data_type not in ("e", "f") for cell in cells)
        assert measured[fields.index("roi_id")].value == "003"
        assert excluded[fields.index("exclusion_reason")].value == "=1+1"
        assert excluded[fields.index("peak_n_cycles")].value is None
        count = measured[fields.index("peak_n_cycles")]
        assert (count.value, count.data_type) == (0, "n")
        # A flat trace has no intervals and cannot meet the minimum.
        enough = measured[fields.index("peak_timing_enough_adjacent_intervals")]
        assert enough.value is False
        assert enough.data_type == "b"
        assert measured[fields.index("peak_crossing_to_crossing_mean_s")].value is None
        end = measured[fields.index("window_end_s")]
        assert (end.value, end.data_type) == (11, "n")
    finally:
        book.close()
    single = analyze(rec.observation("003", "signal"))
    out = export_results(single, tmp_path / "single", include_workbook=True)
    assert (out / "features.xlsx").is_file()
    # A failed export must never publish a partial workbook or tables.
    with pytest.raises(ValueError, match="distinct observation"):
        export_results((single, single), tmp_path / "bad", include_workbook=True)
    assert not list((tmp_path / "bad").iterdir())


def test_export_streams_the_same_manifest_bytes(tmp_path: Path) -> None:
    rec = Recording.from_arrays(
        [0, 1, 2], {"r": {"A": [1, 2, 1]}}, recording_id="trace"
    )
    folder = export_results(analyze(rec.observation("A", "r")), tmp_path)
    data = (folder / "manifest.json").read_bytes()
    expected = json.dumps(
        json.loads(data), indent=2, ensure_ascii=False, allow_nan=False
    )
    assert data == (expected + "\n").encode("utf8")


def test_project_copy_and_dictionary_cover_every_table(
    manufactured_project: Project, tmp_path: Path
) -> None:
    project = manufactured_project
    folder = project.export(tmp_path / "outputs", include_samples=True)
    manifest = json.loads((folder / "manifest.json").read_bytes())
    assert manifest["package_version"]
    assert manifest["source_control"]["revision"]
    assert manifest["project_revision"] == project.draft.base_revision
    assert Project.open(folder / "project").draft.recordings == project.draft.recordings
    dictionary = rows(folder / "data_dictionary.csv")
    for file in folder.glob("*.csv"):
        entries = [r for r in dictionary if r["table"] == file.name]
        with file.open(encoding="utf8", newline="") as stream:
            table = csv.DictReader(stream)
            assert [r["name"] for r in entries] == table.fieldnames
            assert len(table.fieldnames or ()) == len(set(table.fieldnames or ()))
            assert all(
                r["definition"] and r["availability"] and r["unit"] for r in entries
            )
            observations = list(table)
        assert len(observations) == manifest["row_counts"][file.stem]
        if file.name != "data_dictionary.csv":
            assert all(
                r["metadata.animal"]
                and r["metadata.date"] == "2001-01-02"
                and r["condition"]
                for r in observations
            )
    # 4*3 + 3*2 + 5*2 + 2*2 ROI/window pairs, each with two readouts.
    inventory = rows(folder / "inventory.csv")
    assert len(inventory) == 64
    assert sum(r["included"] == "false" for r in inventory) == 4
    excluded = [r for r in rows(folder / "features.csv") if r["status"] == "excluded"]
    assert len(excluded) == 4
    assert all(
        r["peak_n_cycles"] == "" and r["exclusion_reason"] == "Manufactured exclusion."
        for r in excluded
    )
    assert {r["readout_key"] for r in manifest["readouts"]} == {"ratio", "intensity"}
    assert len({r["settings_id"] for r in manifest["readouts"]}) == 2


def test_edit_recording_metadata_without_changing_measurements(
    manufactured_project: Project, tmp_path: Path
) -> None:
    # All four acquisitions have a date. Only west has excluded observations.
    # Record IDs rather than row positions determine which two get the new group.
    project = manufactured_project
    before = project.draft.select_recording("south")
    original = rows(project.export(tmp_path / "original") / "features.csv")
    empty = before.edit_metadata(add_fields=("group",))
    (schema,) = empty.pending_changes()
    assert schema.recording_id is None
    assert schema.after == "animal, date, culture_day, group"
    edited = before.edit_metadata(
        {"west": {"group": "001"}, "east": {"group": "001", "animal": ""}},
        add_fields=("group",),
        remove_fields=("date",),
    )
    assert edited.recording.recording_id == "south"
    assert not edited.undo().dirty
    assert edited.undo().recordings == before.recordings
    assert edited.undo().redo().recordings == edited.recordings
    assert {c.recording_id for c in edited.pending_changes() if c.field == "date"} == {
        "north",
        "east",
        "south",
        "west",
    }
    project.save(edited)
    reopened = Project.open(project.path)
    assert reopened.draft.metadata_fields == ("animal", "culture_day", "group")
    assert reopened.draft.recordings == edited.recordings
    assert not reopened.draft.pending_changes()
    folder = reopened.export(tmp_path / "edited")
    for table in ("features.csv", "inventory.csv"):
        for row in rows(folder / table):
            name = row["recording_id"]
            assert row["metadata.group"] == ("001" if name in {"east", "west"} else "")
            assert "metadata.date" not in row
            assert (row["metadata.animal"] == "") == (name == "east")

    # Compare every measured column, identity, status and exclusion reason.
    def without_metadata(row: dict[str, str]) -> dict[str, str]:
        return {k: v for k, v in row.items() if not k.startswith("metadata.")}

    assert [without_metadata(r) for r in rows(folder / "features.csv")] == [
        without_metadata(r) for r in original
    ]


def test_standalone_features_spectra_and_duplicate_keys(tmp_path: Path) -> None:
    # A 64-sample, 8 s sine at 1 s intervals has a peak at 1/8 Hz.
    t = np.arange(64, dtype=float)
    obs = Observation.from_arrays(
        t, 3 + np.cos(2 * np.pi * t / 8), sampling_interval_s=1, unit="counts"
    )
    settings = ReadoutSettings(
        spectrum=SpectrumSettings(
            bands=(FrequencyBand(name="primary", low_hz=0.08, high_hz=0.2),)
        )
    )
    result = analyze(obs, settings)
    folder = export_results(result, tmp_path, include_spectra=True)
    (feature,) = rows(folder / "features.csv")
    assert {
        k: ("" if v is None else str(v).lower() if isinstance(v, bool) else str(v))
        for k, v in result.features().items()
    } == feature
    assert float(feature["adaptive_frequency_hz"]) == pytest.approx(1 / 8, abs=0.001)
    assert float(feature["band.primary.power"]) == pytest.approx(0.5, rel=0.02)
    bins = rows(folder / "spectra.csv")
    assert {r["density_unit"] for r in bins} == {"counts^2/Hz"}
    assert {r["estimator_role"] for r in bins} == {"reference"}
    np.testing.assert_array_equal(
        [float(r["density"]) for r in bins], result.spectrum.psd
    )
    assert {r["detector"] for r in rows(folder / "events.csv")} == {"peak", "plateau"}
    with pytest.raises(ValueError, match="distinct observation"):
        export_results((result, result), tmp_path)
    assert list(tmp_path.iterdir()) == [folder]


def test_export_requires_saved_inputs_and_reports_missing_columns(
    tmp_path: Path,
) -> None:
    first = Recording.from_arrays(
        [0, 1, 2], {"a": {"R1": [1, 2, 3]}}, recording_id="first"
    )
    other = Recording.from_arrays(
        [0, 1, 2], {"b": {"R1": [2, 3, 2]}}, recording_id="second"
    )
    project = Project.create(tmp_path / "saved", Draft.start(first))
    changed = project.draft.add_recording(other)
    with pytest.raises(ProjectError, match="Save the project"):
        project.export(tmp_path / "output", draft=changed)
    project.save(changed)
    with pytest.raises(ProjectError, match="second/W1/R1/a"):
        project.export(tmp_path / "output")
    assert not (tmp_path / "output").exists()
    project.save(
        project.draft.select_recording("second").set_recording(
            include=False, reason="Other method.", notes="+drug at 300 s"
        )
    )
    folder = project.export(tmp_path / "output")
    assert not (folder / "spectra.csv").exists()
    # Text is exported exactly as saved, as in the project copy.
    assert rows(folder / "inventory.csv")[1]["recording_notes"] == "+drug at 300 s"
    assert rows(folder / "project" / "recordings.csv")[1]["notes"] == "+drug at 300 s"
    assert not list((folder / "project").rglob("samples.csv"))
    first_row, second_row = rows(folder / "features.csv")
    assert first_row["n_samples"] == "3"
    assert second_row["exclusion_reason"] == "Other method."
    manifest = json.loads((folder / "manifest.json").read_bytes())
    assert manifest["sources"]["second"]["sha256"] == other.source.sha256
    assert manifest["observations"][1]["excluded_sample_ranges"] is None


def test_script_and_inspector_project_exports_match_bytes(
    manufactured_project: Project, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication

    from oscarkit.desktop import Inspector

    app = QApplication.instance() or QApplication([])
    view = Inspector()
    project = manufactured_project
    script = project.export(tmp_path / "script")
    try:
        assert view.open_project(project.path)
        app.processEvents()
        # Local visibility, units and selection cannot affect any exported byte.
        view.view_menu.options["plateau"].trigger()
        view.view_menu.options["baseline"].trigger()
        view.view_menu.options["overlay"].trigger()
        for action in view.view_menu._units.actions():
            if action.data() == "ms":
                action.trigger()
        view.explorer.rois.setCurrentItem(view.explorer.roi_items["R2"])
        parent = tmp_path / "desktop"
        monkeypatch.setattr(
            "PySide6.QtWidgets.QFileDialog.getExistingDirectory", lambda *_: str(parent)
        )
        view.choose_export()
        finish_export(view)
        (actual,) = parent.iterdir()

        def contents(folder: Path) -> dict[Path, bytes]:
            return {
                p.relative_to(folder): p.read_bytes()
                for p in folder.rglob("*")
                if p.is_file()
            }

        inspected, scripted = contents(actual), contents(script)
        assert inspected.keys() == scripted.keys()
        assert [name for name in scripted if scripted[name] != inspected[name]] == []
    finally:
        view.close()


def test_batch_retains_failure_and_sample_exclusions_then_continues(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    rec = Recording.from_arrays(
        [0, 1, 2, 3],
        {"a": {"R1": [1, 2, 3, 1], "R2": [2, 2, 2, 2]}},
        recording_id="batch",
    )
    draft = Draft.start(rec).set_sample_exclusions(
        (
            ExcludedTimeSpan(
                readout="a", start_s=1, end_s=2, reason="Two native samples."
            ),
        )
    )
    proj = Project.create(tmp_path / "saved", draft)

    def fail_first(obs: Observation, settings: ReadoutSettings) -> ObservationResult:
        if obs.key.roi_id == "R1":
            raise RuntimeError("manufactured failure")
        return analyze(obs, settings)

    monkeypatch.setattr("oscarkit.session.analyze", fail_first)
    folder = proj.export(tmp_path / "out")
    bad, good = rows(folder / "features.csv")
    assert (bad["status"], bad["diagnostic"], bad["peak_n_events"]) == (
        "error",
        "RuntimeError: manufactured failure",
        "",
    )
    assert good["n_samples"] == "4"
    assert good["diagnostic"] == ""
    assert [r["included"] for r in rows(folder / "inventory.csv")] == ["true", "true"]
    failed = json.loads((folder / "manifest.json").read_bytes())["observations"][0]
    assert failed["excluded_sample_ranges"] == [[1, 3]]
    assert failed["excluded_spans"] is None
    proj.save(proj.draft.set_recording(include=False, reason="Masked recording."))
    folder = proj.export(tmp_path / "out")
    manifest = json.loads((folder / "manifest.json").read_bytes())
    assert manifest["observations"][0]["excluded_sample_ranges"] == [[1, 3]]
    assert manifest["sources"][rec.recording_id]["sha256"] == rec.source.sha256


def test_export_retains_pooled_timing_break_and_each_segments_direction(
    tmp_path: Path,
) -> None:
    # Two fast rises in the first segment and three fast falls in the second.
    first = [6, 0, 6, 4, 2, 0, 6, 4, 2, 0, 6] + [6] * 10
    second = [6, 0, 2, 4, 6, 0, 2, 4, 6, 0, 2, 4, 6, 0, 6]
    time = np.r_[np.arange(len(first)), 30 + np.arange(len(second))]
    obs = Observation.from_arrays(time, first + second, sampling_interval_s=1)
    result = analyze(
        obs,
        ReadoutSettings(
            support=SupportSettings(policy="all_segments", minimum_intervals=3)
        ),
    )
    folder = export_results(result, tmp_path)
    segments = [r for r in rows(folder / "segments.csv") if r["detector"] == "peak"]
    assert [
        (r["timing_crossing"], r["timing_status"], r["enough_adjacent_intervals"])
        for r in segments
    ] == [("up", "ok", "false"), ("down", "ok", "false")]
    intervals = [
        r for r in rows(folder / "timing_intervals.csv") if r["detector"] == "peak"
    ]
    assert [r["crossing"] for r in intervals if r["timing_scope"] == "segment"] == [
        "up",
        "down",
        "down",
    ]
    pooled = [r for r in intervals if r["timing_scope"] == "pooled"]
    assert [(r["crossing"], r["crossing_to_crossing_s"]) for r in pooled] == [
        ("down", "4.0"),
        ("down", ""),
        ("down", "4.0"),
        ("down", "4.0"),
    ]
    assert pooled[1]["status"] == "separate_cycle_runs"
    # Two spans leave 1 and 3 s outside; only the first has a next rise, 3 s later.
    pulses = Observation.from_arrays(
        np.arange(10), [4, 0, 4, 0, 0, 0, 4, 4, 0, 4], sampling_interval_s=1
    )
    f = analyze(pulses, ReadoutSettings()).features()
    assert (
        f["peak_n_down_to_up"],
        f["peak_down_to_up_mean_s"],
        f["peak_outside_span_mean_s"],
    ) == (1, 3, 2)


def test_each_observation_preserves_its_settings_annotations(tmp_path: Path) -> None:
    obs = Observation.from_arrays([1, 2, 3], [1, 2, 1], sampling_interval_s=1)
    readout_settings = [
        ReadoutSettings(
            based_on=tag,
            section_notes=(SectionNote(section="peak", readout="signal", text=tag),),
        )
        for tag in ("first", "second")
    ]
    assert (
        ProjectSettings.from_readouts(
            dict(zip(("a", "b"), readout_settings, strict=True))
        ).based_on
        is None
    )
    results = [
        analyze(replace(obs, key=replace(obs.key, roi_id=r.based_on or "")), r)
        for r in readout_settings
    ]
    folder = export_results(results, tmp_path)
    manifest = json.loads((folder / "manifest.json").read_bytes())
    (common,) = manifest["readouts"]
    assert common["based_on"] is None
    assert common["notes"] == {}
    for entry, tag in zip(manifest["observations"], ("first", "second"), strict=True):
        assert entry["settings_id"] == common["settings_id"]
        assert (
            entry["settings"]["based_on"]
            == entry["settings"]["section_notes"][0]["text"]
            == tag
        )
