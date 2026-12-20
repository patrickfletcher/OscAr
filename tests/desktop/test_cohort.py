"""Check the cohort against recording designs specified by hand."""

import os
from dataclasses import replace
from pathlib import Path

import pytest

from oscarkit import Draft, Project, Recording
from oscarkit.desktop.cohort import Counts, summarize
from oscarkit.model import Window


def test_repeats_exclusions_and_missing_unit_ids() -> None:
    # Two acquisitions of donor 0, one of donor 1 and one unknown. All have
    # two readouts, which must never multiply a recording or window count.
    def recording(name: str) -> Recording:
        return Recording.from_arrays(
            list(range(6)),
            {key: {"R1": list(range(6))} for key in ("a", "b")},
            recording_id=name,
        )

    repeat = (
        Window(
            window_id="late",
            start_s=4,
            end_s=5,
            condition="Low",
            include=False,
            reason="Moved",
        ),
        Window(window_id="middle", start_s=2, end_s=3, condition="High"),
        Window(window_id="early", start_s=0, end_s=1, condition="Low"),
    )
    draft = Draft.start(
        recording("first"), windows=repeat, metadata_fields=("donor", "batch")
    )
    draft = draft.set_recording(include=True, metadata={"donor": "0", "batch": "X"})
    draft = draft.add_recording(recording("second"), windows=repeat).select_recording(
        "second"
    )
    draft = draft.set_recording(include=False, reason="Clock", metadata={"donor": "0"})
    # A recording with no marks still has a single, unlabelled window.
    draft = draft.add_recording(recording("third")).select_recording("third")
    draft = draft.set_recording(include=True, metadata={"donor": "1"})
    draft = draft.add_recording(recording("fourth"), windows=repeat)
    assert summarize(draft).total == Counts(4, 10, None, None)
    view = summarize(draft, "donor")
    assert view.total == Counts(4, 10, 2, 1)
    assert view.conditions == (
        ("Low", Counts(3, 6, 1, 1)),
        ("High", Counts(3, 3, 1, 1)),
        (None, Counts(1, 1, 1, 0)),
    )
    assert view.rows[0].windows == tuple(reversed(repeat))
    assert view.rows[1].metadata == ("0", None)
    assert not view.rows[1].include
    assert view.rows[2].marks == 0
    assert view.rows[3].metadata == (None, None)


def test_recording_table_shares_the_explorer_selection(
    manufactured_project: Project, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from PySide6 import QtWidgets as W
    from PySide6.QtCore import QSettings, Qt
    from PySide6.QtTest import QTest
    from tests.desktop.traces import create_roi_workbook

    from oscarkit.desktop import Inspector, display
    from oscarkit.desktop.model import SynchronousCompute

    app = W.QApplication.instance() or W.QApplication([])
    monkeypatch.setattr(
        display,
        "_store",
        lambda: QSettings(str(tmp_path / "local.ini"), QSettings.Format.IniFormat),
    )
    view = Inspector(SynchronousCompute())
    view.show()
    monkeypatch.setattr(
        W.QMessageBox, "question", lambda *_: W.QMessageBox.StandardButton.Discard
    )
    cohort = view.cohort
    table = cohort.recordings

    def row(n: int) -> list[str]:
        result = []
        for j in range(table.columnCount()):
            cell = table.item(n, j)
            assert cell is not None
            result.append(cell.text())
        return result

    try:
        assert view.open_project(manufactured_project.path)
        model = view.model
        assert model is not None
        assert view.tabs.currentIndex() == 0
        model.select(recording_id="east", window_id="w2", roi_id="R3")
        view.time_axis.setXRange(120, 360, padding=0)
        view.tabs.setCurrentIndex(1)
        app.processEvents()
        assert not view.summary.isVisible()
        assert not view.view_bar.isVisible()
        assert table.editTriggers() == W.QAbstractItemView.EditTrigger.NoEditTriggers
        assert table.rowCount() == 4
        assert table.currentRow() == 2
        # East's R3 and R4 belong to R1, R5 to R2. West's B is excluded.
        assert row(2)[:6] == ["east", "A → D", "2", "1", "2", "3"]
        assert row(3)[1] == "B (excluded) → A"
        assert cohort.conditions.columnCount() == 3
        cohort.unit_field.setCurrentText("animal")
        assert cohort.conditions.columnCount() == 5
        assert "3 known units" in cohort.units.text()
        table.setCurrentCell(3, 0)
        assert view.explorer.recordings.currentRow() == 3
        assert model.selection.recording_id == "west"
        view.explorer.recordings.setCurrentRow(2)
        assert table.currentRow() == 2
        assert model.selection.roi_id == "R3"
        assert model.selection.window_id == "w2"
        assert model.wanted() == ()
        QTest.keyClick(table, Qt.Key.Key_Return)
        app.processEvents()
        assert view.tabs.currentIndex() == 0
        assert view.summary.isVisible()
        assert model.current is not None
        assert not model.draft.dirty
        assert view.time_axis.viewRange()[0] == pytest.approx([120, 360])

        # Even in Fit active, a manual zoom lasts until the window changes.
        view.view_menu.follow.trigger()
        view.time_axis.setXRange(2100, 2400, padding=0)
        view.tabs.setCurrentIndex(1)
        cohort.show_traces.click()
        assert view.time_axis.viewRange()[0] == pytest.approx([2100, 2400])
        view.tabs.setCurrentIndex(1)
        view.explorer.windows.setCurrentRow(0)
        cohort.show_traces.click()
        assert view.time_axis.viewRange()[0][1] < 2100

        # Use an unsaved edit on the trace and undo from the overview.
        model.apply(lambda d: d.set_window(replace(d.windows[1], condition="A")))
        view.tabs.setCurrentIndex(1)
        assert row(2)[1] == "A → A"
        assert cohort.unit_field.currentText() == "animal"
        view.undo_action.trigger()
        assert row(2)[1] == "A → D"
        assert not model.draft.dirty
        cohort.show_traces.click()
        assert view.tabs.currentIndex() == 0

        # Reopening from the cohort must clear its per-project unit choice.
        view.tabs.setCurrentIndex(1)
        assert view.open_project(manufactured_project.path)
        assert view.tabs.currentIndex() == 0
        view.tabs.setCurrentIndex(1)
        assert cohort.unit_field.currentIndex() == 0
        assert cohort.conditions.columnCount() == 3

        workbook = tmp_path / "single.xlsx"
        create_roi_workbook(workbook)
        assert view.open_path(workbook)
        app.processEvents()
        assert not view.tabs.tabBar().isVisible()
        assert view.open_project(manufactured_project.path)
        app.processEvents()
        assert view.tabs.tabBar().isVisible()
    finally:
        view.close()
