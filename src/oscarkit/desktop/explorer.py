"""Navigate a project without changing measurements or curation decisions."""

from collections.abc import Sequence
from pathlib import Path

from PySide6 import QtWidgets as W
from PySide6.QtCore import QSignalBlocker, QSize, Qt

from .model import InspectorModel, roi_tree_order
from .preferences import time_text
from .roi_map import RoiMap
from .style import PlotStyle

_ID = Qt.ItemDataRole.UserRole


def _section(
    splitter: W.QSplitter,
    items: W.QListWidget | W.QTreeWidget,
    name: str,
    *buttons: W.QPushButton,
) -> W.QLabel:
    def keep_selection() -> None:
        # Ctrl-click can toggle off the highlight without changing the target.
        item = items.currentItem()
        if item is not None and not items.selectedItems():
            item.setSelected(True)

    items.itemSelectionChanged.connect(keep_selection)
    section = W.QWidget()
    layout = W.QVBoxLayout(section)
    layout.setContentsMargins(0, 0, 0, 0)
    layout.setSpacing(3)
    title = W.QLabel(name)
    title.setBuddy(items)
    font = title.font()
    font.setBold(True)
    title.setFont(font)
    layout.addWidget(title)
    for button in buttons:
        layout.addWidget(button)
    items.setAccessibleName(name)
    items.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
    items.setTextElideMode(Qt.TextElideMode.ElideRight)
    # Two complete rows even when a standalone recording grows into a cohort.
    items.setMinimumHeight(2 * (items.fontMetrics().height() + 5 + items.frameWidth()))
    layout.addWidget(items)
    splitter.addWidget(section)
    return title


def _rows(
    box: W.QListWidget,
    entries: Sequence[tuple[str, str, str]],
    selected: str,
) -> None:
    """Update rows in place so selecting an ROI keeps both lists still."""
    with QSignalBlocker(box):
        while box.count() > len(entries):
            box.takeItem(box.count() - 1)
        for index, (key, label, tip) in enumerate(entries):
            if index < box.count():
                item = box.item(index)
            else:
                item = W.QListWidgetItem(box)
                # Leave room for a full protocol alongside the ROI families.
                item.setSizeHint(QSize(1, box.fontMetrics().height() + 5))
            if item.data(_ID) != key:
                item.setData(_ID, key)
            if item.text() != label:
                item.setText(label)
            if item.toolTip() != tip:
                item.setToolTip(tip)
            if key == selected and index != box.currentRow():
                box.setCurrentRow(index)


class Explorer(W.QWidget):
    """Keep windows and ROI families as parallel selections in one recording."""

    def __init__(self) -> None:
        super().__init__()
        self.setMinimumWidth(170)
        self._model: InspectorModel | None = None
        self._recording: str | None = None
        self.roi_items: dict[str, W.QTreeWidgetItem] = {}
        self._links: list[tuple[str, str | None]] = []
        layout = W.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        self.splitter = W.QSplitter(Qt.Orientation.Vertical)
        self.splitter.setChildrenCollapsible(False)
        layout.addWidget(self.splitter)
        self.recordings = W.QListWidget()
        self.windows = W.QListWidget()
        self.rois = W.QTreeWidget()
        self.rois.setHeaderHidden(True)
        self.rois.setUniformRowHeights(True)
        self.rois.setIndentation(16)
        self.recording_title = _section(self.splitter, self.recordings, "Recordings")
        self.window_title = _section(self.splitter, self.windows, "Windows")
        self.parent_button = W.QPushButton()
        self.assign_button = W.QPushButton("Assign subregions…")
        self.assign_button.setToolTip(
            "Review possible parent links across all recordings"
        )
        self.roi_title = _section(
            self.splitter, self.rois, "ROIs", self.assign_button, self.parent_button
        )
        self.roi_map = RoiMap()
        self.splitter.addWidget(self.roi_map)
        self.roi_map.picked.connect(self._pick_roi)
        self.recordings.currentItemChanged.connect(self._select)
        self.windows.currentItemChanged.connect(self._select)
        self.rois.currentItemChanged.connect(self._select)

    def _pick_roi(self, roi_id: str) -> None:
        # Also reveal a current item inside a collapsed branch.
        self._reveal(self.roi_items[roi_id])
        self.rois.setFocus(Qt.FocusReason.MouseFocusReason)

    def _select(self) -> None:
        model = self._model
        roi = self.rois.currentItem()
        if model is None or roi is None:
            return
        name = self.recordings.currentItem().data(_ID)
        if name != model.selection.recording_id:
            # Restore this recording's own window and ROI.
            model.select(recording_id=name)
        else:
            model.select(
                window_id=self.windows.currentItem().data(_ID),
                roi_id=roi.data(0, _ID),
            )

    def display(self, model: InspectorModel, style: PlotStyle) -> str:
        """Mirror the current selection and return a caption for the hidden explorer."""
        draft, s = model.draft, model.selection
        opening = model is not self._model
        self._model = model
        recordings = []
        for index, entry in enumerate(draft.recordings, 1):
            name = entry.recording.recording_id
            filename = entry.recording.source.filename
            # A folder import usually uses the filename stem as the ID.
            # Number its rows without creating a second recording identity.
            label = name
            if filename and Path(filename).stem != name:
                label += f" · {filename}"
            elif len(draft.recordings) > 1:
                label = f"{index}. {filename or name}"
            if not entry.include:
                label += " · excluded"
            details = [
                f"Recording ID · {name}",
                f"Source · {filename}" if filename else "",
                *(f"{k} · {v}" for k, v in entry.metadata),
                entry.reason,
                entry.notes,
            ]
            recordings.append((name, label, "\n".join(filter(None, details))))
        _rows(self.recordings, recordings, s.recording_id)
        self.recording_title.setText(f"Recordings   {len(recordings)}")
        self.roi_map.display(model, style)
        if opening:
            # Leave room for the longest protocol when switching recordings.
            multiple_windows = any(len(r.windows) > 1 for r in draft.recordings)
            self.splitter.setSizes(
                [
                    218 if len(recordings) > 1 else 60,
                    175 if multiple_windows else 60,
                    235,
                    220,
                ]
            )
        windows: list[tuple[str, str, str]] = []
        for window in draft.windows:
            label = window.window_id
            if window.condition and window.condition != label:
                label += f" · {window.condition}"
            if not window.include:
                label += " · excluded"
            start = time_text(window.start_s, model.time_unit)
            end = time_text(window.end_s, model.time_unit)
            label += f"   {start} to {end}"
            tip = "\n".join(filter(None, (label, window.reason, window.notes)))
            windows.append((window.window_id, label, tip))
        _rows(self.windows, windows, s.window_id)
        self.window_title.setText(f"Windows   {len(windows)}")
        with QSignalBlocker(self.rois):
            self._families(model, opening or self._recording != s.recording_id)
        self._recording = s.recording_id
        return (
            f"{s.recording_id}  ·  {self.windows.currentItem().text()}  ·  "
            f"ROI {self.roi_items[s.roi_id].text(0)}"
        )

    def _families(self, model: InspectorModel, rebuild: bool) -> None:
        draft, s = model.draft, model.selection
        rois = roi_tree_order(draft.current.rois)
        links = [(r.roi_id, r.parent_id) for r in rois]
        if rebuild or self._links != links:
            self._links = links
            self.rois.clear()
            self.roi_items.clear()
            for roi in rois:
                parent = (
                    self.roi_items[roi.parent_id]
                    if roi.parent_id
                    else self.rois.invisibleRootItem()
                )
                self.roi_items[roi.roi_id] = W.QTreeWidgetItem(parent)
                self.roi_items[roi.roi_id].setData(0, _ID, roi.roi_id)
        top = self.rois.topLevelItemCount()
        children = len(rois) - top
        pending = draft.current.pending_roi_parents
        warning = pending.get(s.roi_id)
        self.parent_button.setVisible(len(rois) > 1)
        self.parent_button.setText("Review ROI parent…" if warning else "ROI parent…")
        tip = f"Choose or clear the parent of {s.roi_id} for all windows."
        self.parent_button.setToolTip(
            f"{warning}. Assign a parent or exclude {s.roi_id}." if warning else tip
        )
        count = str(top)
        if pending:
            count = f"{len(rois)} · {len(pending)} pending"
        elif children:
            noun = "child" if children == 1 else "children"
            count += f" top level · {children} {noun}"
        self.roi_title.setText(f"ROIs   {count}")
        local = {
            row.roi_id: row
            for row in draft.current.window_rois
            if row.window_id == s.window_id
        }
        for roi in rois:
            item = self.roi_items[roi.roi_id]
            label = roi.roi_id
            if roi.roi_id in pending:
                label += " · check parent"
            if roi.label and roi.label != roi.roi_id:
                label += f" · {roi.label}"
            decision = local.get(roi.roi_id)
            if not roi.include:
                label += " · excluded throughout"
            elif decision and not decision.include:
                label += f" · excluded in {s.window_id}"
            details = [label, roi.reason, roi.notes]
            if reason := pending.get(roi.roi_id):
                details.append(f"{reason}. No features until you assign a parent.")
            if decision:
                details.extend(
                    f"{s.window_id} · {value}"
                    for value in (decision.reason, decision.notes)
                    if value
                )
            tip = "\n".join(filter(None, details))
            if item.text(0) != label:
                item.setText(0, label)
            if item.toolTip(0) != tip:
                item.setToolTip(0, tip)
        selected = self.roi_items[s.roi_id]
        if self.rois.currentItem() is not selected:
            self._reveal(selected)

    def _reveal(self, selected: W.QTreeWidgetItem) -> None:
        parent_item = selected.parent()
        while parent_item:
            parent_item.setExpanded(True)
            parent_item = parent_item.parent()
        self.rois.setCurrentItem(selected)
        self.rois.scrollToItem(selected)
