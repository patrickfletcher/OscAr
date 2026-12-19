"""Navigate a project without changing measurements or curation decisions."""

from collections.abc import Sequence

from PySide6 import QtWidgets as W
from PySide6.QtCore import QSignalBlocker, QSize, Qt

from .model import InspectorModel, roi_tree_order
from .preferences import time_text

_ID = Qt.ItemDataRole.UserRole


def _section(
    splitter: W.QSplitter, items: W.QListWidget | W.QTreeWidget, name: str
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
    items.setAccessibleName(name)
    items.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
    items.setTextElideMode(Qt.TextElideMode.ElideRight)
    items.setMinimumHeight(2 * items.fontMetrics().height() + 8)
    layout.addWidget(items)
    splitter.addWidget(section)
    return title


def _rows(
    box: W.QListWidget,
    entries: Sequence[tuple[str | None, str, str]],
    selected: str | None,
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
        self.roi_title = _section(self.splitter, self.rois, "ROIs")
        self.readouts = W.QComboBox()
        self.readouts.setSizeAdjustPolicy(
            W.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon
        )
        self.readouts.setAccessibleName("Readout")
        self.readouts.setMinimumContentsLength(5)
        row = W.QHBoxLayout()
        row.addWidget(W.QLabel("Readout"))
        row.addWidget(self.readouts, 1)
        layout.addLayout(row)
        self.recordings.currentItemChanged.connect(self._select)
        self.windows.currentItemChanged.connect(self._select)
        self.rois.currentItemChanged.connect(self._select)
        self.readouts.currentIndexChanged.connect(self._select)

    def _select(self) -> None:
        model = self._model
        roi = self.rois.currentItem()
        if model is None or roi is None:
            return
        name = self.recordings.currentItem().data(_ID)
        if name != model.selection.recording_id:
            # Restore this recording's own window, ROI and readout.
            model.select(recording_id=name)
        else:
            model.select(
                window_id=self.windows.currentItem().data(_ID),
                roi_id=roi.data(0, _ID),
                readout=self.readouts.currentData(),
            )

    def display(self, model: InspectorModel) -> str:
        """Mirror the current selection and return a caption for the hidden explorer."""
        draft, s = model.draft, model.selection
        opening = model is not self._model
        self._model = model
        recordings = []
        for entry in draft.recordings:
            name = entry.recording.recording_id
            label = name if entry.include else f"{name} · excluded"
            details = [label, *(f"{k} · {v}" for k, v in entry.metadata), entry.reason]
            recordings.append((name, label, "\n".join(filter(None, details))))
        _rows(self.recordings, recordings, s.recording_id)
        self.recording_title.setText(f"Recordings   {len(recordings)}")
        if opening:
            # A file opened on its own needs only one row for its name.
            self.splitter.setSizes([218 if len(recordings) > 1 else 60, 175, 235])
        windows: list[tuple[str | None, str, str]] = [
            (None, "Full recording", "Measure the whole recording as one interval")
        ]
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
        self.window_title.setText(f"Windows   {len(draft.windows)}")
        with QSignalBlocker(self.rois):
            self._families(model, opening or self._recording != s.recording_id)
        self._recording = s.recording_id
        with QSignalBlocker(self.readouts):
            if opening:
                self.readouts.clear()
                for spec in draft.readouts:
                    self.readouts.addItem(spec.label, spec.key)
            self.readouts.setCurrentIndex(self.readouts.findData(s.readout))
            self.readouts.setToolTip(self.readouts.currentText())
        return (
            f"{s.recording_id}  ·  {self.windows.currentItem().text()}  ·  "
            f"ROI {self.roi_items[s.roi_id].text(0)}  ·  {self.readouts.currentText()}"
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
            self.rois.expandAll()
        top = self.rois.topLevelItemCount()
        children = len(rois) - top
        self.roi_title.setText(
            f"ROIs   {top} top level · {children} children"
            if children
            else f"ROIs   {top}"
        )
        local = {
            row.roi_id: row.reason
            for row in draft.current.window_rois
            if row.window_id == s.window_id and not row.include
        }
        for roi in rois:
            item = self.roi_items[roi.roi_id]
            label = roi.roi_id
            if roi.label and roi.label != roi.roi_id:
                label += f" · {roi.label}"
            if not roi.include:
                label += " · excluded"
            elif roi.roi_id in local:
                label += f" · excluded in {s.window_id}"
            tip = "\n".join(
                filter(None, (label, roi.reason, local.get(roi.roi_id), roi.notes))
            )
            if item.text(0) != label:
                item.setText(0, label)
            if item.toolTip(0) != tip:
                item.setToolTip(0, tip)
        selected = self.roi_items[s.roi_id]
        if self.rois.currentItem() is not selected:
            parent_item = selected.parent()
            while parent_item:
                parent_item.setExpanded(True)
                parent_item = parent_item.parent()
            self.rois.setCurrentItem(selected)
            self.rois.scrollToItem(selected)
