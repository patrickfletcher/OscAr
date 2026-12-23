"""Choose the measured channels once, while keeping the full source recordings."""

from dataclasses import dataclass

from PySide6 import QtWidgets as W
from PySide6.QtCore import QSignalBlocker, Qt

from oscarkit import Draft, Recording
from oscarkit.model import FromChannel, ReadoutSpec

from .dialogs import dialog_buttons


@dataclass(frozen=True, slots=True)
class _Channel:
    name: str
    units: str
    present: int
    reason: str
    readout: ReadoutSpec | None


def _channels(recordings: list[Recording]) -> list[_Channel]:
    """Match headings by name, including channels found only in later files."""
    files: dict[str, set[int]] = {}
    units: dict[str, set[str]] = {}
    for i, recording in enumerate(recordings):
        for column in recording.columns:
            files.setdefault(column.channel, set()).add(i)
            units.setdefault(column.channel, set()).add(column.unit)
    channels = []
    for key, indices in files.items():
        known = units[key] - {"", "unknown"}
        reason = ""
        if len(indices) != len(recordings):
            missing = [
                rec.recording_id for i, rec in enumerate(recordings) if i not in indices
            ]
            reason = "Missing from " + ", ".join(missing)
        elif len(known) > 1:
            reason = "Different units across recordings"
        spec = (
            None
            if reason
            else ReadoutSpec(
                key=key,
                label=key,
                expr=FromChannel(key),
                unit=next(iter(known), "unknown"),
            )
        )
        channels.append(
            _Channel(key, ", ".join(sorted(units[key])), len(indices), reason, spec)
        )
    return channels


def start_project(
    parent: W.QWidget, recordings: list[Recording], project_id: str | None = None
) -> Draft | None:
    """Start in source order and keep the researcher's chosen readout order."""
    channels = _channels(recordings)
    selected = tuple(c.readout for c in channels if c.readout)
    if not selected:
        raise ValueError(
            "Choose recordings that share a channel with compatible units.\n"
            + "\n".join(f"{c.name} · {c.reason}" for c in channels)
        )
    if len(channels) > 1:
        dialog = W.QDialog(parent)
        try:
            selected = _choose(dialog, channels, len(recordings))
            if not selected:
                return None
        finally:
            dialog.deleteLater()
    return Draft.start(
        recordings[0],
        project_id=project_id,
        additional_recordings=tuple(recordings[1:]),
        readouts=selected,
    )


def _choose(
    dialog: W.QDialog, channels: list[_Channel], count: int
) -> tuple[ReadoutSpec, ...]:
    dialog.setWindowTitle("Choose readouts")
    layout = W.QVBoxLayout(dialog)
    hint = W.QLabel(
        "Check the channels to measure in every recording. Select a row to move it. "
        "The project keeps the other channels in the source data."
    )
    hint.setWordWrap(True)
    layout.addWidget(hint)
    table = W.QTableWidget(len(channels), 3)
    table.setHorizontalHeaderLabels(["Source channel", "Unit", "Recordings"])
    table.horizontalHeader().setSectionResizeMode(W.QHeaderView.ResizeMode.Stretch)
    table.verticalHeader().hide()
    table.setSelectionBehavior(W.QAbstractItemView.SelectionBehavior.SelectRows)
    table.setSelectionMode(W.QAbstractItemView.SelectionMode.SingleSelection)
    table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
    items: list[tuple[W.QTableWidgetItem, ReadoutSpec]] = []
    for row, channel in enumerate(channels):
        item = W.QTableWidgetItem(channel.name)
        if channel.readout:
            items.append((item, channel.readout))
            item.setCheckState(Qt.CheckState.Checked)
        else:
            item.setCheckState(Qt.CheckState.Unchecked)
            item.setFlags(Qt.ItemFlag.NoItemFlags)
        table.setItem(row, 0, item)
        table.setItem(row, 1, W.QTableWidgetItem(channel.units))
        coverage = W.QTableWidgetItem(f"{channel.present} of {count}")
        coverage.setToolTip(channel.reason)
        table.setItem(row, 2, coverage)
    layout.addWidget(table)
    controls = W.QHBoxLayout()
    layout.addLayout(controls)
    up = W.QPushButton("Move up")
    down = W.QPushButton("Move down")
    for button in (up, down):
        button.setAutoDefault(False)
        controls.addWidget(button)
    controls.addStretch()
    if len(items) < len(channels):
        reasons = W.QLabel(
            "Channels need compatible units and a column in every recording. "
            "Hover over the recording count for details."
        )
        reasons.setWordWrap(True)
        layout.addWidget(reasons)
    summary = W.QLabel()
    summary.setTextFormat(Qt.TextFormat.PlainText)
    summary.setWordWrap(True)
    layout.addWidget(summary)
    buttons = dialog_buttons(dialog)
    layout.addWidget(buttons)

    def selected() -> tuple[ReadoutSpec, ...]:
        return tuple(
            spec
            for item, spec in sorted(items, key=lambda pair: pair[0].row())
            if item.checkState() == Qt.CheckState.Checked
        )

    def move(delta: int) -> None:
        # Keep each checkbox, coverage explanation and channel identity together.
        row = table.currentRow()
        with QSignalBlocker(table):
            for column in range(table.columnCount()):
                source = table.takeItem(row, column)
                other = table.takeItem(row + delta, column)
                table.setItem(row, column, other)
                table.setItem(row + delta, column, source)
            table.setCurrentCell(row + delta, 0)
        update()

    def update() -> None:
        row = table.currentRow()
        allowed = any(item.row() == row for item, _ in items)
        up.setEnabled(allowed and row > 0)
        down.setEnabled(allowed and row < len(channels) - 1)
        choices = selected()
        n = len(choices)
        buttons.button(W.QDialogButtonBox.StandardButton.Ok).setEnabled(n > 0)
        if not n:
            summary.setText("Choose at least one readout.")
        elif n == 2:
            summary.setText(
                f"Overlay · Left (blue)  {choices[0].label}     "
                f"Right (red)  {choices[1].label}"
            )
        else:
            summary.setText(f"{n} selected · Choose two readouts to use Overlay.")

    up.clicked.connect(lambda: move(-1))
    down.clicked.connect(lambda: move(1))
    table.setCurrentItem(items[0][0])
    table.currentCellChanged.connect(update)
    table.itemChanged.connect(update)
    update()
    dialog.resize(520, min(540, 235 + 35 * len(channels)))
    return selected() if dialog.exec() == W.QDialog.DialogCode.Accepted else ()
