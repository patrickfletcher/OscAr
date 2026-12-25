"""Explore two features per observation without changing the table's columns."""

from functools import partial

from PySide6 import QtWidgets as W
from PySide6.QtCore import QPoint, QSignalBlocker, Qt, Signal

from .feature_pairs import MATCHES, OMISSIONS, Axes, Group
from .feature_sets import CROSSINGS, Feature
from .feature_table import FEATURES, FeatureTable
from .observation_plot import ObservationPicker, choices
from .results_model import ResultRow, Rows, contributors
from .scatter import Scatter


class Relationship(W.QWidget):
    """Share the browser header, the visible rows and the selected observation."""

    chosen = Signal(object)
    changed = Signal()
    show_counts = Signal(object)

    def __init__(self) -> None:
        super().__init__()
        self.rows: Rows = ()
        self.axes = Axes()
        self.controls = W.QWidget()
        options = W.QHBoxLayout(self.controls)
        options.setContentsMargins(0, 0, 0, 0)
        self.x_axis = W.QComboBox()
        self.y_axis = W.QComboBox()
        for axis, box in (("X", self.x_axis), ("Y", self.y_axis)):
            box.setAccessibleName(f"{axis} feature")
            box.setSizeAdjustPolicy(
                W.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon
            )
            for feature in FEATURES:
                box.addItem(feature.label, feature.column)
            options.addWidget(W.QLabel(axis))
            options.addWidget(box, 1)
            button = W.QPushButton(f"{axis} counts")
            button.setToolTip(f"Open Diagnostics for the {axis} feature")
            button.clicked.connect(partial(self._counts, box))
            options.addWidget(button)
            box.currentIndexChanged.connect(self._change)
        self.reset()

        layout = W.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        chart = W.QHBoxLayout()
        layout.addLayout(chart, 1)
        self.plot = Scatter()
        self.plot.chosen.connect(self.chosen)
        chart.addWidget(self.plot, 3)
        sidebar = W.QScrollArea()
        sidebar.setFrameShape(W.QFrame.Shape.NoFrame)
        sidebar.setWidgetResizable(True)
        panel = W.QWidget()
        sidebar.setWidget(panel)
        key = W.QVBoxLayout(panel)
        key.setContentsMargins(0, 0, 0, 0)
        key.setSpacing(3)
        chart.addWidget(sidebar, 1)
        self.summary = W.QLabel()
        self.summary.setTextFormat(Qt.TextFormat.PlainText)
        self.summary.setWordWrap(True)
        key.addWidget(self.summary)
        self.buttons: dict[Group, W.QPushButton] = {}
        for group in (*MATCHES, *OMISSIONS):
            button = W.QPushButton()
            button.clicked.connect(partial(self._choose, group))
            key.addWidget(button)
            self.buttons[group] = button
        self.note = W.QLabel()
        self.note.setWordWrap(True)
        key.addWidget(self.note)
        key.addStretch()
        selection = W.QHBoxLayout()
        layout.addLayout(selection)
        selection.addWidget(W.QLabel("Observation"))
        self.picker = ObservationPicker("Observation in relationship plot")
        self.picker.chosen.connect(self.chosen)
        selection.addWidget(self.picker, 1)
        selection.addWidget(
            W.QLabel("Large ring · selected row   Small rings · same ROI")
        )

    def _counts(self, box: W.QComboBox) -> None:
        self.show_counts.emit(FEATURES[box.currentIndex()])

    def _set_axes(self, axes: Axes) -> None:
        self.axes = axes
        with QSignalBlocker(self.x_axis), QSignalBlocker(self.y_axis):
            self.x_axis.setCurrentIndex(FEATURES.index(axes.x))
            self.y_axis.setCurrentIndex(FEATURES.index(axes.y))

    def _change(self) -> None:
        x, y = (
            FEATURES[self.x_axis.currentIndex()],
            FEATURES[self.y_axis.currentIndex()],
        )
        # Choosing the opposite feature swaps the axes in one step.
        self._set_axes(Axes(self.axes.y, self.axes.x) if x == y else Axes(x, y))
        self.changed.emit()

    def reset(self) -> None:
        """Start each project with timing on the spectral reference segment."""
        self._set_axes(Axes())

    def clear(self) -> None:
        """Drop even the rows that had no positions."""
        self.rows = ()
        self.picker.clear()
        self.plot.current = None
        self.plot.points.clear()
        self.plot.groups.clear()
        self.plot.update()

    def display(self, model: FeatureTable) -> None:
        """Use the filtered observations for counts and the full scales for axes."""
        self.rows = model.rows
        axes = self.axes
        for box in (self.x_axis, self.y_axis):
            for i, feature in enumerate(FEATURES):
                heading = model.definitions[feature]
                box.setItemText(i, heading.name)
                box.setItemData(i, heading.tooltip, Qt.ItemDataRole.ToolTipRole)
            box.setToolTip(model.definitions[FEATURES[box.currentIndex()]].tooltip)
        self.plot.display(model, axes)
        self.picker.display(self.rows, self.plot.label)
        both = self.plot.both
        ids = contributors(both, model.field)
        unit = f"{model.field} IDs" if model.field else "ROIs"
        text = (
            f"Both values · {len(both)}/{len(self.rows)} shown"
            f"\n{unit} with both · {ids.value}"
        )
        if missing := len(both) - len(ids.rows):
            text += f" · Missing IDs · {missing}"
        self.summary.setText(text)
        for group, button in self.buttons.items():
            n = len(self.plot.groups[group])
            button.setText(f"{group} · {n}")
            button.setVisible(n > 0)
            if group in MATCHES:
                button.setIcon(self.plot.icon(group))
        notes = []
        if self.plot.diagonal:
            notes.append("Dashed line · equal values.")
        if axes.reference and both:
            notes.append(
                "H1 matches the crossing frequency. H2 matches twice that frequency."
            )
            notes.append("Check the trace before excluding an observation.")
            if any(
                row.measurement and row.measurement.reference.guided for row in both
            ):
                notes.append(
                    "Spectrum-guided smoothing shares evidence with the spectral peak."
                )
        elif Feature.PERIOD in (axes.x, axes.y) and any(
            f in CROSSINGS for f in (axes.x, axes.y)
        ):
            notes.append(
                "Window intervals can pool segments. "
                "Use a reference interval for harmonic matches."
            )
        self.note.setText(" ".join(notes))

    def select(self, row: ResultRow) -> None:
        """Retain the exact key even for a row outside the plot."""
        self.picker.setCurrentIndex(self.rows.index(row))
        self.plot.current = row
        self.plot.update()

    def _choose(self, group: Group) -> None:
        button = self.buttons[group]
        menu = choices(
            button, self.plot.groups[group], self.plot.label, self.chosen.emit
        )
        menu.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        menu.popup(button.mapToGlobal(QPoint(0, button.height())))
