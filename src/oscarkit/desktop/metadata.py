"""Edit recording metadata without mixing experimental inputs with counts."""

from collections.abc import Iterable
from typing import override

from PySide6 import QtWidgets as W
from PySide6.QtCore import QModelIndex, QPersistentModelIndex, QStringListModel, Qt

from oscarkit import Draft, ProjectError

from .cohort import protocol_text

PROTOCOL_HELP = (
    "OscarKit builds the protocol from window conditions in time order. "
    "Edit Condition on Traces. Group by Protocol on Cohort to compare sequences. "
    "Excluded windows keep their place."
)


class TermEdit(W.QLineEdit):
    """Offer existing values without replacing typed text while browsing."""

    def __init__(self, parent: W.QWidget | None = None) -> None:
        super().__init__(parent)
        self._terms = QStringListModel(self)
        self.suggestions = W.QCompleter(self._terms, self)
        self.suggestions.setCaseSensitivity(Qt.CaseSensitivity.CaseInsensitive)
        # QLineEdit.setCompleter also copies highlighted rows while browsing.
        # Connect activation alone so Escape leaves the typed prefix intact.
        self.suggestions.setWidget(self)
        self.suggestions.activated.connect(self.setText)
        self.textEdited.connect(self._suggest)

    def suggest_terms(self, terms: Iterable[str]) -> None:
        """Use exact nonblank choices from the same field."""
        values = sorted(
            {t for t in terms if t.strip()}, key=lambda t: (t.casefold(), t)
        )
        if self._terms.stringList() != values:
            self._terms.setStringList(values)

    def suggest_conditions(self, draft: Draft) -> None:
        """Reuse conditions across recordings, including excluded exposures."""
        self.suggest_terms(w.condition for r in draft.recordings for w in r.windows)

    def _suggest(self, prefix: str) -> None:
        self.suggestions.setCompletionPrefix(prefix)
        if prefix:
            self.suggestions.complete()
        elif (popup := self.suggestions.popup()) is not None:
            popup.hide()


class _CellEditor(W.QStyledItemDelegate):
    @override
    def createEditor(
        self,
        parent: W.QWidget,
        option: W.QStyleOptionViewItem,
        index: QModelIndex | QPersistentModelIndex,
    ) -> W.QLineEdit:
        editor = TermEdit(parent)
        model = index.model()
        assert model is not None
        editor.suggest_terms(
            (
                model.index(row, index.column()).data()
                for row in range(model.rowCount())
                if row != index.row()
            ),
        )
        # Hiding the popup can commit the typed prefix before Qt delivers
        # the choice. Apply the exact value to the cell that opened it.
        cell = QPersistentModelIndex(index)
        editor.suggestions.activated.connect(lambda text: model.setData(cell, text))
        return editor


class _Grid(W.QTableWidget):
    """Keep the protocol selectable while Tab visits only editable columns."""

    @override
    def moveCursor(
        self,
        cursorAction: W.QAbstractItemView.CursorAction,
        modifiers: Qt.KeyboardModifier,
    ) -> QModelIndex:
        target = super().moveCursor(cursorAction, modifiers)
        action = W.QAbstractItemView.CursorAction
        if target.column() == 0 and cursorAction in (
            action.MoveNext,
            action.MovePrevious,
        ):
            columns = [
                j for j in range(1, self.columnCount()) if not self.isColumnHidden(j)
            ]
            if columns:
                if cursorAction == action.MoveNext:
                    return self.model().index(target.row(), columns[0])
                previous = (target.row() - 1) % self.rowCount()
                return self.model().index(previous, columns[-1])
        return target


class MetadataDialog(W.QDialog):
    """Stage a grid of text values by stable recording ID and field name."""

    def __init__(self, parent: W.QWidget, draft: Draft) -> None:
        super().__init__(parent)
        self.setWindowTitle("Recording metadata")
        self.resize(840, 480)
        self._draft = draft
        self.changed: Draft | None = None
        self._fields = list(draft.metadata_fields)
        self._ids = [r.recording.recording_id for r in draft.recordings]
        self._row = self._ids.index(draft.recording.recording_id)
        layout = W.QVBoxLayout(self)
        hint = W.QLabel(
            "Protocol shows window conditions in time order. "
            "Change them on Traces. Use Group by on Cohort to compare protocols."
        )
        hint.setWordWrap(True)
        layout.addWidget(hint)
        toolbar = W.QHBoxLayout()
        self.name = W.QLineEdit()
        self.name.setPlaceholderText("New column name, e.g. donor_id")
        self.name.setAccessibleName("New column name")
        self.name.returnPressed.connect(self._add)
        toolbar.addWidget(self.name, 1)
        self.add = W.QPushButton("Add column")
        self.add.clicked.connect(self._add)
        toolbar.addWidget(self.add)
        self.remove = W.QPushButton("Remove column…")
        self.remove.clicked.connect(self._remove)
        toolbar.addWidget(self.remove)
        layout.addLayout(toolbar)
        self.empty = W.QLabel(
            "Add a column for a donor ID, batch or treatment group.\n"
            "Use letters, numbers and underscores. Start with a letter or underscore."
        )
        self.empty.setAlignment(Qt.AlignmentFlag.AlignCenter)
        layout.addWidget(self.empty)
        self.table = _Grid(len(self._ids), len(self._fields) + 1)
        table = self.table
        table.setAccessibleName("Metadata by recording")
        table.setVerticalHeaderLabels(self._ids)
        header = W.QTableWidgetItem("Protocol")
        header.setToolTip(PROTOCOL_HELP)
        table.setHorizontalHeaderItem(0, header)
        for j, field in enumerate(self._fields, start=1):
            self._field_header(j, field)
        table.setItemDelegate(_CellEditor(table))
        table.setSelectionMode(W.QAbstractItemView.SelectionMode.SingleSelection)
        table.setAlternatingRowColors(True)
        table.verticalHeader().setDefaultSectionSize(table.fontMetrics().height() + 11)
        table.horizontalHeader().setDefaultSectionSize(122)
        table.horizontalHeader().setStretchLastSection(True)
        table.setColumnWidth(0, 266)
        table.setHorizontalScrollMode(W.QAbstractItemView.ScrollMode.ScrollPerPixel)
        table.currentCellChanged.connect(
            lambda _i, column: self.remove.setEnabled(column > 0)
        )
        for i, entry in enumerate(draft.recordings):
            sequence, details = protocol_text(entry.windows)
            protocol = W.QTableWidgetItem(sequence)
            protocol.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable)
            protocol.setToolTip(details)
            table.setItem(i, 0, protocol)
            values = dict(entry.metadata)
            for j, field in enumerate(self._fields, start=1):
                table.setItem(i, j, W.QTableWidgetItem(values.get(field, "")))
        layout.addWidget(table, 1)
        self.help = W.QLabel(
            "Type to see earlier values in this column. Choose one or keep typing. "
            "Tab moves to the next cell. Leave unknown values blank."
        )
        self.help.setWordWrap(True)
        layout.addWidget(self.help)
        self.buttons = W.QDialogButtonBox(
            W.QDialogButtonBox.StandardButton.Apply
            | W.QDialogButtonBox.StandardButton.Cancel
        )
        self.apply = self.buttons.button(W.QDialogButtonBox.StandardButton.Apply)
        self.apply.setText("Apply to draft")
        self.apply.clicked.connect(self.accept)
        self.add.setEnabled(False)
        self.name.textChanged.connect(self._typing_name)
        self.buttons.rejected.connect(self.reject)
        layout.addWidget(self.buttons)
        for button in self.findChildren(W.QPushButton):
            button.setAutoDefault(False)
        self._select_column(1 if self._fields else None)

    def _field_header(self, column: int, field: str) -> None:
        label = f"metadata.{field}" if field == "Protocol" else field
        self.table.setHorizontalHeaderItem(column, W.QTableWidgetItem(label))

    def _typing_name(self, text: str) -> None:
        self.add.setEnabled(bool(text.strip()))
        self.apply.setEnabled(not text.strip())

    def _select_column(self, column: int | None) -> None:
        self.empty.setVisible(column is None)
        self.help.setVisible(column is not None)
        self.remove.setEnabled(column is not None)
        if column is None:
            self.table.setCurrentCell(self._row, 0)
            self.name.setFocus()
        else:
            self.table.setCurrentCell(self._row, column)
            self.table.setFocus()

    def _add(self) -> None:
        field = self.name.text().strip()
        if not field.isidentifier():
            W.QMessageBox.warning(
                self,
                "Column name",
                "Use letters, numbers and underscores. "
                "Start with a letter or underscore.",
            )
            self.name.setFocus()
            return
        self._row = (
            max(0, self.table.currentRow()) if self.table.isVisible() else self._row
        )
        if field in self._fields:
            column = self._fields.index(field) + 1
            if not self.table.isColumnHidden(column):
                W.QMessageBox.information(
                    self, "Column name", f"{field} already exists."
                )
            self.table.showColumn(column)
        else:
            column = len(self._fields) + 1
            self._fields.append(field)
            self.table.insertColumn(column)
            self._field_header(column, field)
            for row in range(len(self._ids)):
                self.table.setItem(row, column, W.QTableWidgetItem(""))
        self.name.clear()
        self._select_column(column)

    def _columns(self) -> dict[str, int]:
        return {
            k: j
            for j, k in enumerate(self._fields, start=1)
            if not self.table.isColumnHidden(j)
        }

    def _value(self, row: int, column: int) -> str:
        item = self.table.item(row, column)
        assert item is not None
        return item.text()

    def _remove(self) -> None:
        column = self.table.currentColumn()
        if column < 1:
            return
        field = self._fields[column - 1]
        count = sum(bool(self._value(i, column)) for i in range(len(self._ids)))
        buttons = W.QMessageBox.StandardButton
        decision = W.QMessageBox.question(
            self,
            "Remove metadata column",
            f"Remove {field} from every recording?\n"
            f"This removes {count} filled cells when you apply the changes.",
            buttons.Yes | buttons.No,
            buttons.No,
        )
        if decision == buttons.Yes:
            self._row = self.table.currentRow()
            # Re-adding the same name before Apply restores its pending values.
            self.table.hideColumn(column)
            self._select_column(next(iter(self._columns().values()), None))

    @override
    def accept(self) -> None:
        """Validate the entire edit and keep the dialog open on error."""
        self.table.setFocus()
        original = self._draft.metadata_fields
        columns = self._columns()
        try:
            self.changed = self._draft.edit_metadata(
                {
                    name: {k: self._value(i, j) for k, j in columns.items()}
                    for i, name in enumerate(self._ids)
                },
                add_fields=tuple(k for k in columns if k not in original),
                remove_fields=tuple(k for k in original if k not in columns),
            )
        except ProjectError as exc:
            W.QMessageBox.warning(self, "Check recording metadata", str(exc))
            return
        super().accept()
