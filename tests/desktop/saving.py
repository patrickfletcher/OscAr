"""Accept the real save review on the next Qt event turn."""

from PySide6 import QtWidgets as W
from PySide6.QtCore import QTimer

from oscarkit.desktop.save import SaveDialog


def confirm_save() -> None:
    def accept() -> None:
        dialog = W.QApplication.activeModalWidget()
        assert isinstance(dialog, SaveDialog)
        dialog.buttons.button(W.QDialogButtonBox.StandardButton.Save).click()

    QTimer.singleShot(0, accept)
