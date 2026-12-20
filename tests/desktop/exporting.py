"""Exercise the queued delivery that closes an export on the main thread."""

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from oscarkit.desktop import Inspector


def finish_export(view: "Inspector") -> None:
    """Wait for one pending export, including its GUI updates."""
    from PySide6.QtCore import QEventLoop, QTimer

    if view.exporter.busy:
        loop = QEventLoop()
        timeout = QTimer(loop)
        timeout.setSingleShot(True)
        timeout.timeout.connect(loop.quit)
        view.exporter.finished.connect(loop.quit)
        timeout.start(15000)
        loop.exec()
        view.exporter.finished.disconnect(loop.quit)
        timeout.stop()
    assert not view.exporter.busy
