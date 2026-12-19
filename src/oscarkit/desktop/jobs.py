"""Run one immutable measurement at a time. Queue only what the view needs."""

from collections import deque
from typing import override

from PySide6.QtCore import QObject, QRunnable, Qt, QThreadPool, Signal, Slot

from oscarkit import ProjectMeasurement

from .model import Receiver, Request


class _Signals(QObject):
    result = Signal(object, object)


class _Job(QRunnable):
    def __init__(self, request: Request, signals: _Signals) -> None:
        super().__init__()
        self.request = request
        self.signals = signals

    @override
    def run(self) -> None:
        """Deliver even an unexpected failure so the next request can run."""
        try:
            measured = self.request.measure()
        except Exception as exc:
            measured = ProjectMeasurement(
                key=self.request.key.observation,
                observation=None,
                scopes=(),
                result=None,
                diagnostic=f"{type(exc).__name__}: {exc}",
            )
        self.signals.result.emit(self.request, measured)


class BackgroundCompute(QObject):
    """Deliver completed measurements on the GUI thread through a queued signal."""

    def __init__(self, parent: QObject) -> None:
        super().__init__(parent)
        self._pool = QThreadPool(self)
        self._pool.setMaxThreadCount(1)
        self._signals = _Signals()
        self._signals.result.connect(self._received, Qt.ConnectionType.QueuedConnection)
        self._queue: deque[tuple[Request, Receiver]] = deque()
        self._active: tuple[Request, Receiver] | None = None

    @property
    def busy(self) -> bool:
        """Include an outstanding delivery even after the worker returns."""
        return self._active is not None

    def submit(self, requests: tuple[Request, ...], accept: Receiver) -> None:
        """Replace pending work. An old session keeps its own receiver."""
        self._queue.clear()
        for request in requests:
            if self._active:
                running, receiver = self._active
                if (
                    receiver == accept
                    and running.key == request.key
                    and running.draft.recording.source == request.draft.recording.source
                ):
                    continue
            self._queue.append((request, accept))
        self._start()

    def _start(self) -> None:
        if not self.busy and self._queue:
            self._active = self._queue.popleft()
            self._pool.start(_Job(self._active[0], self._signals))

    @Slot(object, object)
    def _received(self, finished: Request, measured: ProjectMeasurement) -> None:
        if self._active and self._active[0] is finished:
            request, accept = self._active
            self._active = None
            accept(request.key, measured)
            self._start()

    def stop(self) -> None:
        """Drop outstanding work when the inspector closes."""
        self._queue.clear()
        # A delivery may already be queued on the GUI thread.
        self._active = None
        self._pool.waitForDone()
