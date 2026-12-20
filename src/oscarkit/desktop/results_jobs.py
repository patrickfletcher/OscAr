"""Measure a requested subset of a saved revision without blocking navigation."""

from threading import Event
from time import monotonic
from typing import override

from PySide6.QtCore import QObject, QRunnable, Qt, QThreadPool, Signal, Slot

from oscarkit import Draft

from .results_model import Rows, Scope, observations


class _Signals(QObject):
    progress = Signal(object, int)
    finished = Signal(object, object, str)


class _Measure(QRunnable):
    def __init__(
        self, draft: Draft, scope: Scope, signals: _Signals, cancel: Event
    ) -> None:
        super().__init__()
        self.draft = draft
        self.scope = scope
        self.signals = signals
        self.cancel = cancel

    @override
    def run(self) -> None:
        """Cancel between observations. Only publish a complete table."""
        rows = []
        last = monotonic()
        try:
            for row in observations(self.draft, self.scope):
                if self.cancel.is_set():
                    return
                rows.append(row)
                if monotonic() - last >= 0.15:
                    self.signals.progress.emit(self.cancel, len(rows))
                    last = monotonic()
        except Exception as exc:
            self.signals.finished.emit(self.cancel, (), f"{type(exc).__name__}: {exc}")
        else:
            self.signals.finished.emit(self.cancel, tuple(rows), "")


class SavedResults(QObject):
    """Share compact rows between the views, independently of the trace cache."""

    ready = Signal()
    progress = Signal(int)
    failed = Signal(str)

    def __init__(self, parent: QObject) -> None:
        super().__init__(parent)
        self._pool = QThreadPool(self)
        self._pool.setMaxThreadCount(1)
        self._signals = _Signals()
        self._signals.progress.connect(
            self._progress, Qt.ConnectionType.QueuedConnection
        )
        self._signals.finished.connect(self._finish, Qt.ConnectionType.QueuedConnection)
        self._revision: str | None = None
        self._cache: dict[Scope, Rows] = {}
        self._active: tuple[Scope, Event] | None = None

    @property
    def busy(self) -> bool:
        """Include queued deliveries until the main thread accepts them."""
        return self._active is not None

    def _cancel(self) -> None:
        self._pool.clear()
        if self._active is not None:
            self._active[1].set()
            self._active = None

    def reset(self, revision: str | None = None) -> None:
        """Discard the previous project's results and reject late completions."""
        self._cancel()
        self._revision = revision
        self._cache.clear()

    def request(self, draft: Draft, scope: Scope) -> Rows | None:
        """Return cached rows or start work for the chosen saved inputs."""
        if draft.dirty or not draft.base_revision:
            raise ValueError("Save the project to inspect results.")
        if draft.base_revision != self._revision:
            self.reset(draft.base_revision)
        if self._active is not None:
            if self._active[0] == scope:
                return None
            self._cancel()
        if scope in self._cache:
            return self._cache[scope]
        token = Event()
        self._active = (scope, token)
        self._pool.start(_Measure(draft, scope, self._signals, token))
        return None

    @Slot(object, int)
    def _progress(self, token: Event, done: int) -> None:
        if self._active and self._active[1] is token:
            self.progress.emit(done)

    @Slot(object, object, str)
    def _finish(self, token: Event, rows: Rows, error: str) -> None:
        if self._active is None or self._active[1] is not token:
            return
        scope, _ = self._active
        self._active = None
        if error:
            self.failed.emit(error)
        else:
            self._cache[scope] = rows
            self.ready.emit()

    def stop(self) -> None:
        """Let the current observation finish before Qt disposes of the window."""
        self.reset()
        self._pool.waitForDone()
