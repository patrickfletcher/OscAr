"""Keep requested measurements available and bound reuse across trace edits."""

from collections import OrderedDict
from dataclasses import replace

from oscarkit import ProjectMeasurement, RequestKey
from oscarkit.model import SourceInfo
from oscarkit.settings import ReadoutSettings


def _array_bytes(item: ProjectMeasurement) -> int:
    """Count retained sample and spectral buffers without copying or walking events."""
    total = 0
    if obs := item.observation:
        total += obs.time_s.nbytes + obs.values.nbytes + obs.excluded.nbytes
    if result := item.result:
        baseline = result.baseline
        fitted = baseline.fitted
        if fitted is not None:
            total += fitted.nbytes
        total += baseline.corrected.nbytes + result.prepared.values.nbytes
        total += result.spectrum.frequency_hz.nbytes + result.spectrum.psd.nbytes
    return total


class TraceCache:
    """Protect live requests and keep a bounded history of recently used results.

    The count limits small observations and their Python records. The byte
    budget also accounts for long traces and zero-padded spectra. Neither
    limit applies to measurements needed for the current display.
    """

    def __init__(
        self, *, max_recent: int = 32, max_array_bytes: int = 16 * 1024 * 1024
    ) -> None:
        if max_recent < 0 or max_array_bytes < 0:
            raise ValueError("Cache limits must be nonnegative.")
        self._max_recent = max_recent
        self._max_array_bytes = max_array_bytes
        self._active: dict[RequestKey, ProjectMeasurement | None] = {}
        self._recent: OrderedDict[RequestKey, tuple[ProjectMeasurement, int]] = (
            OrderedDict()
        )
        self._bytes = 0

    def __len__(self) -> int:
        """Count retained measurements, excluding pending requests."""
        return len(self._recent) + sum(m is not None for m in self._active.values())

    def _take(self, key: RequestKey) -> ProjectMeasurement | None:
        if entry := self._recent.pop(key, None):
            item, size = entry
            self._bytes -= size
            return item
        return None

    def retain(self, keys: tuple[RequestKey, ...]) -> None:
        """Promote the entire new selection before making room for the old one."""
        previous = self._active
        self._active = dict.fromkeys(keys)
        for key in self._active:
            self._active[key] = previous.pop(key, None) or self._take(key)
        # The selected readouts come first in request order. Retire them
        # last so they survive even when the comparison set exceeds capacity.
        for key, item in reversed(previous.items()):
            if item is not None:
                self.store(key, item)

    def store(self, key: RequestKey, item: ProjectMeasurement) -> None:
        """Keep late completions for undo without displacing a live result."""
        if key in self._active:
            self._active[key] = item
            return
        self._take(key)
        size = _array_bytes(item)
        if not self._max_recent or size > self._max_array_bytes:
            return
        self._recent[key] = item, size
        self._bytes += size
        while (
            len(self._recent) > self._max_recent or self._bytes > self._max_array_bytes
        ):
            _, (_, removed) = self._recent.popitem(last=False)
            self._bytes -= removed

    def lookup(
        self, key: RequestKey, source: SourceInfo, settings: ReadoutSettings
    ) -> ProjectMeasurement | None:
        """Reuse current numerical work only with matching provenance and notes."""
        item = self._active.get(key)
        if item is None:
            return None
        if item.observation is not None and item.observation.source != source:
            return None
        # Preset names and section notes are outside numerical identity.
        # A canceled preview must never supply them to a later export.
        result = item.result
        if result is not None and (
            result.settings.section_notes != settings.section_notes
            or result.settings.based_on != settings.based_on
        ):
            support = replace(result.support, settings=settings)
            annotated = replace(
                result,
                prepared=replace(result.prepared, support=support),
                peak=replace(result.peak, settings=settings),
                plateau=replace(result.plateau, settings=settings),
            )
            item = replace(item, result=annotated)
            self._active[key] = item
        return item
