"""Protect current results while retiring older selections, edits and previews."""

from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from oscarkit import Draft, ProjectMeasurement, Recording, RequestKey
from oscarkit.desktop.model import InspectorModel, Receiver, Request
from oscarkit.desktop.trace_cache import TraceCache
from oscarkit.settings import BaselineSettings, PolynomialFit, ReadoutSettings


def _draft(rois: int = 1) -> Draft:
    clock = np.arange(300.0)
    wave = np.sin(2 * np.pi * clock / 60)
    recording = Recording.from_arrays(
        clock,
        {"signal": {f"R{i}": 5 + i + wave for i in range(rois)}},
        recording_id="series",
    )
    return Draft.start(
        recording,
        ReadoutSettings(
            baseline=BaselineSettings(fit=PolynomialFit(), correction="subtract")
        ),
    )


def _entries(draft: Draft) -> list[tuple[RequestKey, ProjectMeasurement]]:
    return [
        (
            draft.request_key("W1", roi.roi_id, "signal"),
            draft.measure("W1", roi.roi_id, "signal"),
        )
        for roi in draft.current.rois
    ]


def test_promote_before_evicting_and_protect_all_requested_rows() -> None:
    draft = _draft(5)
    entries = _entries(draft)
    a, b, c, d, e = [key for key, _ in entries]
    cache = TraceCache(max_recent=1)

    def lookup(key: RequestKey) -> ProjectMeasurement | None:
        return cache.lookup(key, draft.recording.source, draft.settings_for("signal"))

    cache.retain((a, b, c))
    for key, item in entries[:3]:
        cache.store(key, item)
    # Late arrivals for other ROIs can replace only one another.
    cache.store(*entries[3])
    cache.store(*entries[4])
    assert len(cache) == 4
    for key, item in entries[:3]:
        assert lookup(key) is item

    # E needs to come out of history before retiring A and B. A was
    # the previous foreground, so it takes the single spot in history.
    cache.retain((e, c))
    assert lookup(e) is entries[4][1]
    assert lookup(c) is entries[2][1]
    assert lookup(a) is None
    cache.retain((a, b, c, d, e))
    assert lookup(a) is entries[0][1]
    assert lookup(b) is None
    assert lookup(d) is None
    assert lookup(e) is entries[4][1]


def test_array_budget_includes_spectrum_and_oversize_skips_history() -> None:
    draft = _draft(2)
    (a, first), (b, second) = _entries(draft)
    assert first.result is not None
    nfft = first.result.spectrum.nfft
    assert nfft
    # Five float64 buffers (time, signal, fit, corrected, detector input)
    # and one boolean mask per sample, plus both one-sided spectrum axes.
    size = 300 * (5 * 8 + 1) + (nfft // 2 + 1) * 2 * 8
    cache = TraceCache(max_array_bytes=size)
    cache.store(a, first)
    cache.store(a, first)
    assert len(cache) == 1
    cache.store(b, second)
    assert len(cache) == 1
    cache.retain((a, b))
    source, settings = draft.recording.source, draft.settings_for("signal")
    assert cache.lookup(a, source, settings) is None
    assert cache.lookup(b, source, settings) is second
    # Promoting a hit returns its entire byte allowance to history.
    cache.retain(())
    assert len(cache) == 1

    smaller = TraceCache(max_array_bytes=size - 1)
    smaller.retain((a,))
    smaller.store(a, first)
    assert smaller.lookup(a, source, settings) is first
    smaller.retain(())
    assert len(smaller) == 0
    # An oversized late result must leave a smaller exclusion intact.
    excluded = draft.exclude("W1", "R1", "Moved")
    key = excluded.request_key("W1", "R1", "signal")
    skip = excluded.measure("W1", "R1", "signal")
    smaller.store(key, skip)
    smaller.store(a, first)
    smaller.retain((a, key))
    assert smaller.lookup(a, source, settings) is None
    assert smaller.lookup(key, source, settings) is skip


def test_visible_comparisons_can_exceed_history_capacity() -> None:
    # All 40 top-level ROIs are needed at once, including the last peer.
    model = InspectorModel(_draft(40))
    active = model.current
    assert len(model.wanted()) == 40
    assert all(model.measurement("W1", f"R{i}", "signal") for i in range(40))
    model.show_traces(False)
    assert model.cached_count == 32
    assert model.current is None
    model.show_traces(True)
    assert model.current is active
    assert all(model.measurement("W1", f"R{i}", "signal") for i in range(40))


def test_preview_cancel_preserves_the_opening_measurement() -> None:
    draft = _draft()
    model = InspectorModel(draft)
    original = model.current
    assert original is not None
    settings = draft.settings_for("signal")
    for i in range(40):
        peak = replace(settings.peak, reversal_fraction=0.1 + i / 1000)
        candidate = draft.set_settings(replace(settings, peak=peak), readout="signal")
        model.preview_settings(candidate.settings_file)
    # The preview protects only the opening foreground in addition to
    # the current request and the 32 most recent measurements.
    assert model.cached_count == 34
    model.finish_settings(None)
    assert model.current is original
    assert model.cached_count == 33
    assert model.draft is draft


def test_eviction_requires_fresh_measurement_before_export(tmp_path: Path) -> None:
    class Manual:
        def submit(self, requests: tuple[Request, ...], accept: Receiver) -> None:
            self.pending = requests

    worker = Manual()
    model = InspectorModel(_draft(), compute=worker)
    (opening,) = worker.pending
    original = opening.measure()
    assert model.accept(opening.key, original)
    captured = model.export_request()
    for i in range(1, 41):
        model.trim(i, 299)
        (pending,) = worker.pending
        assert model.accept(pending.key, pending.measure())
    assert model.cached_count == 33
    for _ in range(40):
        model.undo()
    # The opening key was evicted. The worker has not yet run again.
    (request,) = worker.pending
    assert request.key == opening.key
    assert model.current is None
    with pytest.raises(ValueError, match="available"):
        model.export_request()
    assert not model.accept(pending.key, pending.measure())
    assert model.current is None
    assert model.accept(request.key, request.measure())
    recomputed = model.for_readout("signal")
    assert recomputed == original
    assert recomputed is not original
    # A previously dispatched export still owns its original result.
    before = captured.write(tmp_path / "before")
    after = model.export(tmp_path / "after")
    for name in ("features.csv", "events.csv", "cycles.csv", "segments.csv"):
        assert (before / name).read_bytes() == (after / name).read_bytes()
