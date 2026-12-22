"""Plan a single gesture on the recording clock before committing any bounds."""

from dataclasses import replace

from oscarkit import Draft
from oscarkit.model import Window


def with_marks(draft: Draft, window: Window) -> Window:
    """Record a crossing on the window. Preserve the original marks."""
    crossed = any(
        window.start_s < m.time_s < window.end_s for m in draft.recording.marks
    )
    return replace(window, allow_mark_crossing=crossed)


def resize(
    draft: Draft, window: Window, start: float, end: float
) -> tuple[Window, ...]:
    """Push a neighbor only on contact. Trimming inward still makes a gap."""
    clock = draft.recording.timebase
    span = clock.index_range(start, end)
    times = clock.time_s
    windows = draft.windows
    index = windows.index(window)
    edits = [with_marks(draft, replace(window, start_s=start, end_s=end))]
    # A saved pair can overlap between samples. Leave the other edge exact.
    if index and start < window.start_s:
        left = windows[index - 1]
        if start < left.end_s or times[span.start] <= left.end_s:
            if not span.start or times[span.start - 1] < left.start_s:
                raise ValueError(f"Keep at least one sample in {left.window_id}.")
            stop = float(times[span.start - 1])
            # A singleton needs positive duration, as in the initial windows.
            if stop == left.start_s:
                stop = (stop + start) / 2
            edits.append(with_marks(draft, replace(left, end_s=stop)))
    if index + 1 < len(windows) and end > window.end_s:
        right = windows[index + 1]
        if end > right.start_s or times[span.stop - 1] >= right.start_s:
            if span.stop == len(times) or times[span.stop] > right.end_s:
                raise ValueError(f"Keep at least one sample in {right.window_id}.")
            first = float(times[span.stop])
            if first == right.end_s:
                first = (end + first) / 2
            edits.append(with_marks(draft, replace(right, start_s=first)))
    return tuple(edits)
