"""Check the method contract's first four invariants on generated signals.

The invariants are in `.context/design/methods.md`, "Invariants for property
tests". The first two tests take their expected values from the contract's
window, segment, excluded-span and summary definitions, implemented here
independently of the code. The last two compare the code with itself after a
change that must not matter: new values for excluded samples, or an exact
affine map of the signal.
"""

import math
import statistics

import numpy as np
import pytest
from hypothesis import assume, event, example, given
from hypothesis import settings as hypothesis_settings
from hypothesis import strategies as st
from numpy.typing import NDArray

from oscarkit import Draft, OscarKitError, Recording, analyze, find_support
from oscarkit.errors import DataError
from oscarkit.model import Observation, Window, window_slice
from oscarkit.results import DetectorCycle, DetectorResult, Status
from oscarkit.settings import (
    BaselineSettings,
    DetectorInputSettings,
    PeakSettings,
    PlateauSettings,
    PolynomialFit,
    ReadoutSettings,
    SamplingSettings,
    SupportSettings,
)

type Floats = NDArray[np.float64]
type Span = tuple[int, int, float, float, bool]
type Cycles = list[DetectorCycle]
GENERATED = hypothesis_settings(max_examples=100, deadline=None)
# The gap limit is 1.5 sampling intervals of 1 s, so a 3 s step ends a segment.
STEPS = st.sampled_from([1.0, 1.0, 1.0, 1.0, 1.0, 3.0])


@st.composite
def clocks(draw: st.DrawFn) -> Floats:
    """Strictly increasing times with arbitrary steps and origins."""
    steps = draw(
        st.lists(
            st.floats(1e-3, 1e3, allow_nan=False, allow_infinity=False),
            max_size=30,
        )
    )
    origin = draw(st.floats(-1e6, 1e9, allow_nan=False, allow_infinity=False))
    times = origin + np.concatenate(([0.0], np.cumsum(steps)))
    assume(bool(np.all(np.diff(times) > 0)))
    return times


@st.composite
def bounds(draw: st.DrawFn, times: Floats) -> tuple[float, float]:
    """Two bounds on, or one floating-point step beside, recorded samples."""

    def bound() -> float:
        t = float(times[draw(st.integers(0, len(times) - 1))])
        side = draw(st.sampled_from([0.0, -math.inf, math.inf]))
        return t if side == 0 else float(np.nextafter(t, side))

    first, second = bound(), bound()
    return (first, second) if first <= second else (second, first)


def members(times: Floats, start: float, end: float) -> set[int]:
    return {int(i) for i in np.flatnonzero((start <= times) & (times <= end))}


@given(data=st.data(), times=clocks())
@GENERATED
def test_windows_select_the_closed_interval_and_never_share_a_sample(
    data: st.DataObject, times: Floats
) -> None:
    # Invariant 1: membership is start_s <= t <= end_s, compared exactly.
    windows = [data.draw(bounds(times)) for _ in range(2)]
    valid = []
    for start, end in windows:
        expected = members(times, start, end)
        ok = start < end and times[0] <= start and end <= times[-1] and bool(expected)
        valid.append(ok)
        if ok:
            selected = np.arange(len(times))[window_slice(times, start, end)]
            assert set(selected.tolist()) == expected
        else:
            with pytest.raises(DataError):
                window_slice(times, start, end)
    signal = {"signal": {"R1": np.zeros(len(times))}}
    recording = Recording.from_arrays(
        times, signal, recording_id="clock", sampling_interval_s=1.0
    )
    (a_start, a_end), (b_start, b_end) = windows
    try:
        # Supply the first interval at creation so only this pair competes
        # for samples. A default W1 would already cover the entire clock.
        a = Window(window_id="a", start_s=a_start, end_s=a_end)
        draft = Draft.start(recording, windows=(a,))
        draft.set_window(Window(window_id="b", start_s=b_start, end_s=b_end))
    except OscarKitError:
        accepted = False
    else:
        accepted = True
    shared = members(times, a_start, a_end) & members(times, b_start, b_end)
    assert accepted == (all(valid) and not shared)


@st.composite
def interrupted(draw: st.DrawFn) -> tuple[Observation, float]:
    """An integer pulse train with gaps, missing samples and excluded runs.

    Half the cases hold a bridgeable run in an uninterrupted stretch.
    """
    n = draw(st.integers(8, 48))
    steps = draw(st.lists(STEPS, min_size=n - 1, max_size=n - 1))
    period = draw(st.integers(3, 8))
    height = draw(st.integers(1, 6))
    noise = draw(st.lists(st.integers(-1, 1), min_size=n, max_size=n))
    pulses = height * ((np.arange(n) % period) < period / 2) + np.array(
        noise, dtype=float
    )
    values = pulses.copy()
    for i in draw(st.sets(st.integers(0, n - 1), max_size=3)):
        values[i] = np.nan
    excluded = np.zeros(n, dtype=bool)
    for start in draw(st.lists(st.integers(0, n - 1), max_size=3)):
        excluded[start : start + draw(st.integers(1, 3))] = True
    bridge = draw(st.sampled_from([0.0, 2.0, 3.0, 4.0]))
    if draw(st.booleans()):
        # One or two excluded samples inside an uninterrupted stretch, within
        # the bridge limit, so that cycles cross them.
        steps = [1.0] * (n - 1)
        width = draw(st.integers(1, 2))
        first = draw(st.integers(n // 3, n - n // 3 - width))
        left, right = first - 1, first + width
        excluded[[left, right]] = False
        excluded[first:right] = True
        values[[left, right]] = pulses[[left, right]]
        bridge = max(bridge, width + 1.0)
    times = np.concatenate(([0.0], np.cumsum(steps)))
    obs = Observation.from_arrays(
        times, values, sampling_interval_s=1.0, excluded=excluded
    )
    return obs, bridge


def bridged_pulses() -> tuple[Observation, float]:
    """Cycles of each detector cross the bridged run at 11 and 12 s.

    A peak cycle contains the run. The plateau's upward crossing falls inside
    it, so the two plateau cycles on either side each overlap part of it.
    """
    excluded = np.zeros(30, dtype=bool)
    excluded[[11, 12]] = True
    values = 4.0 * (np.arange(30) % 6 < 3)
    obs = Observation.from_arrays(
        np.arange(30.0), values, sampling_interval_s=1.0, excluded=excluded
    )
    return obs, 3.0


def reference_segments(obs: Observation, bridge: float) -> list[list[int]]:
    """Group retained samples as the method contract defines segments."""
    t, retained = obs.time_s, ~obs.excluded & np.isfinite(obs.values)
    segments: list[list[int]] = []
    previous = None
    for k in np.flatnonzero(retained).tolist():
        if previous is None:
            segments.append([k])
        else:
            between = range(previous + 1, k)
            steps_pass = all(t[m + 1] - t[m] <= 1.5 for m in range(previous, k))
            joined = steps_pass and (
                k == previous + 1
                or (
                    all(obs.excluded[m] for m in between)
                    and t[k] - t[previous] <= bridge + 6e-8
                )
            )
            if joined:
                segments[-1].append(k)
            else:
                segments.append([k])
        previous = k
    return segments


def reference_spans(obs: Observation, bridge: float) -> list[Span]:
    """List each maximal excluded run with its span and bridgeability."""
    t, n = obs.time_s, len(obs.time_s)
    retained = ~obs.excluded & np.isfinite(obs.values)
    spans = []
    i = 0
    while i < n:
        if not obs.excluded[i]:
            i += 1
            continue
        j = i
        while j + 1 < n and obs.excluded[j + 1]:
            j += 1
        left, right = max(i - 1, 0), min(j + 1, n - 1)
        bridgeable = (
            bridge > 0
            and i > 0
            and j < n - 1
            and bool(retained[left] and retained[right])
            and all(t[m + 1] - t[m] <= 1.5 for m in range(left, right))
            and t[right] - t[left] <= bridge + 6e-8
        )
        spans.append((i, j, float(t[left]), float(t[right]), bridgeable))
        i = j + 1
    return spans


def crosses(start: float, end: float, spans: list[Span]) -> bool:
    """Apply the contract's rule: start < span_end and end > span_start."""
    return any(
        start < span_end and end > span_start for *_, span_start, span_end, _ in spans
    )


def mean(values: list[float]) -> float | None:
    return math.fsum(values) / len(values) if values else None


def agrees(actual: object, expected: object) -> bool:
    if isinstance(actual, float) and isinstance(expected, float):
        return math.isclose(actual, expected, rel_tol=1e-12, abs_tol=1e-12)
    return actual == expected


def accepted_summaries(
    detector: str, accepted: Cycles, rejected: Cycles
) -> dict[str, object]:
    """Exported summaries, computed from the accepted cycles alone."""
    cycle = "trough_to_trough" if detector == "peak" else "cycle_up_to_up"
    amplitudes = [c.amplitude for c in accepted]
    return {
        f"{detector}_n_cycles": len(accepted),
        f"{detector}_n_rejected_cycles": len(rejected),
        f"{detector}_n_{cycle}": len(accepted),
        f"{detector}_{cycle}_mean_s": mean([c.end_s - c.start_s for c in accepted]),
        f"{detector}_amplitude_mean": mean(amplitudes),
        f"{detector}_amplitude_median": (
            statistics.median(amplitudes) if amplitudes else None
        ),
        f"{detector}_max_slope_mean": mean([c.max_slope for c in accepted]),
    }


@given(case=interrupted())
@example(case=bridged_pulses())
@GENERATED
def test_segments_partition_retained_samples_and_exclusions_stay_apart(
    case: tuple[Observation, float],
) -> None:
    # Invariant 2, with the segment, excluded-span, bridge and summary rules.
    obs, bridge = case
    settings = ReadoutSettings(
        sampling=SamplingSettings(bridge_max_s=bridge),
        support=SupportSettings(policy="all_segments"),
    )
    support = find_support(obs, settings)
    found = [
        [i for start, stop in segment.runs for i in range(start, stop)]
        for segment in support.segments
    ]
    assert found == reference_segments(obs, bridge)
    spans = reference_spans(obs, bridge)
    assert [
        (s.first_excluded, s.last_excluded, s.start_s, s.end_s, s.bridgeable)
        for s in support.excluded_spans
    ] == spans
    result = analyze(obs, settings)
    features = result.features()
    for detector in (result.peak, result.plateau):
        accepted = [c for s in detector.segments for c in s.cycles]
        rejected = [c for s in detector.segments for c in s.rejected_cycles]
        event(f"{detector.detector}: rejected cycles {bool(rejected)}")
        for cycle in accepted:
            assert cycle.status is Status.OK
            assert not crosses(cycle.start_s, cycle.end_s, spans)
        for cycle in rejected:
            assert cycle.status is Status.CROSSES_EXCLUSION
            assert crosses(cycle.start_s, cycle.end_s, spans)
        for segment in detector.segments:
            # A rejected cycle is kept, so a segment's cycle numbers leave no gap.
            kept = sorted(c.cycle for c in (*segment.cycles, *segment.rejected_cycles))
            assert kept == list(range(len(kept)))
        for state in (state for s in detector.segments for state in s.states):
            assert not crosses(state.start_s, state.end_s, spans)
        timing = [
            *detector.timing.intervals,
            *(i for s in detector.segments for i in s.timing.intervals),
        ]
        for interval in timing:
            if interval.status is Status.OK:
                assert interval.start_s is not None
                assert interval.end_s is not None
                assert not crosses(interval.start_s, interval.end_s, spans)
        if detector.analyzed_duration_s is not None:
            expected = accepted_summaries(detector.detector, accepted, rejected)
            differ = {
                k: (features[k], v)
                for k, v in expected.items()
                if not agrees(features[k], v)
            }
            assert not differ


SETTINGS_CHOICES = st.builds(
    ReadoutSettings,
    baseline=st.sampled_from(
        [
            BaselineSettings(),
            BaselineSettings(fit=PolynomialFit(degree=1), correction="subtract"),
        ]
    ),
    sampling=st.sampled_from([SamplingSettings(bridge_max_s=b) for b in (0, 2, 4)]),
    detector_input=st.sampled_from(
        [DetectorInputSettings(), DetectorInputSettings(lowpass_cutoff_hz=0.2)]
    ),
    support=st.sampled_from(
        [SupportSettings(), SupportSettings(policy="all_segments")]
    ),
)


def same(first: object, second: object) -> bool:
    if isinstance(first, float) and isinstance(second, float):
        return first == second or (math.isnan(first) and math.isnan(second))
    return first == second


def records(result: DetectorResult) -> tuple[object, ...]:
    return tuple(
        (s.events, s.cycles, s.rejected_cycles, s.states, s.extrema, s.timing)
        for s in result.segments
    )


@given(case=interrupted(), settings=SETTINGS_CHOICES, data=st.data())
@GENERATED
def test_excluded_values_change_no_measurement(
    case: tuple[Observation, float], settings: ReadoutSettings, data: st.DataObject
) -> None:
    # Invariant 3: the values of excluded samples never enter a calculation.
    obs, _ = case
    assume(bool(obs.excluded.any()))
    values = obs.values.copy()
    for i in np.flatnonzero(obs.excluded & np.isfinite(values)).tolist():
        values[i] = data.draw(st.integers(-1000, 1000))
    changed = Observation.from_arrays(
        obs.time_s, values, sampling_interval_s=1.0, excluded=obs.excluded
    )
    first, second = analyze(obs, settings), analyze(changed, settings)
    one, two = first.features(), second.features()
    assert one.keys() == two.keys()
    assert all(same(one[k], two[k]) for k in one), [
        k for k in one if not same(one[k], two[k])
    ]
    for a, b in ((first.peak, second.peak), (first.plateau, second.plateau)):
        assert records(a) == records(b)
    np.testing.assert_array_equal(first.spectrum.psd, second.spectrum.psd)


@given(
    data=st.data(),
    scale=st.sampled_from([0.125, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0]),
    offset=st.integers(-1000, 1000),
    up=st.sampled_from([0.25, 0.5, 0.75]),
)
@GENERATED
def test_power_of_two_scales_and_integer_offsets_keep_records(
    data: st.DataObject, scale: float, offset: int, up: float
) -> None:
    # Invariant 4: with zero floors, events, cycle bounds and statuses keep
    # their values. Dyadic thresholds make every threshold comparison exact.
    down = data.draw(st.sampled_from([d for d in (0.25, 0.5, 0.75) if d <= up]))
    n = data.draw(st.integers(4, 40))
    times = np.arange(float(n))
    values = np.array(
        data.draw(st.lists(st.integers(-50, 50), min_size=n, max_size=n)), dtype=float
    )
    for i in data.draw(st.sets(st.integers(0, n - 1), max_size=2)):
        values[i] = np.nan
    settings = ReadoutSettings(
        support=SupportSettings(policy="all_segments"),
        peak=PeakSettings(minimum_reversal=0.0),
        plateau=PlateauSettings(
            threshold_method="relative_range", up_threshold=up, down_threshold=down
        ),
        detector_input=DetectorInputSettings(minimum_range=0.0),
    )
    first = analyze(
        Observation.from_arrays(times, values, sampling_interval_s=1.0), settings
    )
    mapped = analyze(
        Observation.from_arrays(
            times, scale * values + offset, sampling_interval_s=1.0
        ),
        settings,
    )
    for a, b in ((first.peak, mapped.peak), (first.plateau, mapped.plateau)):
        assert a.status == b.status
        assert [s.status for s in a.segments] == [s.status for s in b.segments]
        for sa, sb in zip(a.segments, b.segments, strict=True):
            assert [
                (e.kind, e.sample, e.time_s, e.confirmed_s, e.censored, e.cycle)
                for e in sa.events
            ] == [
                (e.kind, e.sample, e.time_s, e.confirmed_s, e.censored, e.cycle)
                for e in sb.events
            ]
            assert [scale * e.value + offset for e in sa.events] == [
                e.value for e in sb.events
            ]
            for ca, cb in zip(sa.cycles, sb.cycles, strict=True):
                assert (ca.start_s, ca.end_s, ca.up_s, ca.down_s, ca.status) == (
                    cb.start_s,
                    cb.end_s,
                    cb.up_s,
                    cb.down_s,
                    cb.status,
                )
                if a.detector == "peak":
                    # Peak levels come from native samples, so they map exactly.
                    assert ca.peak_s == cb.peak_s
                    assert scale * ca.amplitude == cb.amplitude
                    assert scale * ca.trough_level + offset == cb.trough_level
                    continue
                # Plateau levels include values interpolated at the crossings,
                # so they map within rounding. A maximum found only at the two
                # crossings is an exact tie, and rounding can pick either one.
                assert math.isclose(
                    scale * ca.amplitude, cb.amplitude, rel_tol=1e-12, abs_tol=1e-9
                )
                assert math.isclose(
                    scale * ca.trough_level + offset,
                    cb.trough_level,
                    rel_tol=1e-12,
                    abs_tol=1e-9,
                )
                inside = values[(times > ca.start_s) & (times < ca.end_s)]
                assert sa.up_threshold is not None
                if np.any(inside > sa.up_threshold):
                    assert ca.peak_s == cb.peak_s
            assert sa.states == sb.states
            assert sa.timing.crossing == sb.timing.crossing
            assert [i.duration_s for i in sa.timing.intervals] == [
                i.duration_s for i in sb.timing.intervals
            ]
