# Check measurements against manufactured signals

Run `uv run pytest tests/reference` from the repository root. The JSON files
hold fixed inputs, settings and expected results. The tests read them
directly. Keep them protected. A matching record can catch a regression.
Use a calculation by hand or an independent reference to check the rule itself.

## Peak reference

[The peak reference](peak_reference.json) supplies a time axis in seconds
and two signals in arbitrary intensity units. Subtract the mean of each
window. Use the same minimum range in all three cases with smoothing off.

| Case | Expected measurement |
| --- | --- |
| Full periodic trace | Three complete trough-to-trough cycles give two successive rising crossing intervals of 120 s. The maximum at the last sample is censored because no reversal confirms it. |
| Short window | Moving both bounds just past their samples leaves one complete pulse of amplitude 7 intensity units. Its span is available. There is no second rising crossing to supply an interval. |
| Drift and noise | The signal stays below the minimum range. The event count is zero. Amplitude and timing each carry a reason for being unavailable. |

The [peak tests](test_peak_reference.py) check the constructed pulse and
compare every saved event. Use the zero-based sample index in the full
recording. For an interpolated crossing, distinguish its time from the
time of the sample that confirmed it.

## Detector captures

The [record tests](test_detector_records.py) read nine captures of
manufactured signals. They cover the three cases above, a square wave,
a constant high trace, a censored first state, an acquisition gap and
an excluded run with and without a bridge.

Check the selected samples before the prepared signal and thresholds.
Each capture records a floor for each detector. Apply each floor to the
same prepared samples. The tests translate the saved field names and
indices and compare events, cycles, plateau states, supplementary extrema,
timing, occupancy, the reference spectrum and event–spectrum agreement.
The constant trace tests the difference between a fitted constant and
subtracting the exact mean.

## Two pulses separated by a gap

The [timing tests](../numerics/test_compute.py) give a hand-counted
check of segment selection. Sample the values 4, 0, 4, 0, 4 twice at
15 s intervals. Start the first segment at 0 s and the second at 150 s.
The last sample of the first segment is at 60 s.

The peaks are at native indices 2 and 7, at 30 s and 180 s. Each pulse
has amplitude 4 intensity units and lasts 30 s from trough to trough.
The earlier segment wins the duration tie. With `support.policy = "all_segments"`,
both pulses contribute. Each segment has just one rising crossing.
Neither policy gives a crossing interval across the 90 s gap.
The [inspector and export check](../integration/test_inspector_export.py)
reopens the saved project. It checks the break in the displayed lines
and both native peak indices in the exported events.

## Changing a reference

Resolve unexplained differences against the measurement definition before
changing any expected value. Preserve the failing case. For a deliberate
change, show why the new result follows from the rule on a small example.

Retire a method's captures only when independent tests cover every rule
they check and all differences are explained. Replacing or removing a
protected file requires an explicit request. A regenerated output can
guard against later changes but cannot establish its own correctness.
If a whole-project regression fixture is still useful after retirement,
keep at most one based on the starter.
