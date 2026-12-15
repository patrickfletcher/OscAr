# Measure peaks in one window

Open a recording and choose a channel and region from its column list.
This example uses the ratio that MetaFluor stored under the heading `R1 R1`.
The first `R1` identifies the region. The second names the source ratio.
[Open a recording](import.md)

```python
from oscarkit import analyze, build_observation
from oscarkit.model import FromChannel, ReadoutSpec, Window
from oscarkit.settings import AnalysisSettings

time = rec.timebase.time_s
window = Window(window_id="full", start_s=float(time[0]), end_s=float(time[-1]))
readout = ReadoutSpec(key="ratio", label="Ratio", expr=FromChannel("R1"), unit="ratio")
obs = build_observation(rec, window, "R1", readout)
result = analyze(obs, AnalysisSettings())
print(result.peak.status, result.peak.n_cycles, result.peak.height_mean)
print(result.peak.timing.period_mean_s, result.peak.timing.cadence_supported)
```

The default uses the original, unsmoothed signal. To subtract a constant
fitted on the observed window samples, pass `AnalysisSettings(baseline="constant_subtract")`.
Both routes measure events on the longest continuous segment. A missing
measurement, an excluded sample or a long acquisition gap separates segments.

A peak is confirmed when the signal reverses by more than its threshold.
The event retains the extremum's original sample index and the time of the
confirming sample. A final candidate is censored when the recording ends
before confirmation. Each completed cycle has a maximum between two
confirmed minima. Its height is the maximum above the mean of those minima.

At the default active level, the rising and falling crossings delimit the
local half-height span. For timing, the detector chooses the direction with
the steeper median crossing slope. Consecutive cycles supply intervals
between crossings in that direction. Two adjacent intervals support cadence
at the default setting. One complete pulse can supply height while its
timing interval remains unavailable. Inspect `result.peak.timing.intervals`
for the actual pairs of crossings.

The count can be zero on an analyzed trace. A missing estimate is `None`.
Use `cycle_status`, `span_status` and `timing.status` on the peak result
to determine which measurements the samples support.
