# Understand the peak measurements

A peak time tells you when the measured signal reached a local maximum.
The detector needs to see the signal fall before it can confirm that
maximum. In the [practice recording](getting-started.md), the maximum
is at 195 s and the confirming sample is at 225 s. Use the first time
to locate the peak on the trace.

## Read a pulse on screen

The small dots are recorded samples. A line connects samples used for
detection. A missing or excluded sample, or a long gap between samples,
starts a new stretch. By default the detector uses the longest stretch
by duration. If two tie, it uses the earlier one. The inspector starts with **Baseline**
set to **None** when you open a file without settings. **Subtract constant**
subtracts the mean of the usable samples in the selected observation.
For fitted trends and measurements relative to fluorescence intensity, see
[Choose what a change in signal means](baseline.md).

Triangles mark maxima and minima. The detector confirms each turning point
when the signal reverses by more than the chosen threshold. A hollow triangle
marks a turning point cut off by a boundary. For example, a high point near
the end can remain unconfirmed when the recording stops. The table retains it
and marks it as censored.

### Choose a minimum amplitude

Two settings answer different questions. `minimum_range` decides whether
a whole stretch varies enough to examine. Its default is **zero**. Any
positive difference between the chosen range limits passes that check.
A truly flat stretch gives zero peaks and a blank period. The original
and corrected samples remain available.

If a quiet control spans 0.02 ratio units, for example, setting
`minimum_range = 0.02` skips stretches whose selected range is that small
or smaller. A noisy stretch that contains one large pulse can still pass.
Use `minimum_reversal` to require a minimum rise or fall for **each**
turning point. Both numbers use the detector signal's units. Start from a
quiet interval recorded and processed in the same way as the signal of interest.
Regions of interest (ROIs) of different sizes can have different noise
levels. Check a proposed threshold across representative ROIs before
applying it across recordings.

At zero, a fit to an exactly simulated trend can leave enough roundoff to
count apparent cycles. A positive range in the detector signal's units
can suppress these. The export manifest records both thresholds.

### Smooth only the detector input

Smoothing is off by default. If fast fluctuations obscure a pulse, you
can specify a fixed low-pass cutoff in a settings file. For example, use
the following section for a cutoff of 0.02 Hz.

```toml
[detector_input]
lowpass_cutoff_hz = 0.02
```

This is a second-order Butterworth filter applied forward and backward.
A steady sine wave at the cutoff retains half its amplitude away from
the ends. Inspect whether the filter also reduces pulses you care about.
In the inspector the dots show the original or baseline-corrected samples.
The line and the peak markers use the detector input. The summary shows
the cutoff. The [power spectrum](spectrum.md) uses the signal before detector smoothing.

Each measured stretch has its own filter grid. A long gap ends a stretch.
A window too short for the filter, or sampled too slowly for the cutoff,
gives unavailable counts. The export manifest records the reason for that
stretch under `filter_grid`. Other supported stretches can still contribute.
[SciPy forward-backward filter](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.sosfiltfilt.html)

### Complete cycles

A complete cycle runs from one confirmed trough to the next, with a confirmed
peak in between. Height is the peak value minus the average of those two
troughs. With **Show crossings** selected, the extra points show where the
signal crosses a chosen fraction of that height. The default is halfway up
the pulse. A crossing time can fall between two recorded samples.

To measure both sides of an interruption, add this section to the settings
file you open with the recording. The inspector draws each stretch separately.

```toml
[support]
policy = "all_segments"
```

For the practice recording, open a terminal in the example folder and run
`oscarkit-inspect recording.xlsx --mapping mapping.toml --settings settings.toml`.

If you see one complete pulse on each side of a gap, the pulse count is two.
The time between matching crossings stays blank because each stretch has only
one pulse. Saving the project keeps your choice for the next session.
If a stretch has only one sample, the other stretches can still supply a
count. The feature table reports `partial` when only some stretches could be measured.

### A marked interruption

In Python, pass an exclusion mask for the affected readout when building
the observation. The default `bridge_max_s = 0` keeps the two sides separate.
If you know a short run of marked samples is an artifact, set a maximum bridge
width in seconds. Measure that width between the retained neighbors.
Unmarked missing samples and long acquisition delays still break the signal.

A bridge lets the detector follow a pulse up to the interruption and resume
on the other side. Missing time contributes no measured duration. A cycle
that overlaps the marked interval contributes no height, count or period.
The export manifest preserves its bounds under `cycles_crossing_exclusions`
and lists which source samples were observed.

## Read the tables

| Question | Where to look |
| --- | --- |
| When did the maximum occur? | In `events.csv`, find `kind = maximum`. Read `time_s` for the peak and `confirmed_s` for the sample that confirmed it. Both use seconds on the source clock. |
| How many pulses were complete? | In `features.csv`, read `n_cycles`. The separate `n_events` counts individual landmarks, including troughs, peaks and crossings. |
| How large were the pulses? | `height_mean` gives the mean height of the complete cycles in the signal units. The `unit` column identifies those units. |
| How long between pulses? | `timing_period_mean_s` averages intervals between matching crossings in adjacent complete cycles. The detector uses the direction with the steeper median slope. `cycle_period_mean_s` reports the mean trough-to-trough cycle duration. |

One complete pulse can have a measurable height. It takes a second adjacent
cycle to get one interval between matching crossings. At the default setting,
two adjacent intervals are needed for `timing_cadence_supported` to be true.
A blank period means the detector could not measure that interval. On the
practice control, the range falls below the chosen minimum, the count is
zero, and `timing_status` is `no_crossings`. These results describe the
selected trace under its settings. They cannot establish the biological
cause of a pulse or its absence.

## Optional Python measurement

This example uses the files created by **Open example…**. Run it in the
example folder with OscarKit installed. The mapping gives the instrument's
ratio channel the name `ratio` and supplies the region labels.

```python
from oscarkit import analyze, build_observation, load_settings, read_workbook
from oscarkit.io import load_column_mapping
from oscarkit.model import FromChannel, ReadoutSpec, Window

mapping = load_column_mapping("mapping.toml")
rec = read_workbook("recording.xlsx", mapping, recording_id="recording").recording
ratio = ReadoutSpec(key="ratio", label="Ratio", expr=FromChannel("ratio"), unit="ratio")
window = Window(window_id="example", start_s=15.0, end_s=555.0)
obs = build_observation(rec, window, "R1", ratio)
result = analyze(obs, load_settings("settings.toml"))
print(result.peak.n_cycles, result.peak.timing.period_mean_s)  # 3, 120.0 seconds
```

Pass `None` in place of the window to use the whole recording. For a shorter
window, give both bounds in seconds. A sample exactly on either boundary is
included. The reversal rule builds on the peak detector in the original
MATLAB toolbox. [Original OscAr peak detector](https://github.com/patrickfletcher/OscAr/blob/v0.1.0/peak_detector.m)

The [glossary](glossary.md) defines the other terms used in the tables.
