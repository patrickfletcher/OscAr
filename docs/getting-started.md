# Inspect your first recording

Open a manufactured recording, select a peak and find that same sample in an
export. The example contains two regions, a periodic ratio and a control.
The desktop and the script use the same settings. You can do the exercise
with a writable folder on Windows, macOS or Linux. Excel is optional.

## Open the example

From a local OscAr checkout with `uv` installed, run these commands.

```console
uv sync --extra gui
uv run oscarkit-inspect
```

If you received a local wheel, install it into a Python 3.13 or later
environment. In the directory containing the wheel, use its filename in
place of the one below. Then run `oscarkit-inspect` in that environment.

```console
python -m pip install "./oscarkit-0.2.0.dev0-py3-none-any.whl[gui]"
```

1. Choose **Open example…** and select a writable folder. OscarKit creates
   an `oscarkit-example` subfolder and opens its `recording.xlsx`.
2. Select **R1 · ratio**. In **Event**, select **Maximum · 195 s**.
   The circle identifies sample 12. Its ratio is 7. The detector confirmed
   the maximum at 225 s. A dashed line marks a source annotation at 195 s.
3. Turn on **Show crossings**. The periodic region has three complete cycles
   and a mean interval of 120 s between successive same-direction crossings.
4. Select **R2 · ratio**. Its variation falls below the example's minimum
   range. Its event count is zero and its crossing period is unavailable.
5. Select **R1 · ratio** again. Choose **Export result…** and a destination.
   The inspector writes the selected observation to a new run folder.

## Reproduce the result from Python

In the example folder, run the following command with the environment that
contains OscarKit. From a checkout, you can also run
`uv run python path/to/oscarkit-example/measure.py`. The script finds its
settings and input beside itself.

```console
python measure.py
```

The script prints the path to a new folder under `exports/`. Open
`events.csv` and find the `R1` maximum at `time_s = 195`. Its
`sample_index` is 12, its worksheet `source_row` is 15 and its
`confirmed_s` is 225. In `features.csv`, the control has its own row even
though it has no events. The manifest records the source file digest, column
mapping, units and settings for each observation.

Run `python measure.py recording.csv` to measure the same samples from CSV.
For a script-only installation choose the wheel's `excel` extra and create
the example from Python with `oscarkit.create_example("oscarkit-example")`.
To use a lab recording, see the [import guide](import.md). For the meaning of
each landmark and its timing, see [measure peaks](peaks.md).
