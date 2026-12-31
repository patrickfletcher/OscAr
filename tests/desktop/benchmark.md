# Inspector latency and trace retention

Run `uv run python -m tests.desktop.benchmark --samples 3` from the checkout.
Use `--navigation-only` for the drawing checks. Run the benchmark on its own.
It uses temporary projects and reports wall times in milliseconds.

## Workload

- The [manufactured project](../manufactured.py) has four recordings, two
  readouts and 241 samples per recording. The initial raw view includes
  inspector construction. Switch to the recording with five ROIs and wait
  for its measurements and drawing. Prime two ROIs before alternating
  between them.
- The single-readout recording has two ROIs and two windows of 300 samples
  each. Start each trial in the first window on the first ROI. Wait for the
  other window and the other ROI to finish. Switch both at once. Check that
  exactly one new measurement completes.
- Navigation includes painting the corrected signal. The first timestamp
  follows a viewport paint with a result and a populated curve. A 2 ms
  timer measures gaps between callbacks from selection to idle and first
  paint on trials with background work. Initial timing starts after the raw
  view opens. Each gap includes operating system scheduling delays.
- The default calculation uses a 60 s sine wave sampled every 1 s.
  The large project contains 50 recordings with 10 ROIs, two readouts and
  300 samples each. Open the saved project, save a different recording
  note each time, then export all 1,000 observations serially on the
  desktop export worker. Measure from dispatch to delivery on the main thread.
  Measure each note save from pressing **Save** in the review through
  completion. Record the longest gap between 2 ms timer callbacks for
  both save and export.
- After the timed trials, visit every recording in the large project
  using the synchronous inspector model. The `trace_cache` report counts
  requests, measurements needed for the final selection and full measurements
  retained. Start `tracemalloc` after creating the project. Report peak bytes
  and remaining bytes after garbage collection. These figures cover traced
  allocations during the traversal. Process memory also includes the project,
  widgets and native allocations. Use the [eviction tests](test_trace_cache.py)
  to check behavior independently of allocator or timing variation.

## Windows measurements

The Dell Precision 7560 has an Intel Core i9-11950H and 64 GB of memory.
It ran Windows 11 Enterprise build 26100 on 18 December 2026. The benchmark
used Python 3.13.5, OscarKit 0.2.0.dev0, NumPy 2.5.5, SciPy 1.18.1,
PySide6 6.12.1 with Qt offscreen and pyqtgraph 0.14.0.

The table gives medians of three trials. The longest pause is the maximum
across all timed selections with background work. The
[performance budgets](../../.context/design/architecture.md#performance-budgets)
apply to this workload.

| Operation | Observed | Budget |
| --- | ---: | ---: |
| Calculate 300 samples | 2.45 ms | 30 ms |
| Calculate 20,000 samples | 68.84 ms | 300 ms |
| Export 1,000 observations | 7.168 s | 60 s |
| Open 50 recordings | 415.55 ms | 1 s |
| Draw a cached selection | 22.11 ms | 100 ms |
| Draw with one new measurement | 38.74 ms | 500 ms |
| Longest pause during background work | 36.09 ms | 50 ms |
| Save a note in a project of 50 recordings | 1.129 s | |

The initial raw view took 265.11 ms. Selecting the largest recording
took 170.31 ms to reach idle. Each ran once. The save time above used the original synchronous library call.
The table is the 18 December run. Later full runs gave longest pauses of 50.57
to 61.30 ms, above the budget (see [Trace history](#trace-history)).

On 19 December 2026 the same project took a median 1.44 s to save a
note from the desktop in three trials. The longest pause during
a background save was 41.34 ms against the 50 ms budget.

On 20 December 2026 the background export took a median 6.21 s over three
trials. The longest pauses were 58.53 ms, 51.96 ms and 41.06 ms. Sampling
the worker during additional runs located repeated pauses in the final
JSON encoding of the manifest. One pause coincided with garbage collection.
Streaming that JSON to the staged file reduced the export pauses to
9.40 ms, 7.01 ms and 11.73 ms in the next three trials. The median export
time was 6.38 s. These trials wrote the default CSV export. They did not
include the optional Excel workbook.

Earlier runs caught an 81 ms pause during navigation and a 57 ms pause
after the first improvements. Reusing window graphics, comparison traces
and event symbols reduced redraw work. Antialiasing a continuous path
raised the longest pause to 65 ms. Drawing the same pairs of adjacent
finite samples on solid traces kept smooth edges within the budget.
One open under concurrent load took
1.04 s. Five isolated repeats took 491 to 543 ms, so the project still
loads all samples when opened.

### Trace history

The 50-recording traversal on 20 December 2026 ended with 20 current
requests in both versions. It used the Windows and Python versions above.
The earlier version ran the same retention check with the count taken
directly from its cache. Each row represents one traversal.

| Version | Full measurements retained | Traced allocations remaining |
| --- | ---: | ---: |
| Before the limit (`d4b5775`) | 1,000 | 42.66 MiB |
| [Bounded history](../../.context/design/desktop.md#background-computation-and-stale-results) | 52 | 2.27 MiB |

The full run with bounded history took a median 26.52 ms for cached
navigation and 58.46 ms with one new measurement. The longest pause
was 61.30 ms, above the 50 ms target. Two further navigation runs per
version used the same benchmark and alternated the order of comparison.
The longest pauses were 61.24 and 53.19 ms before the limit and 50.57
and 53.07 ms with it. All four occurred during the initial display or
switch to the largest recording. The cause remains open.
