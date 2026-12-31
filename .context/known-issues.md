# Known issues and limits

Purpose: list what can block, mislead or slow someone using OscarKit today.
Read when: planning work, preparing a trial or explaining unexpected behavior.
Update when: a problem is found, changes or is fixed. Remove a fixed entry; the changelog records the fix.

One measurement is wrong on an ordinary recording: the spectrum loses
high-frequency power when the [sampling interval](#breaks-in-the-route) is read
inexactly. A few [numerical edges](#numerical-edges) change a discrete result at an exact tie
or at rounding level. Record a new incorrect measurement here first, with a
manufactured case that shows it.

This page is the only list while one person develops OscarKit. When other
people report problems, move defects to GitHub Issues and keep the limits here.

## Breaks in the route

| What happens | What to do meanwhile | Where it is handled |
| --- | --- | --- |
| The inferred sampling interval is rounded to 0.0001 min (6 ms). A 1 s clock reads as 1.002 s, 2 s as 1.998 s and 10 ms as 12 ms. The spectrum then interpolates nearly every point. White noise sampled at 1 s loses 32% to 43% of its total power, depending on its length. A sine with 4 samples per cycle loses 33%. A sine with 40 samples per cycle loses 0.4%. Levels, events and crossing times are unchanged without smoothing. A 3 ms clock reads as 6 ms, so one missed sample no longer counts as a gap. A faster clock is refused as having no common step. | In Python, pass `sampling_interval_s`. The inspector cannot correct it. A step that is a multiple of 6 ms, such as 3, 6 or 15 s, is exact. | [Read the sampling interval exactly](roadmap.md#now) |
| **Map recording columns** names every signal **ratio**, with the unit `ratio`. A voltage or an intensity is then mislabelled. | Start the inspector with a [mapping file](../docs/import.md#map-the-columns-yourself). For several recordings, create the project in Python. | [Open any signal by name](roadmap.md#now) |
| A damaged workbook, a bad mapping file or a missing optional package raises a raw error. On Windows the inspector has no console, so the user sees no message. A folder import stops at the first bad file and does not name it. | Open each workbook in Excel before import, and import a folder in parts to find a bad file. | [Report every failure](roadmap.md#now) |
| A `.xlsx` formula cell with no saved result reads as blank, and the import reports no issue. | Open and save the workbook in Excel before import. | [Report every failure](roadmap.md#now) |
| Some traces draw wrongly. After a flat ROI, the overlay and the vertical fit use clipped display data. A manufactured trace of ±397.8 drew as ±20. A signal in small units, such as 1e-7 M, looks flat. Exports are unaffected. | Check a value in **Features** or the export before judging a trace by its shape. | [Draw and keep what the library computed](roadmap.md#now) |
| Typed text in the condition or a bound is lost, without a message, when you click a view toggle or choose **Re-import source…** before you press Enter. | Press Enter before any other command. | [Draw and keep what the library computed](roadmap.md#now) |
| A small region of interest (ROI) that belongs to no other ROI stays **Pending**. Clearing its parent does not help, so its measurements never reach the feature table. A 30 px box far from a 100 px box shows this. | Inspect its trace. Never assign a false parent to release the rows. | [ROI decision](design/decisions.md#open-decisions) |
| A change between windows needs a Python script. It covers raw mean, corrected spread and mean peak crossing interval. Each window pair is typed by hand, so 8 recordings with 2 switches need 16 pairs. | Follow the [worked comparison](../docs/compare.md). | [Compare windows in the library](roadmap.md#now) |
| **Open example…** has no conditions. The A → B → A practice project needs a source checkout. | Create it in a checkout and copy the folder. It opens and exports in the installed package. | [Ship the practice project](roadmap.md#now) |
| No plot can be saved or copied. | Take a screenshot, or plot the export elsewhere. | [Figure decision](design/decisions.md#open-decisions) |

## Easy to misread

- **By condition** combines repeats of a condition. Rings mark the selected
  ROI's other windows, and no line connects them. Use **Window order** to see which visit
  supplied a value, one recording at a time.
- **Available in both** accepts any repeat of each condition. The ROIs it
  counts can differ [at each switch](design/comparison.md#the-case-that-catches-a-wrong-pairing).
- Pure noise can supply a spectral peak and a smoothing guide. Changing the
  signal's units can remove one, because one tolerance is absolute.
  See the [controls](../tests/numerics/test_spectrum.py). A perfectly straight
  line with linear detrending leaves 5e-27 of power in rounding noise and
  still supplies an adaptive peak and a guide.
- At the default settings, noise gives crossing intervals. All 200 seeded
  white-noise traces of 300 samples gave a mean interval and met the
  two-interval minimum. The minimum range and minimum reversal are zero until
  someone sets them. A condition that stops the pulses then looks like one that
  speeds them up.
- High-state occupancy uses thresholds relative to each segment's own range by
  default. A sine and the same sine plus 100 give the same value, so occupancy
  does not show a change in level.
- Agreement between crossings and the spectrum under spectrum-guided
  smoothing reuses the same evidence.
- One large pulse can hide smaller ones, because the reversal threshold is
  0.35 of the range. Five pulses of height 1, 1, 4, 1 and 1 gave no cycles.
  See [Choose a minimum range](../docs/settings.md#choose-a-minimum-range).
- Fractional change accepts any baseline whose magnitude exceeds 1e-12. A
  baseline near zero or below zero gives very large or negative values with
  status `ok`.
- The parent size check can miss a subregion whose size is similar to its
  parent's. It skips an ROI with no recorded box.
- **Undo** reverts the latest edit, including one on a recording that is not
  on screen, and does not say which. Select the recording where you made the
  edit first.
- **Features** sorts ROI names as text, so R10 comes before R2.
- `SpectrumResult.band_power` requires two cycles at the lower edge unless
  you pass `minimum_cycles`. It does not read the project's setting.
- `features.xlsx` differs between two identical exports in its timestamps.
  The CSV tables and the manifest do not.

## Numerical edges

Each case needs an exact tie, a boundary at rounding level or an extreme
value. Integer-valued signals can meet a tie. The cases are manufactured and
use the default settings unless stated. The
[tie decision](design/decisions.md#open-decisions) covers them.

| Case | Result | What to do meanwhile |
| --- | --- | --- |
| Plateau thresholds with up equal to down, absolute 1, on `[0, 2, 1, 2, 0, 2]` at 1 s steps | A sample at the threshold gives an up and a down crossing at 2.0 s. The second cycle then counts two downward crossings and is dropped. The result is one cycle and no intervals, for two pulses. The [cycle rule](design/methods.md#detectors) says exactly one. | Set the down threshold below the up threshold. |
| `[180, 0, 63, 0, 63, 0, 180]` | Two peak cycles. Adding 10 to every sample gives none. A reversal of 63 meets the reversal threshold of 0.35 × 180, which is 62.99999999999999 in floating point. | Check a count that sits at a threshold under a small offset. |
| The same samples on a decimal clock at 0.1 s steps, started at a different step | The reference segment can change between two equal segments: `[4, 0, 4, 0, 4, NaN, 0, 0, 0, 0, 0]` gives 1 cycle, and the same samples two steps later give 0. A 65-sample cosine moves its adaptive frequency from 0.3125 to 0.3174 Hz when the clock starts 96 steps later. The [contract](design/methods.md#cases-that-distinguish-the-rules) has two related cases. | Use a regular clock, and check a result near a boundary. |
| `np.arange(50)` at 1 s steps, a band from the adaptive range's lower edge (2/49 Hz) to 0.1 Hz | `insufficient_duration`. The cycles at the lower edge are 1.9999999999999998, below the minimum of 2. | Start the band slightly above the edge. |
| A constant trace of 0.1 with the mean subtracted, absolute thresholds 0 | Two samples give a high-state occupancy of 1.0. Three give 0.0, because their mean is 0.10000000000000002. A constant 1e-12 passes the divisor limit of fractional change by rounding. | Use a minimum range above zero, as the practice settings do. |
| `[4, 0, 4, 2, 2, 0, 4]`, a missing sample, then the same samples again, with `all_segments` support | Two peak cycles, one in each segment. The timing status is `no_crossings` and the timing table has no record of the break. The [contract](design/methods.md#timing-and-agreement) says the break stays visible. | Read the cycle table. |
| `[0, 9, 4, 9, 0, 9, 4]` with every second sample excluded and a 2 s bridge | The plateau detector counts 3 events over an analyzed duration of 0.0 s. | Do not read a rate from a mostly bridged window. |
| 1e308 in every sample | The summaries are infinite with status `ok`. | None. Real signals do not reach it. |

## Limits with a workaround

| Limit | Workaround |
| --- | --- |
| **Map recording columns** accepts one ratio column per ROI. | Use the [Python mapping](../docs/import.md#map-the-columns-yourself). |
| The measured readouts are fixed at import. | Start a new project from the workbooks. |
| One included ROI without a readout's channel blocks the whole project export. | Exclude that ROI with a reason. This removes its other readouts too. |
| A project refuses a recording whose unit differs for a readout, unless a unit is blank or `unknown`. It converts nothing. | Convert before import. |
| Recording metadata is text. | Convert types in the analysis script. |
| A project has no format version. A later build may fail to open it, and an earlier build drops the keys and columns it does not know when it saves. | Open a project in the build that saved it, and keep the original workbooks. See the [project file decision](design/decisions.md#open-decisions). |
| An anchored baseline of order 4 or more can report `filter_unsupported` when its transition frequency is very low. Order 4 failed at 0.001 of the Nyquist frequency and order 6 at 0.01. | Use a lower order, or a polynomial baseline. |
| A CSV read with `decimal=","` also accepts `1.5` and `1_000`, and reports no issue. | Check a decimal-comma import against its source. |
| A UTF-8 byte order mark in `mapping.toml` stops the load. | Save the file without it. |
| A `-0.0` setting and a `0.0` setting compare equal but have different settings identities. | Write zero without a sign. |
| A control character in a condition or other text stops an export that includes the Excel workbook, with a raw error. The CSV export works. | Remove the character, or export without the workbook. |
| A `t = 0` mark row in the middle of a MetaFluor CSV reads as a clock restart. The import drops the earlier rows and reports `clock_reset`. | Read the import issues after each import. |
| The inspector keeps each project's view choices in `OscarKit/Inspector.ini` in the user's configuration folder, keyed by a hash of the project path. The entry holds recording, ROI and window IDs as plain text, is never removed and does not follow a moved project. | A moved project starts with default views. Delete the file to clear all of them. |
| Opening a folder with no `.oscarkit` folder, a read-only `.oscarkit/lock` file or a damaged `revision.json` stops with a raw `FileNotFoundError`, `PermissionError` or `JSONDecodeError`. A changed or missing project file gives a `ProjectConflictError` that names the file. | Check that the folder is a project and that you can write to it. |

## Performance

The [benchmark](../tests/desktop/benchmark.md) holds the measurements.

- Pauses of up to 61 ms occur at the first display and on switching to the
  largest recording. The budget is 50 ms. The cause is open. Profile those
  two cases separately before changing the trace cache. The 36 ms in the
  benchmark's first table is an earlier run.
- **Cancel** during folder import waits for the workbook being read.
- Opening a project loads every sample. Fifty recordings met the 1 s budget
  alone and took 1.04 s once under load.
- Drawing blocks the window on long traces. A review run with two ROIs took
  0.34 s to open 20,000 samples, 1.41 s for 100,000 and 6.69 s for 500,000.
  Changing the ROI took 7.00 s at 500,000 samples. The benchmark covers
  241 to 300 samples. Fifty ROIs of 2,000 samples were fine.
- The measurement cost grows faster than linearly with the number of bridged
  exclusions. With every tenth sample excluded and bridged, 5,000, 10,000 and
  20,000 samples took 0.18, 0.52 and 1.85 s. Without exclusions, 100,000
  samples took 0.29 s and 122 MiB, and 1,000,000 took 2.9 s and 270 MiB.

## Not yet tested

- First use on a colleague's computer, and use by a person on macOS or Linux.
  The full compatibility suite last ran on 22 December 2026, before most of
  the **Features** views. A push or pull request runs only Windows with
  Python 3.13 and a lint job. The other platforms, Python 3.14 and the lowest
  dependency versions run on request. No job installs the built wheel.
- A project on a network or synced folder. A save relies on file locks and
  renames, and Windows gives no folder flush.
- Suggested ROI parents against independently known families.
- Any settings preset against the signals it would be recommended for.
