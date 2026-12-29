# Known issues and limits

Purpose: list what can block, mislead or slow someone using OscarKit today.
Read when: planning work, preparing a trial or explaining unexpected behavior.
Update when: a problem is found, changes or is fixed. Remove a fixed entry; the changelog records the fix.

No incorrect measurement is currently known. Record a new one here first,
with a manufactured case that shows it.

This page is the only list while one person develops OscarKit. When other
people report problems, move defects to GitHub Issues and keep the limits here.

## Breaks in the route

| What happens | What to do meanwhile | Where it is handled |
| --- | --- | --- |
| A small region of interest (ROI) that belongs to no other ROI stays **Pending**. Clearing its parent does not help, so its measurements never reach the feature table. A 30 px box far from a 100 px box shows this. | Inspect its trace. Never assign a false parent to release the rows. | [ROI decision](design/decisions.md#open-decisions) |
| A change between windows needs a Python script. It covers raw mean, corrected spread and mean peak crossing interval. Each window pair is typed by hand, so 8 recordings with 2 switches need 16 pairs. | Follow the [worked comparison](../docs/compare-windows.md). | [Compare windows in the library](roadmap.md#now) |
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
  See the [controls](../tests/numerics/test_spectrum.py).
- Agreement between crossings and the spectrum under spectrum-guided
  smoothing reuses the same evidence.
- The parent size check can miss a subregion whose size is similar to its parent's.

## Limits with a workaround

| Limit | Workaround |
| --- | --- |
| **Map recording columns** accepts one ratio column per ROI. | Use the [Python mapping](../docs/import.md#optional-python-import). |
| The measured readouts are fixed at import. | Start a new project from the workbooks. |
| One included ROI without a readout's channel blocks the whole project export. | Exclude that ROI with a reason. This removes its other readouts too. |
| A project refuses a recording whose unit differs for a readout. It converts nothing. | Convert before import. |
| Recording metadata is text. | Convert types in the analysis script. |
| A project saved by a development build may not open in a later one. | Keep the original workbooks. See the [project file decision](design/decisions.md#open-decisions). |

## Performance

The [benchmark](../tests/desktop/benchmark.md) holds the measurements.

- Pauses of up to 61 ms occur at the first display and on switching to the
  largest recording. The budget is 50 ms. The cause is open. Profile those
  two cases separately before changing the trace cache.
- **Cancel** during folder import waits for the workbook being read.
- Opening a project loads every sample. Fifty recordings met the 1 s budget
  alone and took 1.04 s once under load.

## Not yet tested

- First use on a colleague's computer, and use by a person on macOS or Linux.
  The full compatibility suite last ran on 22 December 2026, before most of
  the **Features** views.
- Suggested ROI parents against independently known families.
- Any settings preset against the signals it would be recommended for.
