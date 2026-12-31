# Checking the inspector

## Verify one task at a time

Start each change with one action a researcher needs to take. Name the
expected change and what must stay put. Check displayed measurements
against the library results on the same manufactured samples and settings.
Keep the reason for an interaction in the [desktop design](../../.context/design/desktop.md).

| Task | Expected change | What to protect | Automated checks |
| --- | --- | --- | --- |
| Follow a child through a [project](#browse-a-larger-project) | Expand a family, switch windows, visit another recording and return | Navigation among siblings, recording-specific selections, exclusion scope and preview settings | [Navigation](test_model.py), [explorer](test_display.py), [settings](test_settings.py) and [edits](test_inspector.py) |
| Open the [marked workbook](#open-the-marked-workbook) | Resolve one missed sample and two protocol marks | Preserve worksheet rows, coincident samples and missing values on reopen | [Import and re-import](test_inspector.py) |
| Inspect event points in **comparison** | Change the markers immediately, hide and restore them | Keep layout, zoom, edit target, measurements and draft. Remember local choices separately. | [Plots and preferences](test_display.py) |
| [Inspect an interruption](#inspect-an-interruption) | Change the bridge limit and revert | Raw samples, exclusion reasons and native times persist. The selected runs follow the preview. | [Trace views](test_views.py) and [export comparison](../integration/test_inspector_export.py) |
| [Inspect plateau states](#inspect-plateau-states) | Show both readouts, hide points and zoom | State times, high and low levels, unknown intervals, censored boundaries and breaks | [Known transitions](test_views.py) and [state export](../integration/test_inspector_export.py) |
| [Check a saved mean](#check-a-saved-mean) | Select a count, visit a row and open its trace | Distinguish availability from support. Preserve row identity, condition, ROI level and filter. Hide superseded results. | [Counts and export](test_results.py) and [tab navigation](test_result_views.py) |
| [Compare saved features](#compare-saved-features) | Sort the values and follow an ROI in window order | Match points to rows by key. Break lines at missing or filtered observations. Export every planned row. | [Window values](test_results.py) and [feature selection](test_result_views.py) |
| Compare detector input and spectra | Move markers with the detector signal. Show the two spectra on separate or overlaid axes. | Keep each sample, event and density on the correct readout. Frequency zoom leaves time alone. | [Layer and density checks](test_display.py) and [export](../integration/test_inspector_export.py) |
| Compare baselines in **comparison** | Apply a shortcut or preview a fit for one readout | Restore the original fit and values. Cancel discards a preview. Apply creates one undoable edit. | [Shortcuts](test_display.py) and [settings](test_settings.py) |
| Trim A and undo | Move either edge by drag, time or sample | Check the exact included times. Cross a mark, move a neighboring edge and undo both changes together. | [Edges](test_display.py) and [saved edits](test_inspector.py) |
| Change ROI or window during a calculation | Show the new selection immediately | A late result cannot replace it. Distinguish pending, missing, failed, excluded and zero events. | [Requests](test_model.py) and [drawing](test_views.py) |
| Return to a trace after many edits | Restore recent measurements or recalculate older ones | Protect the displayed traces and preview cancellation. Check recalculated records and export against the original. | [Trace cache](test_trace_cache.py), [session replacement](test_settings.py) and [retention](benchmark.md#workload) |
| Save, reopen and export | Recover accepted settings, bounds, reasons and measurements | Match plotted points and returned values to the export. Keep previews and view preferences out. | [Project](test_inspector.py) and [export](../integration/test_inspector_export.py) |

1. Reproduce the task with a fresh example. For a bug, first capture the
   failing interaction in a test. Check the reverse action too.
2. Test the relevant interruption, such as an invalid edit, Cancel, a
   delayed result or a switch to another readout. Use the source times
   and library results to check what the screen represents.
3. Run the desktop checks below. Inspect the changed task at laptop size.
   Use the [benchmark](benchmark.md) for changes to drawing or scheduling.
4. Ask the researcher to judge the one interaction or visual choice still
   in doubt. Keep the other checks automated. Fix incorrect samples or
   stale results first, blocked tasks next, and visual refinements after that.

```powershell
$env:QT_QPA_PLATFORM = "offscreen"
uv run pytest tests/desktop tests/integration/test_inspector_export.py
Remove-Item Env:QT_QPA_PLATFORM
```

For a report, give the example, starting selection and view, action,
expected result and observed result. For example, in **comparison** on
R3 in A, opening the point chooser switched an overlay to separate plots.
It should have kept the overlay. Leave private recordings out of reports.

## Examples

| Task | Use | What to check |
| --- | --- | --- |
| Find one event and its export row | [Practice recording](../../docs/getting-started.md) | In W2, R1 reaches 7 at 315 s. The peak detector confirms the maximum at 345 s. |
| Distinguish a mark from a missed sample | [Marked workbook](#open-the-marked-workbook) | Two marks and one break in the trace |
| Compare two exposures | **comparison** below | R3 has a weaker signal in A than B. Its parent is R1 and its sibling is R4. R2 and R5 belong together. |
| Browse many recordings | [Larger project](#browse-a-larger-project) | Repeated exposures, local exclusions, different ROI families, automatic windows with and without marks |
| Tell a missing value from a measured zero | **controls** below | R2 has missing samples. R3 is flat. |
| Compare a bridge with a segment break | [Interruptions](#inspect-an-interruption) | One clock, two readouts, exclusions on one ROI only |
| Redraw the guide pictures | [Picture script](pictures.py) | The walkthrough values, and three conditions with 12 of 18 crossing intervals each |
| Measure navigation time | [Benchmark](benchmark.md) | Keep the timed workload fixed so runs stay comparable. |

## Inspect an interruption

Use a new folder for this [manufactured recording](traces.py).

```powershell
uv run python -m tests.desktop.traces --segments .scratch/inspector-segments
uv run oscarkit-inspect .scratch/inspector-segments
```

1. Select W1 and R1. Choose **Fit window**. The ratio excludes 14 of
   93 samples. Choose **View → Segment strip** and **View → Excluded sample markers**.
   Clear **Show points**. The crosses remain. The first segment lasts
   from 60 s to 300 s. Hover over
   its line. Subtracting the 24 s bridge leaves 216 s observed.
2. Hover over the circle. The excluded values cover 144 s to 156 s.
   The retained neighbors are at 138 s and 162 s. The clock skips from
   300 s to 354 s. Only ratio excludes the first sample after the gap.
   The longer exclusion spans 444 s to 510 s. Only intensity lacks a
   value at 564 s.
3. Choose **Overlay**. Change **Maximum bridge** from 24 s
   to 23 s in **Measurement settings… → Shared**. Expect four selected
   ratio segments and three intensity segments. **Cancel** restores
   the bridge. Check R2 for stale crosses. The ratio has two complete
   cycles separated by a break and zero crossing intervals. Hover over
   the summary. The plateau detector gives one 120 s interval.
   The mean is available even though two adjacent intervals were requested.
   Return to R1.
4. Try **Detector panel** and **Spectrum** together at 960 by 620 pixels.
   Scroll to the spectrum and back. The controls stay visible.
5. Choose **Inclusion and notes → Sample exclusions…**. Select ratio.
   Click at 150 s, choose **All ROIs** and enter a reason. Check the
   overlap with the existing exclusion. Apply and inspect R2, then R1.
   Remove the new rule. Only R1 should retain a cross at 150 s.
6. Try [a selection across two windows](test_sample_exclusions.py).
   On intensity for R1, select 660 s through 720 s. The rule covers
   11 samples. W1 and W2 each contain one of them. Check undo, redo
   and `support_n_excluded` after saving and exporting a practice copy.

On 20 December 2026 the [export comparison](../integration/test_inspector_export.py)
matched both readouts' displayed runs to `segments.csv` and all three ratio
spans to the manifest, including the first window's ten-sample offset.

## Inspect plateau states

Use the [interrupted recording](#inspect-an-interruption) with its saved settings.

1. Select W1 and R1. Choose **Fit window**, then **View → Plateau states**.
   The ratio enters the high state at 120 s. It stops at 138 s and
   resumes at 162 s. Open circles face the gap. Neither piece supplies a
   complete high-state width.
2. Choose **Overlay** and turn off **Show points**. The states stay visible.
   At 564 s the right row has a gap. The left row stays low.
3. Zoom around 360 s. The ratio starts between the thresholds. Its dotted
   unknown interval ends just after 360 s. Check the two open circles.
   Zoom into a complete low state and check that its reported times stay fixed.
4. Open **Detector panel**. Both rows follow that panel. Compare each row
   with `states.csv` by readout, ROI, window and segment.

## Check a saved mean

Use a fresh copy of the [interrupted recording](#inspect-an-interruption).
Exclude R1 in W2 only. Enter a reason and save.

1. Open **Diagnostics**. Select ratio and the plateau detector.
   Check two planned observations in each condition. **Rest** has one
   available mean. **Wash** has one exclusion and one available mean.
2. Select the available count in **Rest**. R2 has one interval of 120 s.
   Check **Below minimum**, 546 s observed and **Show trace**.
   The trace should open on W1 and R2. Return to **Features**.
3. Open **Diagnostics** and compare **Rest** with **Wash**.
   One ROI contributes to both. None meets the two-interval minimum in both.
   Check both rows and their longest runs. Switch to the peak detector.
   Neither ROI has a mean in **Rest**.
4. Preview settings and cancel. Edit a window and undo. Check that saved
   values disappear and return. Compare the exported columns for both
   detectors and readouts even when the table shows only one row.

On the [larger project](#browse-a-larger-project), choose **donor** in
**Cohort** and **Child ROIs** in **Diagnostics**. Select **Planned** for
**Low**. Open Run-01 R8 in W2 and W4 in turn. Only W2 excludes R8.
Check selection recovery in the filtered table after each visit.
Compare the number of contributing rows with the number of distinct donors.

## Compare saved features

Create the [manufactured project](traces.py) in a new folder.
It has four ROIs, one donor and three windows in the order A → B → A.

```powershell
uv run python -m tests.desktop.traces --features .scratch/inspect-features
uv run oscarkit-inspect .scratch/inspect-features
```

1. In **Features**, sort **Values** by **Raw mean**. Check 11 raw means, 10 spreads and 8 means for each detector.
   Select the availability count below **Spread**. In **Diagnostics**, A has seven available observations. Open its one unavailable row.
   W1/R2 has 240 observed samples, a raw mean of 0 counts and no usable corrected samples.
   Choose **Show trace**. Check the raw zeros and the break in the corrected curve.
2. Return to **Features**. Export with the Excel workbook while this row is still the only one shown.
   Check all 12 keys in both feature tables. W2/R3 carries the exclusion reason **Movement**.
3. Select **Raw mean**. The spread filter stays visible. Check eight available observations in A with **Show counts**.
   Return to **Features** and choose **All rows**. Check that W1/R2 is still selected.
   Select the spread in W1/R4.
   Both segments supply the spread. Timing uses 120 of the 239 usable samples.
4. Choose **Level and variation**. Compare W2/R4 with W3/R1. Both spreads are zero.
   Only W2/R4 has a positive signal range. Select **Peak amplitude**, then **By condition**.
   Select the rightmost dot. Check W2/R4, then visit its trace. Return to **Values**.
   In **Cycles and plateaus**, check the 4 s between its troughs and its missing **Peak interval**.
   Compare known time and complete cycles before interpreting the two fractions.
   In **Spectrum and timing**, check the edge flag on W2/R4 and zero total power without a peak on W3/R1.
   Return to **Overview** and inspect **Peak interval**. Sort again by raw mean.
5. Open [**Relationship**](../../docs/features.md#check-timing-against-the-spectrum).
   Check eight pairs from four ROIs. Find the spectral peak with no reference interval in **X only**.
   Set X to **Peak amplitude** and Y to **Peak interval**. The same W2/R4 pulse now sits at the right of **X only**.
   Open its trace. Return and choose an overlapping pair. Verify the selected key in **Values**.
6. Choose **Window order**. R1 goes from 10 s to 20 s at the first switch.
   R2 goes from 20 s to 10 s at the second. Check that R3 has no line through the exclusion in B.
   Select R2 in W3. Visit its trace and return to **Values**. Verify the sorted row and the selected window.
7. Follow the [worked comparison](../../docs/compare.md) from **Available in both**
   to the matching rows. Check that the caption keeps the ID count and repeat rule visible
   at 960 × 620 pixels. Explain the [different sets of rows](../../.context/design/comparison.md#the-case-that-catches-a-wrong-pairing).
8. Reopen the saved project. Export with the donor count open.
   Run the example on that export. Match each side of each change to its original
   observation, units, value or reason, settings and saved revision.

## Watch a first use

Use this when someone other than the developer tries OscarKit for the first time.
The [roadmap](../../.context/roadmap.md#next) says when. Ask one person to
work on their own computer, outside a checkout.

1. Build the wheel into an empty folder. Add the guides, a fresh
   [practice project](#compare-saved-features) and the comparison example from
   the same commit.
2. Give each task before showing its worked answer.
3. Record where the person hesitates or predicts something different.
4. If a task fails, change the smallest part that explains the failure and
   repeat that task.

| Task | Check | What it could change |
| --- | --- | --- |
| Install and start the desktop from the guide | It opens without help | The installation decision |
| Reopen a folder project and find a missed sample or clock reset | The import report leads to the worksheet row | Which import warnings stay visible on **Traces** |
| Follow a value to its source | They find the [practice peak](../../docs/getting-started.md) in the export | The selected row's details |
| Explain a raw zero beside an unavailable spread | They name the zero divisor | Which values and evidence belong together |
| Label a window, then find missing labels and metadata | They use **Condition** on **Traces** and check **Cohort** | Where to prompt for missing information |
| Find an exclusion with optional layers hidden | They give its reason and scope, and distinguish markers from complete cycles | The trace controls and summary |
| Find a baseline setting | They predict which readout changes and judge the effect | The settings editor, and the priority of sensitivity evidence |
| Compare A → B → A | They name the ROIs that support each switch, and explain why **Available in both** includes more. They distinguish donors from rows. | The comparison view |
| Predict an export with a count open | They expect every planned observation, and find them in the files | Whether the export command should state its scope |
| Return after a break | Notes and reasons let them recall what they did and why | Whether to track inspection |

Ask how they read *amplitude*, *segment*, *censored* and *support*, and whether
they think in minutes or seconds. If two people disagree about a result, compare
their samples, rows and conclusions on the same case. A misread label needs a new
label. Different intended quantities need both definitions kept visible.

## Check ROI positions

```powershell
uv run python -m tests.desktop.traces --roi-map .scratch/inspector-map.xlsx
uv run oscarkit-inspect .scratch/inspector-map.xlsx
```

Check the file name under **Recordings** and one full-length window.
Click R2 in the map. The highlight moves up and to the right. Click
inside R4 and choose R4 from the overlapping ROIs. Check the selection
in the tree. Press Esc on the next overlap to cancel. R4 and R5
lie inside R1. **Assign subregions…** offers R1 for both. R6 and R7
lie outside the larger boxes. Both start at **Pending · no features**.
Apply the suggested links and save. In **Features**, choose **Review ROI**.
The tree should select R6. Choose **Review ROI parent…** and exclude it
for an ambiguous parent. Undo and check that **check parent** returns.
R8 has a trace and no box. R9 has a box and no trace, so it has no entry. Save the project
and reopen it without the workbook. Check the same positions. Switch to
a recording without geometry and check that the lists fill the pane.

### Check recorded outlines

Create two new recording folders with the same workbook name.

```powershell
uv run python -c "from pathlib import Path; from tests.workbooks import write_roi_pair; root=Path('.scratch/outline-pairs'); root.mkdir(parents=True); write_roi_pair(root/'A'); write_roi_pair(root/'B', reverse=True)"
uv run oscarkit-inspect
```

Choose **File → New project from acquisition folders…** and select `.scratch/outline-pairs`.
Keep the outlines in A. Choose **Workbook only** in B. Choose **Create project**.
Check that **Features** and **Diagnostics** are available. In A, select the
diamond. Click in the cutout of the L and check that R2 stays selected.
Click its left arm and check that R1 has a 12 s cycle. In B the columns
are reversed. Attach the outlines for B and check the same cycle on R1.
Save and reopen. Both maps should show **Recorded**.
[Automated checks](test_folders.py) also cover cancellation and conflicting files.

## Keep the review passes separate

Use the same selection in **comparison** for the first three passes.
Keep A selected for **R3** and **ratio**. Follow the same action through
the screen and the corresponding test in the table above.

| Pass | Try | Human judgment |
| --- | --- | --- |
| Display and navigation | Fit A, fit all, hide **Explorer**, compare separate and overlaid traces. Toggle **Detector panel** and **Spectrum** independently. | Can you identify the selected window, its other exposures and the signal used for each point? |
| Measurement settings | Preview a change to the ratio baseline or smoothing. Check intensity, switch windows, revert, then apply and undo. | Is it clear which readout changes and which settings affect the project? |
| Underlying measurement | Trace one event back to a detector sample and one spectral peak back to its frequency bin. Compare with the interrupted and flat controls. | Can you explain a gap or missing value from the displayed evidence? Check values against the library and export. |
| Curation | Trim both edges and check a mark crossing on the workbook. Exclude an ROI, then its window. Restore just the window. | Is the scope of each change clear before accepting it? Can you find the remaining exclusion? |
| Single recording and saved project | Start with the practice recording. Export one readout, save a project and reopen it. Compare a preview, applied settings, saved settings and local view choices. | Can you predict which observations, settings and exclusions the next export will contain? |

Run the last pass separately with a disposable project. Follow the
[saved project example](../../docs/getting-started.md#save-your-edits-and-reopen-them)
and check one exported event against the screen after restarting.

## Check inclusion and notes

Use **comparison**. Add a note to R3 in one window and exclude R3 throughout
the recording. Exclude the recording, save and reopen. Restore just the
recording. R3 stays excluded across windows. Its parent R1 and sibling R4
keep their own decisions. The note appears in the original window.
[Four-scope test](test_inclusion.py)

## Check a cohort save

Change a note on one recording and exclude one ROI in a window of another
recording. Check the recording IDs, scopes and values in **Save project**.
Cancel, undo the exclusion and check that only the note remains. Save,
close and reopen. Verify the note, the selection, and the input copies
under `raw/` for imported files. Run the [save checks](test_save.py)
for interruption of the GUI workflow and the [archive checks](../contracts/test_archive.py)
for conflicts and recovery.

## Browse a larger project

Use this [manufactured project](traces.py) for the navigation pass. Use
a new folder for each fresh trial.

```console
uv run python -m tests.desktop.traces --cohort .scratch/inspector-cohort
uv run oscarkit-inspect .scratch/inspector-cohort
```

1. In **Run-01**, expand **R1** and select **R8**. The first recording has
   seven top-level ROIs and three children each. Ctrl+Down should take
   you to **R9**. Press Alt+Up and Alt+Down with the tree focused.
   Neither should move the selection. Press Ctrl+Up to return.
2. Select **W2**, then **W4**. Both say **Low**. Only the first excludes
   R8. Hover over its tree row in W2 for the reason. Check that W4 has
   a measurement for R8. Check both summaries.
3. Select **Run-02**. Its R8 belongs to R2. Visit **Run-24** with no marks and one window.
   **Run-25** has four marks and five initial windows. Return to **Run-01**
   and check **W4**, **R8** and both readouts.
4. Choose **Settings → Measurement settings…**. Preview one change for
   intensity. Visit another recording and switch settings tabs. Check the
   scope shown by the dialog. Cancel and check that the draft is clean.
5. At laptop size, resize the three lists. Hide **Explorer**. Confirm
   you can identify the target before editing. Close and reopen the
   project on the same computer to check selection recovery.

### Extend a project

Use the two acquisition folders above or the
[folder tests](test_folders.py). Open one workbook. Choose **File → Add recording…**
and select the other. Give it a distinct recording ID. Verify **Cohort**
shows both. Undo the addition. Check that the first recording still shows
its trace. Redo, save and reopen. Check both input copies under `raw/`.

### Check the recording table

Use the same larger project. Choose **Cohort** with **Run-01**, W4 and
R8 selected. Compare two readouts of each ROI with the counts in the
[cohort tests](test_cohort.py).

1. Check 25 recordings and 110 windows. The first 23 recordings each
   have two **Low** windows. Run-03 excludes the second. The **Low** row
   still counts 23 recordings and 46 windows.
2. Choose **donor** for **Biological unit**. Each pair of consecutive
   recordings shares a donor. The **Low** row counts 12 units.
3. Select **Run-24**. It has no marks and one unlabelled window.
   **Run-25** lacks recording metadata. Its five windows contribute
   one missing donor ID to **Unlabelled**. Check the last row after
   resizing to 960 by 620 pixels.
4. Select **Run-01** in the explorer. Choose **Show traces**.
   Check W4 and R8. Return to **Cohort** and check the donor choice.
   Browsing and counting leave **Save project** disabled on a clean project.

### Compare the design

1. Set **Biological unit** to **donor** and **Group by** to **treatment**.
   Select **Known units** under **Count**. **Low** has 11 donors in Vehicle
   and 12 in Treatment. Each of the first 11 donors has both treatments.
   **All groups** must say 12.
2. Select that total. Look for 23 recordings and 46 windows.
   Open **Show windows…**. Check W2 and W4 on Run-03. W4 stays excluded.
   Close the dialog and switch **Count** to **Windows**. Check 22 and 24.
3. Under **Known units**, check **Unlabelled**. **Missing** has zero known
   units. Treatment has no such window and shows a dash.
4. Choose **Protocol**. Compare the four-window and five-window sequences.
   Run-03 still groups with the other five-window recordings that have
   those conditions. Return to **No grouping**. Check the original selection.
   The [matrix test](test_cohort.py) also checks coincident group assignments.

### Enter recording metadata

Use the same project at 960 by 620 pixels. Check [metadata entry](test_metadata.py)
separately from browsing. Try the last row so the recording ID must stay visible.

1. Choose **donor** for **Biological unit**. In **Columns**, hide **Marks**
   and **batch**. Check that the number of units and save state stay the same.
2. Open **Edit metadata…** on Run-25. Check its five unlabelled windows
   under **Protocol**. Enter `d0` under **donor**. Press
   Down and Escape. Check that the cell still says `d0`. Choose `D01`
   from the list. Add **group** and type `001`. Apply and check that
   the known unit count stays at 12 and the missing ID count falls to zero.
3. Remove **group** and cancel the dialog. Check that `001` remains.
   Undo the original edit and redo it. Save, reopen and check the field
   and its value against `metadata.group` in the exported inventory.
4. Compare entry by typing and by choosing suggestions for a repeated group.
   Try a new ID with the same prefix. Check for accidental substitutions,
   corrections and time spent searching before changing the suggestion rule.

## Open a repeatable project

From the checkout, run these commands. Choose a new folder to keep any
edits from an earlier trial.

```console
uv run python -m tests.desktop.traces .scratch/traces
uv run oscarkit-inspect .scratch/traces
```

The [generator](traces.py) uses two readouts sampled every 6 s. The ratio
uses subtraction. Intensity uses fractional change. Both have a fitted
baseline and a smoothed detector input. The settings exercise the display.

1. In **comparison**, choose **R3**. Window A covers 1–27 min and B covers
   32–58 min. Each has 261 samples including both ends. The signal drifts.
   The intensity wave is inverted and delayed by four samples. Compare the
   selected ROI and the other traces after correction too.
2. With **A** selected, open **Settings → Baseline for ratio**.
   Choose **Subtract constant**. Reopen the submenu.
   Choose **Anchored filter, subtract** again. The corrected trace returns.
   Intensity still uses fractional change.
3. Turn on **Overlay**. Open **Point types…** and enable
   **Upward crossings**. The points appear on both traces in the overlay.
   Turn **Show points** off and on. The same crossings return.
   Hover over an intensity crossing in B. Check B, R3 and intensity in the
   tooltip. Clicking the point leaves A and R3 selected.
4. Close **Point types**. Press Ctrl+9, then Ctrl+Right. The view fits A,
   then B, keeping R3. Press Ctrl+0. The full recording returns with B
   still selected. Only the selected ROI has corrected traces in both windows.
5. Turn off **Overlay**. In **controls**, choose **long** and
   **R1**. A sine wave repeats every 240 s.
   The source clock jumps from 354 s to 366 s. Zoom in and check
   that the line breaks. This step is within the analysis gap limit of 60 s.
6. Select **R2**. The trapezoid has no values between 720 s and 840 s.
   This exceeds the baseline interpolation limit. The raw samples remain
   visible on both sides. Select **R3** and check for zero peak events.

Compare coordinates and units, then inspect the rendered plots at the same
window size. A screenshot can show clipping or clutter. It cannot establish
the sample index or the identity of an event.

In **comparison**, inspect R3 in both readouts. Match the raw samples,
corrected signals, detector inputs and marker coordinates to the returned
results. Check that each calculated window keeps its fitted baseline
visible above its corrected signal when you switch between A and B.

## Open the marked workbook

Generate the workbook once. Use the second command to repeat the task.

```console
uv run python -m tests.desktop.traces --workbook .scratch/inspector-rows.xlsx
uv run oscarkit-inspect .scratch/inspector-rows.xlsx
```

1. Choose **Protocol mark** for **Default for listed rows**. In **Use row as**,
   change only row 28 to **Sample**. Choose **OK**.
2. Check the dashed lines at 90 s and 213 s. Row 18 retains a measurement
   at 90 s. The line breaks at the missed sample at 150 s.
3. Check for three windows. W1 ends at 84 s and W2 starts at 90 s.
   Select W2. Set **End** to 216 s. W3 now starts at 222 s.
4. Undo once. Check that W2 ends and W3 starts at 213 s. Redo once.
   Check for 22 sample times from 90 s through 216 s at 6 s intervals,
   including the missed sample. Save and reopen. Check the mark at 213 s and both edited bounds.
5. Label the windows Low, High and Low. Use the suggestion for the second Low.
   Check all three labels above the raw trace. Exclude W3 under **Inclusion and notes → Window**.
   **Cohort** keeps both occurrences of Low in order, with W3 marked excluded.
