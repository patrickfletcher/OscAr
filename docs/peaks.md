# Understand the peak measurements

A peak time tells you when the measured signal reached a local maximum.
The detector needs to see the signal fall before it can confirm that
maximum. In the [practice recording](getting-started.md), the maximum
is at 315 s and the confirming sample is at 345 s. Use the first time
to locate the peak on the trace.

## Read a pulse on screen

Choose **Explorer** to show or hide the recording list, window list and
ROI tree. Drag the dividers to resize them. Choose a recording, then
expand a parent under **ROIs** to see its children. Selecting a window
keeps the same ROI. Returning to a recording restores its last selection.

On **Traces**, the window title identifies the current recording, window and ROI.
Hide **Explorer** to give the plots more space. Your selection then appears
above the traces too.

| To do this | Use |
| --- | --- |
| Fit the traces, compare readouts or show event points | Toolbar or **View** |
| Trim a window or exclude an ROI | Buttons above the plots |
| Preview project settings | **Measurement settings…** beside the tabs, or **Settings…** on a single file |
| Choose which points to show | **Point types…** on the toolbar or under **Settings** |
| Check when the plateau detector classified the signal as high or low | **View → Plateau states** |
| [Check level, spread or timing](#check-a-saved-feature) in a saved project | **Features** and **Diagnostics** |
| Open, save or export | **File** |

Each readout starts with its own plots. The upper plot shows the recorded samples.
Zoom in to see the
individual dots. The lower plot shows the corrected signal.
Read each signal's peak measurements below the plots. **Pending** means the inspector is calculating the result.
You may see it again when you return to an older selection.
The inspector limits how many earlier measurements it keeps in memory.
Your edits and undo history remain available.
A failed calculation leaves the recorded samples visible.
For a single file with several readouts, **File → Export result…** asks which readout to export.
**Export project…** uses all saved readouts.
The status bar identifies the saved revision or the single result being exported.
You can inspect another trace while the files are written.
Wait for the destination to appear before saving, switching projects or closing.
If the export fails, check the message and try again.

A line breaks when the time step exceeds 1.5 sampling intervals.
A shorter analysis gap limit also breaks the line.
A longer gap limit can keep the samples on both sides in one measured segment.

When you smooth the detector input, a thin line shows what the detectors
received. The wider, fainter line shows the corrected signal before smoothing.
Choose **Detector panel** on the toolbar to move the detector
input and its event points to their own plot. This works with separate
and overlaid readouts.

A missing value, a gap or an [unbridged exclusion](#check-an-interruption) ends a segment.
By default the detector uses the longest segment by
duration. If two tie, it uses the earlier one. The inspector starts with
**Baseline** set to **None** when you open a file without settings.

Open **Baseline** above the traces. Find the readout you want to change.
The menu marks the active choice. **Edit baseline…** opens that readout in **Measurement settings**.
Use **Apply to draft** to keep the previewed fit.
You can also find the same choices under **Settings**.

**Subtract constant** subtracts the mean of the usable samples in each
observation. The shortcut changes the draft across all recordings for that
readout. Use **Edit → Undo** to reverse it. The menu keeps the last custom
fit for each readout while the project is open. Select that fit again to
restore its settings. **Save project** stores the active choice.

For fitted baselines and measurements relative to
fluorescence intensity, see [Choose what a change in signal means](baseline.md).

Triangles mark maxima and minima. The detector confirms each turning point
when the signal reverses by more than the chosen threshold. A hollow triangle
marks a turning point cut off by a boundary. For example, a high point near
the end can remain unconfirmed when the recording stops. The table retains it
and marks it as censored.

### Follow one ROI across windows

Choose the ROI in the tree. The [ROI map](import.md#locate-an-roi) follows
your selection when the recording has matching boxes.
Use these shortcuts in **Traces** and **Cohort**.
In **Features** and **Diagnostics**, the arrow keys stay with the table.

| To move between | Use these keys |
| --- | --- |
| Windows in time order | Ctrl+Left or Ctrl+Right |
| Top-level ROIs, or siblings of the selected child | Ctrl+Up or Ctrl+Down |
| Recordings | Alt+Left or Alt+Right |

Choose **Fit window** (Ctrl+9) to fit both axes to the selected window.
The view follows the window as you move between exposures in this recording.
**Fit all** (Ctrl+0) shows the full recording and stops following.
The selected window stays the same. Each baseline, event and measurement
still belongs to its own window.

Expand a parent and select a child to move among its siblings. Select a top-level ROI to resume moving among top-level ROIs.

With **View → Context ROIs** on, a child ROI appears alongside its parent
and siblings. The dashed gray trace is its parent. The corrected comparisons
cover the selected window. For a top-level ROI, the upper plot shows other
top-level ROIs.

Choose **Overlay** to compare timing on two independent scales.
Both traces are solid. Match each trace to the color of its axis.
The heading identifies the left and right readouts.
Dashed lines on the raw plot show the fitted baselines in the matching colors.
Choose **View → Fitted baseline** to hide or restore the fits.
This changes only the display. A readout with **None** has no fitted line.
If you requested a fit and see no line, check the window summary for unavailable measurements.
If lines coincide, turn off **Overlay** to inspect each readout separately.
After baseline correction, each vertical axis centers on zero when fitted.
**Lock overlay scales** holds the scales as you change ROIs.
Both fit commands reset the scales even when locked.

Use **Show points** to hide or restore event markers.
Choose **Point types…** to select detectors, maxima, minima and crossings.
Visible markers update immediately. Your layout and zoom stay in place.
While markers are hidden, your choices apply the next time you show them.

In the overlay, each marker matches its trace and vertical axis in color.
Separate plots show a marker count for each window above the traces.
The summary below the plots reports the peak detector's measurements.
Hover over the summary to check both detectors for the selected window.
Changing the visible points leaves the measurements alone.
Several markers can belong to one cycle.
Two complete cycles separated by a break give zero usable crossing intervals.
The mean then stays blank. A mean based on too few consecutive intervals
appears with the number required.

Hover over a point to see its window, ROI, sample, time, threshold and cycle.
**Cycle unassigned** means the detector assigned no cycle number to that point.
You can inspect points in other windows without changing the window or
ROI you selected.

OscarKit remembers display choices for each saved project on your computer.
Changing **View** leaves the project's measurements and export settings alone.

### Inspect plateau states

Choose **View → Plateau states** to see the plateau detector's decisions over time.
The display starts off. It works even with **Show points** off.
Look below the corrected signal or below **Detector panel** if you opened it.
In **Overlay**, read the **Left** and **Right** rows separately.

| What you see | What it means |
| --- | --- |
| Upper or lower line | The detector classified the signal as high or low. |
| Vertical step | The detector measured a transition between known states. |
| Dotted middle line | The signal started between thresholds. The state remains unknown until a crossing. |
| Open circle | The boundary is uncertain (censored). A segment edge, an excluded span or an unknown starting state can cause this. |
| Blank | The detector reports no state here. Select the window and check its status below the plots. |

If the measurement finished without any states, hover over the blank row for the reason.
Hover over a state to read its original times, even after zooming.
Only complete states contribute to the mean high or low [state width](glossary.md).
Known portions of censored states still count toward high-state occupancy.
Check the times and both censoring flags in `states.csv`.

### Check an interruption

Choose **View → Segment strip** to check interruptions below the raw plot.
Choose **View → Excluded sample markers** to find excluded samples on the raw trace.
Both start off. The summary still reports how many samples you excluded.
**Segments** shows the samples selected for the detectors.
In the overlay, read the **Left axis** and **Right axis** rows separately.
Hover over a line or symbol for times and details.

| What you see | What it means |
| --- | --- |
| Solid line | A run of retained samples in a selected segment. Hover to identify the reference segment for the spectrum. |
| Thin gray line | These times lie outside the selected segments. Other measurements, such as the raw mean, can still use retained samples here. |
| Break between segments | A missing value, a gap or an unbridged exclusion interrupted the signal. A cycle cannot join two segments. |
| Cross on the raw trace | A sample exclusion removed this value from analysis. Hover for the reason. |
| Cross on the strip | The excluded span has no bridge in the selected segments. |
| Circle on a dotted line | A bridge keeps both sides in one segment. The excluded time contributes no observed duration. |

Suppose the clock advances by 6 s per sample.
The project excludes samples at 144 s, 150 s and 156 s.
The span runs from 138 s to 162 s, between the two retained neighbors.
It takes a **Maximum bridge** of at least 24 s to join those runs.
Find that setting under **Measurement settings… → Shared → Sampling**.
The raw plot keeps the three values. The detector trace leaves them blank.
Hover over the circle to check the observed duration of the whole segment.
A segment lasting 240 s with this one bridge has 216 s of observed data.
Cycles that cross the excluded span stay out of the summaries.

Use `segments.csv` to check selected runs and `manifest.json` to check excluded spans.
With several panels open, scroll the plots if the spectrum falls below the screen.

### Exclude or restore samples

1. Select the ROI and window. Choose **Inclusion and notes → Sample exclusions…**.
2. Choose the readout. Click the raw trace to select one sample.
   Drag an edge to extend the selection. Both endpoints count.
   Use **First sample** and **Last sample** for exact adjustments.
   Sample numbering starts at zero for the recording.
3. Check the times, count and affected windows. Choose **Fit all** to see
   the whole recording. A selection can extend across windows.
   **Windows none** means the samples fall outside the current windows.
4. Leave **All ROIs** clear to affect only the selected ROI.
   Enter the reason and choose **Exclude samples**.
5. Check the excluded count below the plots. Save the project to keep the rule.

To revise a rule, choose it from the list at the top of the dialog.
Change its reason or bounds and choose **Update exclusion**.
For a rule after each gap you can edit the reason.
Choose **Remove exclusion** to restore samples.
Other rules still apply where they overlap. Check the reasons above the input box.
Excluding an [entire window or ROI](#exclude-or-restore-measurements) affects every readout.

In Python, use `Draft.set_sample_exclusions` with the complete list of rules.

### Edit a window

1. Check the [initial windows](import.md#check-the-initial-windows).
   Both ends include samples at those times.
2. Choose a row under **Windows** or click the shaded interval on a raw plot.
   The selected window has stronger shading and two round grips.
   Other windows have faint edges. Hover over a dashed protocol mark
   to see its label and time.
3. Drag either edge on the raw plot. Check **Start** and **End** above
   the plots. The summary shows the sample count and included times while
   you drag. A time between samples stays where you placed it.
   The count includes recorded times with missing values.
   The inspector disables **Undo** and **Redo** while you drag.
4. Release the edge. The inspector updates all ROIs in each affected window.
   Their markers disappear during the edit and return as measurements finish.
   **Edit → Undo** restores all the bounds from before the drag.

Type a time and press Enter for an exact bound. Each arrow beside the
field moves that bound to the previous or next recorded sample.
The arrow skips missing times on the recording clock.

Extend a window into its neighbor to move both edges together.
For example, suppose samples arrive every 6 s.
If you extend W1 through 216 s, W2 starts at 222 s.
Trimming W1 inward leaves unused samples. W2 keeps its start.
Each window needs at least one sample. Check the message above the traces if the edit stops.

**Add window…** becomes available when you trim samples out of a window.
It suggests the first unused stretch. An excluded window still occupies
its samples.

Enter the solution or exposure in **Condition** above the trace.
Choose a suggestion from this project or type a new label. Press Enter.
Check the label in **Windows**. It also appears above the raw trace
when it fits. Zoom in to see labels on short windows.
A blank condition appears as **Unlabelled** in [Cohort](import.md#check-a-cohort).
Repeated conditions keep separate window IDs.

A solution can reach the sample after the valve changes.
Drag across a protocol mark to adjust the window. The original mark stays in place.
The inspector records the crossing with the window.
You can add a note under **Inclusion and notes → Window**.

### Exclude or restore measurements

Select the recording, window and ROI first. Choose **Inclusion and notes**
above the traces or under **Edit**. The menu shows each decision separately.
All four choices affect every readout.

| What happened | Choose this scope | Measurements affected |
| --- | --- | --- |
| A problem affected the acquisition | **Recording** | All windows and ROIs in this recording |
| A solution change failed | **Window** | All ROIs in this window |
| One ROI missed its target throughout | **ROI throughout recording** | Only this ROI, in every window of this recording |
| An object moved out of its ROI for one exposure | **ROI in this window** | Only this ROI in this window |

1. Check the recording name and the scope at the top of the dialog.
2. Clear **Include in measurements** and enter a reason. Check it again to restore that scope.
3. Add a note if useful. You can keep notes on included data.
4. Choose **OK**. Check the explorer and the reasons below the plots.
   Hover over a list entry to read its notes.

Use the same menu to restore measurements after you save and reopen the project.
Restoring a recording keeps all separate window and ROI exclusions.
Parent and child ROIs have independent decisions.
To restore a window and an ROI excluded within it, check **Include in measurements**
for both **Window** and **ROI in this window**.
The explorer shows which ROIs remain excluded. The summary gives the reason.

**Export result…** is unavailable for an excluded selection.
Choose **Save project**, then **Export project…** to keep excluded rows
and their reasons. Their measurements are blank.

### Change measurement settings

To preview a change on a particular feature row, choose **Show trace** first.
Opening the editor from **Features** or **Diagnostics** selects the displayed readout.
It leaves the trace selection in place.

1. Choose **Settings → Measurement settings…**. Select the tab for the
   readout you want to change. Its baseline and detector settings apply
   across recordings. **Shared** includes the spectrum settings for every readout.
2. Choose a **Baseline method** and **Correction**. A fit with no
   correction shows the baseline and leaves the measured values on their
   original scale.
3. Choose **Detector smoothing** to change the input to both detectors.
   **Fixed** needs a cutoff. Use the unit beside the field. With time in
   minutes, 1 cycle/min equals 1/60 Hz.
4. Pause after typing to see **Preview** below the plots. Move between
   windows and ROIs to compare the effect. Check which readouts and
   how many recordings the change affects.
   **Revert** restores the settings from when you opened the dialog.
   **Apply to draft** makes one edit. **Edit → Undo** reverses it.
5. Choose **File → Save project** to keep the settings with the recordings.

**Cancel** closes the dialog and removes the preview. Finish the dialog
before trimming windows. During a preview, **Export saved project…**
uses the last saved settings. It is available only for a project without
unsaved edits. For a single recording, finish the dialog before exporting.

Under **Shared**, enter the shortest and longest target periods, separated
by a comma. With time in minutes, `1, 10` covers periods from 1 to 10 min.
Leave the range blank to remove the target. The target limits the search
for the spectral peak. **Estimator** shows **Hann (fixed)**, the supported spectrum method.
Each fixed band has its own frequency limits. Choose **Primary band** from the names in the table.
**No matching band** means the saved name has no corresponding band. Choose a defined band to measure its relative power.
**Advanced** shows additional parameters and space for a settings note.

### Choose a minimum range

Two settings answer different questions. `minimum_range` decides whether
a whole segment varies enough to examine. Its default is **zero**. Any
positive difference between the chosen range limits passes that check.
A truly flat segment gives zero peaks and a blank interval. The original
and corrected samples remain available.

If a quiet control spans 0.02 ratio units, for example, setting
`minimum_range = 0.02` skips segments whose selected range is that small
or smaller. A noisy segment that contains one large pulse can still pass.
Use `minimum_reversal` to require a minimum rise or fall for **each**
turning point. The reversal threshold is also 0.35 of the segment's range
by default (`reversal_fraction`). One large pulse can therefore hide smaller
ones. In a manufactured trace of five pulses, with heights 1, 1, 4, 1 and 1,
the detector reported 3 events and no cycles. Five pulses of height 1 gave
17 events. `minimum_range` and `minimum_reversal` use the detector input's units. Start from a
quiet interval recorded and processed in the same way as the signal of interest.
Regions of interest (ROIs) of different sizes can have different noise
levels. Check a proposed threshold across representative ROIs before
applying it across recordings.

The practice recording's `settings.toml` sets `minimum_range = 0.5` in its
`[readouts.ratio.detector_input]` section, with a note that says why. At
zero, a baseline fitted to an exactly simulated drift can leave enough
roundoff to count apparent cycles. A positive range in the detector input's
units can suppress these. The export manifest records the settings used.

### Smooth only the detector input

Smoothing is off by default. If fast fluctuations obscure a pulse, you
can set a fixed low-pass cutoff in the settings file. For a cutoff of
0.02 Hz, add the last two lines below to this section of the practice
recording's `settings.toml`.

```toml
[readouts.ratio.detector_input]
minimum_range = 0.5
smoothing = "fixed"
lowpass_cutoff_hz = 0.02
```

This is a second-order Butterworth filter applied forward and backward.
A steady sine wave at the cutoff retains half its amplitude away from
the ends. Inspect whether the filter also reduces pulses you care about.
The thin line over the corrected signal shows the filtered detector
input. The peak markers use that input. The summary shows the fixed cutoff.
The [power spectrum](spectrum.md) uses the signal before detector smoothing.

Each measured segment has its own filter grid. A long gap ends a segment.
A segment too short for the filter, or sampled too slowly for the cutoff,
gives unavailable counts. In `segments.csv`, its `status` and `smoothing`
columns give the reason, such as `filter_unsupported`. Other supported
segments can still contribute.
[SciPy forward-backward filter](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.sosfiltfilt.html)

`smoothing = "spectrum_guided"` sets each segment's cutoff from the adaptive
peak of its own spectrum instead: four times the peak frequency, at most 0.8
of the Nyquist frequency. A segment without an adaptive peak is measured
unfiltered, and `segments.csv` reports its `guide_status`. Pure noise can still
produce an adaptive peak, so compare the guided result with the unfiltered
trace. The [glossary](glossary.md) defines the adaptive peak.

### Complete cycles

A complete cycle runs from one confirmed trough to the next, with a confirmed
peak in between. Its amplitude is the peak value minus the average of those
two troughs. In **Point types…**, check **Upward crossings** and
**Downward crossings**. The extra points show where the signal crosses
a chosen fraction of that amplitude above the troughs.
The default is halfway up the pulse. A crossing time can fall between two
recorded samples.

To use both sides of a break, open **Measurement settings… → Shared**.
Under **Support**, set **Detector segments** to **All segments**.
Check the preview before applying the change across the project.
The inspector draws each selected segment separately.
The equivalent setting in a file is `policy = "all_segments"`.

```toml
[project.support]
minimum_intervals = 2
policy = "all_segments"
```

For the practice recording, open a terminal in the example folder and run
`oscarkit-inspect recording.xlsx --mapping mapping.toml --settings settings.toml`.

If you see one complete pulse on each side of a gap, the pulse count is two.
The time between matching crossings stays blank because each segment has only
one pulse. Saving the project keeps your choice for the next session.
If a segment has only one sample, the other segments can still supply a
count. `peak_n_unanalyzed_segments` in the feature table counts the segments
that could not be measured.

### A marked interruption

In Python, pass an exclusion mask for the affected readout when building
the observation. The default `bridge_max_s = 0` keeps the two sides separate.
If you know a short run of marked samples is an artifact, set a maximum bridge
width in seconds under `[project.sampling]`. Measure that width between the
retained neighbors. Unmarked missing samples and long acquisition delays still
break the signal.

A bridge lets the detector follow a pulse up to the interruption and resume
on the other side. Missing time contributes no measured duration. A cycle
that overlaps the marked interval contributes no amplitude, count or interval.
`cycles.csv` keeps that cycle with status `crosses_exclusion`. The export
manifest lists each excluded span and the excluded samples.

## Check a saved feature

Save the project. One recording is enough. You can leave the condition and recording metadata blank.
**Diagnostics** and **Features** use the saved revision shown above the table.
Both views hide results during a settings preview or while you have unsaved edits.
Cancel the preview, undo the edits or save the changes to see results again.

1. Open **Features**. Choose a **Readout**.
   If your project has child ROIs, choose which level to inspect.
2. In **Values**, choose a [**Bundle**](#choose-a-bundle). Adjust it with **Columns**.
   Each row represents one recording, window and ROI for the selected readout.
   Select a column name to sort. Missing values stay at the bottom.
3. Select a value. **Inspect** names the feature explained below the table.
   A dash means the calculation yielded no value. A zero is a measurement.
4. Choose **Window order**. Find the same observation in the highlighted cell.
   Choose another recording if needed. Each row follows one ROI across successive windows.
5. Select a point or a missing value. Choose **Show trace** to open that window and ROI.
   Return to **Features** to resume at the same observation.

To compare readouts, change **Readout** and check the units in the column headings.
Switching readouts or saving edits clears the count filter.
OscarKit keeps the same recording, window and ROI selected if they still appear together.
Otherwise, it selects the first row.

**Show value bars** draws a bar behind each number, from zero to that value.
Compare lengths within one column. For example, a 20 s interval has twice the bar length of a 10 s interval.
Each column keeps its own scale when you filter rows.
In **Window order**, all ROIs use the same scale for the selected feature.
The horizontal spacing represents window order. The time between windows can vary.
Lines break at missing values, exclusions and windows outside the selected count.

### Choose a bundle

Start with windows you trimmed to represent sustained activity.
A bundle changes the columns you see. Each feature keeps its own available count.
**Overview** opens with raw mean, spread and both mean crossing intervals.

| Question | Bundle | What to compare |
| --- | --- | --- |
| Did the level shift or did the pulses grow? | **Level and variation** | Compare [raw mean and median](#compare-level-and-variation) with corrected spread, signal range and mean peak amplitude. |
| Did cycles slow down or spend more time high? | **Cycles and plateaus** | Compare [both crossing intervals](#check-crossing-intervals-across-recordings), trough-to-trough time, peak amplitude and [high-state occupancy](#compare-time-in-the-high-state). |
| Does the strongest spectral component follow the detected cycles? | **Spectrum and timing** | Compare [total power and spectral period](#compare-the-spectrum-with-the-detectors) with both detectors on the reference segment. |

Choose **Columns** to combine features. Choosing a hidden feature in **Inspect** adds it to the table.
**Custom** means the columns differ from the starting sets.
Choosing another bundle replaces those columns. It keeps the current rows, settings and [full export](#read-the-tables).

### Compare observations by condition

1. Choose **By condition** and a feature in **Inspect**.
   Each dot represents one ROI in one window. Read its value horizontally.
   Vertical spacing separates nearby dots. All conditions use the same scale.
2. Select a dot. Choose an observation if several dots overlap.
   The solid gold dot marks your selection. Gold rings follow the same ROI in that recording.
   Use **Observation** to select any row with the keyboard.
3. Check the available count for the rows shown. The count below it gives distinct ROIs with a value.
   If you chose a [biological unit](#check-which-ids-contribute), it counts distinct known IDs instead.
4. Under **Without a value**, choose a count and an observation to read its reason.
   Choose **Show trace** to inspect the samples. Choose **All rows** to clear a count filter.

Repeated visits to one condition share a row. For example, A → B → A can give two dots in A for one ROI.
These dots can share a donor. Use **Window order** to check [which visit supplied a value](compare-windows.md).
**Show counts** always opens the full readout and ROI level in **Diagnostics**.

### Compare two features

Do the detected cycles and the strongest spectral component have the same timescale?
Open **Features** in a saved project. Choose one readout and ROI level.

1. Select **Relationship**. Start with **Spectral period** on X and **Ref. peak interval** on Y.
   Both measurements use the [reference segment](#compare-the-spectrum-with-the-detectors).
   Switch Y to **Ref. plateau interval** to check the other detector.
2. Read each point as one ROI in one window of one recording.
   The dashed line marks equal values. Above it, the crossing interval is longer than the spectral period.
3. Select a point or choose a count beside the plot. If points overlap, choose an observation from the list.
   The large gold ring marks the selected row. Smaller rings follow the same ROI in that recording.
   **Observation** also lets you select any row with the keyboard.
4. Read both values and the evidence below the plot. Choose **Show trace**.
   Check the detected crossings, interruptions and [spectral peak](spectrum.md#check-the-selected-window).
   Return to **Features** to resume at the same row.

| Mark for a reference interval against spectral period | What to check |
| --- | --- |
| Circle · **H1** | The crossing frequency matches the spectral peak within the configured tolerance. The point can sit slightly off the line. |
| Diamond · **H2 or higher** | Check the harmonic in the details. A 16 s crossing interval with an 8 s spectral period gives H2. Look for two peaks per cycle. |
| Square · **No match** | Check for missed or extra crossings. Check the length of the reference segment and the spectral search limits. |

Both estimates use the same trace. Spectrum-guided smoothing also uses the spectrum to prepare the detector input.
Agreement alone cannot validate the settings. Use a mismatch as a reason to inspect the trace.
If you find an artifact, record why you excluded [samples](#exclude-or-restore-samples)
or [an ROI in a window](#exclude-or-restore-measurements).

**Both values** counts rows with two measurements among the rows shown.
The next count gives distinct ROIs or [biological unit IDs](#check-which-ids-contribute) contributing those pairs.
An ROI can supply several points. Rows with missing IDs still contribute their measurements.

- **X only** and **Y only** show a single measurement in a shaded strip along its axis.
  For example, one pulse can have a large **Peak amplitude** and no **Peak interval**.
- **Neither**, **Excluded** and **Failed** have no point. Select a count to read a reason.
  Only groups with observations appear.
- **X counts** and **Y counts** open **Diagnostics** for that feature across the full readout and ROI level.
  This selects the feature in **Inspect** and adds its column to **Values** if hidden.
  Follow a count to compare those rows. **All rows** restores the full plot.

Choose any two different features. Selecting the feature on the other axis swaps them.
Changing axes leaves the table columns and [full export](#read-the-tables) alone.
Two values from one row can use different samples. For example, **Peak interval** can combine several segments.
Use **Ref. peak interval** for a harmonic comparison.

### Follow a count

1. In **Values**, select the available count below a column name.
   You can also choose **Show counts** for the feature in **Inspect**.
2. In **Diagnostics**, compare **Planned** with the next four counts for a condition.
   These four counts add up to the planned observations.
3. Select an underlined count to see the contributing rows in **Features**.
   The caption names the count. The column headings still count all planned observations for the readout and ROI level.
4. Inspect another feature on the same rows. Choose **All rows** to clear the filter.

The explorer hides while you inspect saved results. **Traces** and **Cohort** restore your explorer setting.

| Count | Meaning |
| --- | --- |
| Excluded | An inclusion decision stopped measurement. Select the row to see the scope and reason. |
| Failed | A source channel was missing or the calculation failed. |
| Unavailable | The calculation ran but yielded no value for the selected feature. Check the reason below the table. |
| Available | The observation has a value for this feature. A measured zero counts. |

Hover over **Inspect** or **Feature** to find the export column. Hover over the saved revision to see the settings ID.
Filtering these views leaves the [project export](#read-the-tables) complete.

### Compare level and variation

In **Values**, choose **Level and variation**.
Check the units in each heading. The unit `1` denotes a dimensionless value, such as fractional change.

| Value | Samples used |
| --- | --- |
| **Raw mean** and **Raw median** | Both use finite raw samples outside exclusions. Each sample has equal weight. |
| **Spread** | Usable samples include corrected values across all segments before segment selection or detector smoothing. Spread is the 95th percentile minus the 5th percentile. |
| **Signal range** | Maximum minus minimum (P100 − P0) of those same corrected samples. One unusual sample can change the range. |
| **Peak amplitude** | Each complete peak cycle contributes its maximum minus the mean of its bounding troughs. The column gives the mean over those cycles. |

For example, a raw trace of zeros has a mean of zero.
A fitted baseline of zero prevents fractional correction. The spread is then unavailable.
Select each value to check its support.

A brief pulse can leave both percentiles equal. If spread is zero, check **Signal range**.
A positive range means the corrected signal varied. Open the trace to see when.

### Check crossing intervals across recordings

Select **Peak interval** or **Plateau interval** in **Values**.
Both columns give mean crossing intervals in seconds when the detector measured at least one interval.
The peak detector times crossings on successive cycles. **Peak interval** does not measure time between maxima.
**Trough to trough** averages the times between the two bounding minima of each complete peak cycle.
One complete cycle can supply this duration and amplitude. A crossing interval needs two adjacent cycles.
The details show complete cycles, intervals, longest run, sample counts, observed duration, baseline status and reference spectrum status.
A successful spectrum calculation alone says nothing about the number of crossing intervals.

An asterisk marks a mean below the minimum run of consecutive intervals.
In **Diagnostics**, **Meet minimum** counts available means whose longest run reaches that minimum.
For example, one interval of 120 s gives a mean of 120 s.
It falls below the default minimum of two consecutive intervals.
The value remains in the table and export. The minimum alone cannot establish an oscillation.

### Compare time in the high state

Select **High-state occupancy**. The plateau detector divides time high by known high plus low time.
A value of 0.6 means the signal spent 60% of known time high.
Check the known and unknown durations. The bounds assign all unknown time first to low and then to high.
Without known time, occupancy is unavailable.

To give each complete plateau cycle equal weight, add **Plateau · mean up-to-down fraction** under **Columns**.
**Cycle fraction** averages the fraction between the two crossings in each cycle.
Occupancy can include time from incomplete cycles at a window edge. Inspect the [plateau states](#inspect-plateau-states) when the two values differ.

### Compare the spectrum with the detectors

**Total power** integrates the reference spectrum in squared corrected units.
Check the grid duration, window coverage and detrending below the table.
The Hann taper gives samples near the ends less weight. A flat trace can have zero power and no spectral peak.

**Spectral period** gives the reciprocal of the adaptive peak frequency in seconds.
**Edge** flags a peak near a search limit. Check the actual search limits and resolution.
Even a single pulse can give a spectral peak. Open [**Spectrum**](spectrum.md#check-the-selected-window) on the trace before interpreting it.

**Ref. peak interval** and **Ref. plateau interval** use crossings on the same reference segment as the spectrum.
For example, a 20 s crossing interval and a 10 s spectral period give a match at twice the crossing frequency.
Grid resolution uses the time span of the regular grid. The [resolution cells](glossary.md#spectrum) for agreement use the native span.
These spans can differ when the final sample falls between grid points.

| Mark after the interval | Meaning |
| --- | --- |
| **H1**, **H2**, … | The closest tested harmonic falls within the tolerance. H1 is the crossing frequency. H2 is twice that frequency. |
| **No match** | The comparison ran. Every tested harmonic fell outside the tolerance. |
| Interval alone | The detector supplied timing. The spectral comparison was unavailable. |

Counts, sorting and plots use the interval in seconds. A missing match leaves the interval available.
Hover over **Inspect** to find the interval column. The export records matches in
`peak_agreement_matched_harmonic` and `plateau_agreement_matched_harmonic`.
Check each detector's `agreement_status` and `agreement_agrees` columns to interpret a blank match.

### Check which IDs contribute

**Distinct IDs** counts each ROI with an available value once per recording and condition.
To count donors instead, choose the donor field under [**Biological unit** in **Cohort**](import.md#compare-groups).
Select a **Distinct IDs** count to see both the ID count and the number of contributing rows in **Features**.
One ID can supply several rows.
Missing IDs stay in observation counts. Choose two labelled conditions to see how many IDs contribute to both.
Select **Available in both** to inspect the contributing rows.
The caption in **Features** shows how many ROIs or biological unit IDs supplied those rows.
For timing, **Meet minimum in both** shows only rows that meet the interval minimum.

**Any repeat** means either A window can supply a value in an A → B → A protocol.
To check the first switch, look for the first A and B on the same recording and ROI.
One donor can contribute different ROIs to each condition.
Follow the [worked comparison](compare-windows.md) to check both switches in the inspector and recover the changes from the export.

## Read the tables

First check `parent_review` in the project's `inventory.csv`.
An ROI awaiting a [parent decision](import.md#check-roi-parents) has no feature rows.
Use the recording, window, ROI and readout identifiers to match rows across tables.

Choose **File → Include Excel feature workbook** before exporting.
Open `features.xlsx` in the new folder. It contains the same rows and
columns as `features.csv`. Excel keeps text such as `001`, `+/+` and
`#N/A` as entered. Measurements stay numeric.
A blank crossing interval means the detector could not measure it.
Zero events means the detector ran and found none.

This choice starts off. The export still includes the CSV tables.
In Python, install `oscarkit[excel]` and pass `include_workbook=True`
to `Project.export` or `export_results`.

Columns in `features.csv` that start with `peak_` come from the peak
detector. `data_dictionary.csv` in the same folder defines every column.

| Question | Where to look |
| --- | --- |
| When did the maximum occur? | In `events.csv`, find `kind = maximum`. Read `time_s` for the peak and `confirmed_s` for the sample that confirmed it. Both use seconds on the source clock. |
| How many pulses were complete? | In `features.csv`, read `peak_n_cycles`. The separate `peak_n_events` counts individual events, including troughs, peaks and crossings. |
| How large were the pulses? | `peak_amplitude_mean` gives the mean amplitude of the complete cycles in signal units. The `unit` column identifies those units. |
| How long between pulses? | `peak_crossing_to_crossing_mean_s` averages intervals between matching crossings in adjacent complete cycles. The detector uses the direction with the steeper median slope, named in `peak_timing_crossing`. `peak_up_to_up_mean_s` and `peak_down_to_down_mean_s` give each direction separately. |
| How long did each cycle last? | `peak_trough_to_trough_mean_s` gives the mean time from one bounding trough to the other. `cycles.csv` lists each cycle. |

One complete pulse can have a measurable amplitude. It takes a second adjacent
cycle to get one interval between matching crossings. At the default setting,
two adjacent intervals are needed for `peak_timing_enough_adjacent_intervals` to be true.
A blank interval means the detector could not measure that interval. On the
practice control, the range falls below the chosen minimum, the count is
zero, and `peak_timing_status` is `no_crossings`. These results describe the
selected trace under its settings. They cannot establish the biological
cause of a pulse or its absence.

Columns that start with `plateau_` come from the plateau detector. It measures
[high and low states](#inspect-plateau-states) on the same detector input. The [glossary](glossary.md)
defines its terms and each landmark measure.

## Optional Python measurement

This example uses the files created by **Open example…**. Run it in the
example folder with OscarKit installed. The mapping gives the instrument's
ratio channel the name `ratio` and supplies the ROI labels.

```python
from oscarkit import analyze, build_observation, load_settings, read_workbook
from oscarkit.io import load_column_mapping
from oscarkit.model import FromChannel, ReadoutSpec, Window

mapping = load_column_mapping("mapping.toml")
rec = read_workbook("recording.xlsx", mapping, recording_id="recording").recording
ratio = ReadoutSpec(key="ratio", label="Ratio", expr=FromChannel("ratio"), unit="ratio")
window = Window(window_id="example", start_s=15.0, end_s=555.0)
obs = build_observation(rec, window, "R1", ratio)
settings = load_settings("settings.toml")
result = analyze(obs, settings)
print(result.peak.n_cycles, result.peak.timing.crossing_to_crossing_mean_s)  # 3, 120.0 seconds
```

This direct calculation accepts `None` for the whole recording. Project measurements always take a window ID. For a shorter
window, give both bounds in seconds. A sample exactly on either boundary is
included. `result.features()` returns the same row that `features.csv` holds.
The reversal rule builds on the peak detector in the original MATLAB toolbox.
[Original OscAr peak detector](https://github.com/patrickfletcher/OscAr/blob/v0.1.0/peak_detector.m)

The [glossary](glossary.md) defines the other terms used in the tables.
