# Curate a project

Curating means deciding what to measure and what to call it. A project saves
these decisions beside a copy of your data. Nothing here changes a recorded
value, and **Edit → Undo** reverses any step.

| Order | Task |
| --- | --- |
| 1 | [Set the windows](#set-the-windows) and label their conditions |
| 2 | [Leave out data](#leave-out-data) that should not be measured, with a reason |
| 3 | [Link subregions](rois.md) to their parent, if you outlined parts of a cell |
| 4 | [Describe the recordings](#describe-the-recordings) with donor, treatment or batch |
| 5 | [Check the design](#check-the-design), then [save](#save-the-project) |

## Set the windows

A window is the part of a recording that you measure under one condition. It
applies to every region of interest (ROI). Your protocol marks set the first
windows.

1. Select the window under **Windows**, or click it on the raw plot.
2. Drag an edge, or type a time in **Start** or **End** and press Enter. The
   arrows move the edge by one recorded sample. Both ends are included.
3. Type a label in **Condition** and press Enter. Use the same label for the same
   condition in every recording.

- **Trim the settling time.** A solution can arrive after the valve changes. Move
  the start of the window, and the mark stays where it was.
- **Neighbors move together.** If you extend a window into the next one, both
  edges move. No sample belongs to two windows.
- **Repeats keep their own window.** In Control → Drug → Control, both Control
  windows share a label and have different IDs.
- **Add window…** is available when some samples belong to no window.

## Leave out data

Choose the narrowest scope that fits the problem. Every exclusion needs a reason.

| What happened | Choose under **Inclusion and notes** |
| --- | --- |
| The acquisition had a problem | **Recording** |
| A solution change failed | **Window** |
| One ROI missed its target throughout | **ROI throughout recording** |
| An object moved out of one ROI during one window | **ROI in this window** |
| A few samples hold an artifact | **Sample exclusions…** |

1. Select the recording, window and ROI. Choose the scope.
2. Clear **Include in measurements** and enter the reason. Choose **OK**.

To restore the data, check the box again. Restoring a recording keeps the
narrower exclusions inside it. An excluded row stays in the exported tables,
with its reason and no values. A weak or flat trace is a result. Keep it.

**If you are unsure, add a note instead.** The same menu lets you write a note on a
recording, window or ROI and keep it included. Notes are saved and exported.

### Exclude single samples

1. Choose **Inclusion and notes → Sample exclusions…** and select the readout.
2. Click a sample on the raw trace. Drag an edge to select more.
3. Check **All ROIs** if the artifact affects every ROI. Enter the reason and
   choose **Exclude samples**.

The recorded values stay visible on the raw trace. By default the exclusion ends
the [segment](traces.md#check-an-interruption). You can
[bridge a short one](settings.md#measure-across-an-interruption).

## Describe the recordings

Add a field for each fact that holds for a whole recording, such as `donor_id`,
`treatment` or `batch`. You need these fields to group recordings and to build a
statistical model.

1. Choose **Edit → Recording metadata…**.
2. Type a name for the field and choose **Add column**. Use letters, numbers and
   underscores.
3. Type a value for each recording. Leave unknown values blank.
4. Choose **Apply to draft**.

Spell each ID the same way every time. OscarKit treats `A` and `a` as different
and keeps `001` as text. A solution that changes during a recording belongs in
**Condition**, not here.

## Check the design

The **Cohort** tab has one row for each recording. It appears once you save a project
or open several recordings. Check it against [your plan](plan.md) before you compare
anything.

1. Read **Protocol**, the sequence of conditions in each recording. **Unlabelled**
   means that a window has no condition.
2. Look for a dash in the metadata columns. It marks a missing value.
3. Set **Biological unit** to the field that identifies your independent samples,
   such as `donor_id`. **Diagnostics** then counts donors instead of ROIs. Set it
   again each time you open the project.
4. Under **By condition**, choose **Group by** to see how many recordings,
   windows or known units support each condition. Select a count and choose
   **Show windows…** to list them.

**Show traces** opens the selected recording. These counts include excluded
windows. [**Diagnostics**](features.md#count-what-is-available) counts the
values that you can use.

## Save the project

Choose **File → Save project**. The review lists every change in every recording
before it writes them. Results in **Features** come from the saved project, so
save before you read them.

| In the project folder | What it holds |
| --- | --- |
| `raw/` | Read-only copies of your original files |
| `recordings/` | Samples, marks, windows, ROI decisions and notes |
| `recordings.csv`, `settings.toml`, `project.toml` | Metadata, measurement settings and project information |
| `.oscarkit/` | Checks that detect a changed file and recover an interrupted save |

Keep the folder together and back it up. It opens even if you move the original
files. If a file changes outside OscarKit, the save stops and keeps your edits
open. Use **File → Save as project…** to write them to a new folder.
