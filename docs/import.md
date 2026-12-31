# Open your recordings

| What you have | Command in the **File** menu |
| --- | --- |
| One Excel or CSV file | **Open recording…** |
| A folder of Excel workbooks | [**New project…**](#start-a-project-from-excel-workbooks) |
| A folder for each acquisition, with optional ROI outlines | [**New project from acquisition folders…**](#start-from-acquisition-folders) |
| A saved OscarKit project | **Open project…** |

OscarKit recognizes original MetaFluor `.xls` exports and edited `.xlsx` copies
with their headings. For another table, [tell OscarKit which columns to read](#map-the-columns-yourself).
It never changes your files.

**Open recording…** shows one file on **Traces**. Choose **File → Save project** to see
**Features** and **Diagnostics** too.

## Start a project from Excel workbooks

1. Choose **File → New project…** and select the folder with your workbooks.
2. Check the workbooks to open. Each one becomes a recording.
3. Choose **OK**. Resolve any [uncertain rows](#keep-your-protocol-marks) and
   [choose the readouts](#choose-readouts).
4. In **Create project**, read the [import summary](#check-the-import). Choose
   **Change folder…** if you want the project elsewhere.
5. Choose **Create project**.

Next, [curate the project](curate.md).

### Choose readouts

A *readout* is a signal that OscarKit measures for every region of interest
(ROI). This step appears when your files hold several channels.

1. Check the channels you want to measure. A disabled channel is missing from
   some files or has different units. Hover over its count for the reason.
2. Select a row and choose **Move up** or **Move down** to set the plot order.
3. Choose **OK**.

The project keeps every channel, and measures only the readouts. You cannot
change them later, so start a new project if you need other channels. Choose
two to [compare them](compare.md#compare-two-readouts) in the same regions.

### Start from acquisition folders

Use this command when each acquisition has its own folder. A folder can also
hold the matching MetaFluor `.RGN` file, which gives the ROI outlines.

```text
Experiment/
    Run-A/
        Sheet1.xlsx
        Outlines.RGN
    Run-B/
        Sheet1.xlsx
        Outlines.RGN
```

1. Choose **File → New project from acquisition folders…**. Select **Experiment**
   for all recordings, or **Run-A** for one. Folder names become recording IDs.
2. Check one row for each recording. Confirm that the workbook and the `.RGN`
   file come from the same acquisition, or choose **Workbook only**.
3. Continue from step 3 [above](#start-a-project-from-excel-workbooks).

### Add or replace a recording

- **File → Add recording…** adds one Excel or CSV file to the open project. Give
  it a unique recording ID. It uses the project's readouts and settings.
- **File → Re-import source…** replaces the file behind the current recording,
  for example with a corrected workbook. Your windows and exclusions stay.

## Check the import

Read the summary before you create the project. Choose **Import report…** for the
details of each recording.

| Check | Why |
| --- | --- |
| **Clock resets** | If the clock restarted during a recording, OscarKit keeps only the rows after the last restart. |
| **Protocol marks** | The dashed lines should match your acquisition notes. |
| **Units** | Each readout has one unit in a project. OscarKit refuses a file with a different unit and converts nothing. It accepts a file that states no unit, so check those yourself. |

### Check the sampling interval

OscarKit estimates the interval from the largest group of similar steps in the
whole recording. It keeps the original sample times. If **Sampling interval**
opens during import, OscarKit found no single estimate. Enter the interval from
your acquisition settings in seconds.

1. On **Traces**, select the recording. Check **Sampling interval** beside the
   save button. For a folder, **File → Import report…** lists every interval.
2. Choose **Edit → Sampling interval…**. Compare the current interval with
   your acquisition settings.
3. Choose **Use estimate** or **Enter interval (s)**. Choose **OK**.
4. Check gaps, exclusions, filtering and the [spectrum](spectrum.md) in the
   affected windows. Use **Edit → Undo** to reverse the change.
5. Save the project and export the results again.

**Check sampling interval** marks an earlier rounded estimate. Opening the
project keeps that value. For example, an earlier project may show 1.002 s
for a recording sampled every 1 s.

Use the most precise times your software can export. A 10 ms clock written in
6 ms increments can look like a 12 ms clock with some shorter steps.
In Python, [check or change the interval](python.md#read-a-file).

## Keep your protocol marks

A protocol mark is a note you made during acquisition, such as a solution
change. In a worksheet, a row with a time and no signal can be a mark or a
missed measurement. If OscarKit cannot tell, **Resolve source rows** opens.

1. Leave **Default for listed rows** at **Protocol mark** if most of the rows are
   notes. Otherwise choose **Sample**.
2. Change single rows under **Use row as**.
3. Choose **OK**. Compare the dashed lines with your notes.

A **Sample** row without a value stays missing, and it can interrupt the trace.

### Check the first windows

Marks divide the recording into windows. A sample exactly on a mark belongs to
the window that starts there. A recording without marks has one window, **W1**.
You can [trim and label the windows](curate.md#set-the-windows) next.

## Map the columns yourself

**Map recording columns** opens for every CSV file, and for a workbook whose headings
OscarKit does not recognize.

1. Tick **First row contains column labels** only if it does.
2. Enter the number of the time column. Column A is 1. Select its unit.
3. Enter one column for each ROI. For example, `R1=2, R2=3` reads ROI 1 from
   column B and ROI 2 from column C.

This window names every signal **ratio**. For voltage, intensity or several
channels, write a small mapping file instead. This one reads a CSV file with the
headings `Time` and `Vm`. Save it as `mapping.toml` beside the recording.

```toml
header = true
time_column = "Time"
time_unit = "s"
time_only = "mark"

[channels.voltage]
cell1 = "Vm"

[units]
voltage = "mV"
```

Start the inspector with both files. With the [quick run](install.md#quick-run), open the
terminal in the folder that holds them. Add `cell.csv --mapping mapping.toml` to the end
of the command. From an installed package on Windows, run this command in its folder.

```powershell
.\.venv\Scripts\oscarkit-inspect.exe cell.csv --mapping mapping.toml
```

To combine several recordings of this kind, [create the project in Python](python.md#create-a-project).
