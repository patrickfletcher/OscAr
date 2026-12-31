# Link regions of interest

Use this page if you outlined parts of a cell, or if a region of interest (ROI)
is missing from **Features**. If each ROI is a separate cell or electrode, you
can skip it.

## Find an ROI on the map

**ROI map** appears below the ROI list when the workbook holds the position of
each ROI. Click a shape to select its ROI. The selected shape has a gold outline.

| Map label | What the shapes are |
| --- | --- |
| **Recorded** | The outlines from a MetaFluor `.RGN` file |
| **Approximate** | An ellipse that fills each ROI's box. A freehand shape can differ a lot. |

To add outlines, choose **File → Attach ROI outlines…** and select the `.RGN`
file from the same acquisition. OscarKit refuses a file whose positions do not
match. Outlines never change a measurement.

## Link a subregion to its parent

A link says that one ROI lies inside another, such as a nucleus in a cell.
**Features** can then show **Top-level ROIs** and **Child ROIs** separately, so a
cell is not counted twice. Each ROI keeps its own measurements.

**For many ROIs**

1. Choose **Edit → Assign subregions…**. OscarKit suggests parents from the
   overlap of the shapes.
2. Check each suggestion against your image. The first percentage is the part of
   the child inside the parent. The second is the part of the parent that the
   child covers.
3. Correct or skip the uncertain rows. Apply the links and save.

**For one ROI**

1. Select it and choose **Edit → ROI parent…**.
2. Select the parent, or **No parent · top level**. Choose **OK**.

## Release an ROI that waits for review

OscarKit holds a small ROI out of **Features** when it looks like a subregion
without a parent. Its trace stays visible, and **check parent** appears in the
list.

1. In **Features**, choose **Review ROI** above the results.
2. Choose **Review ROI parent…**. Select the parent if you can verify it.
3. If you cannot tell which parent is right, choose
   **Exclude ROI · ambiguous parent**.

**OscarKit cannot yet confirm that a small ROI is independent.** Such an ROI
stays out of the results. Do not assign a false parent to release it.

The rule compares box areas within a recording. It flags an ROI whose box is at
most a quarter of the largest one. It also flags one no larger than a linked
child. It is provisional, and it skips an ROI without a box.
