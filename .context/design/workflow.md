# Opening, curating and saving

Purpose: explain how a recording becomes curated windows and observations, what each saved decision means and at which scope it acts.
Read when: changing import, windows, metadata, exclusions, saving or the cohort view.
Update when: a supported input layout, the meaning or scope of a saved decision, or the order of the researcher's steps changes.

The [import guide](../../docs/import.md) gives the steps. This page holds the
reasons. [Comparing windows](comparison.md) starts where it ends.

## Opening a recording

**A trace comes first.** A single file opens straight onto its traces and
needs no project, metadata or conditions. Scripts and the inspector use the
same reader.

**One workbook is one recording.** For acquisition folders the recording ID
comes from the folder, because filenames repeat. Build the draft only after
every choice succeeds, and replace the open session only once the new
project is saved. **Create project** combines input review and the first
save, so saved results are available when the traces open.

**Review uncertain rows once across the selection.** A row with a time and no
value can be a protocol mark or a missed sample. Repeating that question for
each file proved tedious in a folder trial. Scope each override to its
workbook and source row.

**Show clock resets first in the import summary.** A reset can discard earlier
samples. Keep the full issue list available after reopening.

**Readouts are chosen at import.** Choose the measured subset and its order
once across files with compatible units, and show channels that only some
files contain. File order can put the primary signal on the wrong axis.
Keep every source channel. A later change would affect settings, sample
exclusions and observation keys, so it is [parked](decisions.md#import-and-curation).

**Adding a recording** reuses the project's readouts and channel names. Ask
when earlier recordings disagree on a channel name. A matching channel
does not imply matching ROI labels. Warn about identical files.

### Windows from protocol marks

[Marks define the first windows](methods.md#sampling-interval-windows-and-segments)
once, on import, so measuring can start immediately. Reopening and re-import
keep the curated windows. A script can supply them instead.

- A mark can describe an observation within an exposure. Keep it and never
  turn its text into a condition.
- A recording without interior marks gets one window. This keeps one unit of
  analysis for every source.
- Samples belong to one window. Extending a window into its neighbor moves
  both edges together. Trimming inward frees samples.
- A replacement source must cover every saved bound. Trim first if it ends earlier.

## The scope of each decision

| Scope | What it describes | Consequence |
| --- | --- | --- |
| Project | Readouts, settings for each readout, metadata fields | A settings change applies to every recording. |
| Biological unit and recording | A recording is one acquisition. Metadata can link several to one donor or culture. | Count units by a chosen field and report missing IDs. |
| Window | One interval, with a condition, inclusive bounds and notes | Every region of interest (ROI) shares the bounds. |
| ROI and family | A child names its parent. The same ROI recurs across windows. | Count top-level and child ROIs separately. |
| Observation | One readout of one ROI in one window of one recording | Excluding an ROI in a window covers every readout. |
| Samples | A time span or a count after each gap, for named readouts and ROIs | Times stay fixed when a window moves. |

The commanded exposure is the interval in which the protocol applied a
condition. A window can be trimmed inside it, because a solution can arrive
after the valve changes. Show both.

**An exclusion needs one specific reason and one scope.** For example,
movement in one ROI during one exposure excludes that ROI in that window. Its
parent, siblings and other exposures keep their own decisions. A narrower
decision never re-includes what a broader one excludes. A note can record doubt
while the observation stays included. Neither a weak signal nor navigation
implies exclusion or review.

**Save when it matters.** Browsing and previewing need no project. A save
lists every changed field across recordings and accepts them together, so
settings and curation share one revision. The saved revision supplies the
export.

**Re-import moves decisions with their ROI.** If two named columns swap
places, a saved reason follows the ROI's name. A removed, renamed or ambiguous
ROI needs an explicit match. Row overrides stay with the version of the
source that supplied those rows.

## The researcher's order

Steps can be revisited in any order. Nothing requires marking an ROI as inspected.

1. **Check the inputs** on a raw trace: clock, channels, units, gaps and marks.
   For a project, compare recordings, conditions and missing fields.
2. **Set the windows.** Trim once for all ROIs and label the condition.
3. **Choose the settings.** Compare a candidate on typical, weak, drifting and
   interrupted traces. Check whether the baseline absorbs slow waves.
4. **Reconcile results with the recording.** Follow a value or a blank to its
   samples before changing an exclusion, window or setting.
5. **Compare and hand off** from a saved revision.

## Protocol

The **Protocol** is the sequence of window conditions in time order. Derive
it from the windows, because a second editable string would drift. Group by
the ordered tuple of labels and preserve repeats, blanks and excluded
windows. The displayed arrows are not part of the key.

The sequence describes the analyst's windows, not necessarily the exposures.
Verify it against the recording notes before using it as a predictor.
Missing labels at the same positions do not establish identical exposures.

## Recording metadata

- **One fact per field, at the level where it varies.** A temperature that
  stays constant is a recording field. A solution that changes belongs to
  the window. A control group is a level of a factor. A baseline fit is a
  processing choice. Avoid encoding all three in one condition name.
- **One grid edits many recordings,** with the recording ID visible.
  Differences between neighbors are hard to check in separate forms.
- **Suggest values already used in the same field.** Require a choice before
  replacing typed text. Never prefill the next row, borrow from another field
  or merge near matches, because reuse can spread a misspelling.
- **Values are exact text,** including case and leading zeros. `001` differs from `1`.
- **Hiding a column is a display choice.** Removing a field deletes its values
  everywhere, so make it explicit and undoable.
- **Never infer metadata or a biological unit** from a filename. The unit is a
  display choice for the open session until analysis needs it saved.

The [sources](sources.md#recording-metadata) behind these choices offer
practice advice and set no threshold.
