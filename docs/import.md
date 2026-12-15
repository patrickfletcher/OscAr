# Open a recording

Install the local package with its Excel readers. From an OscAr source checkout,
run `uv sync --extra excel`. A headless script can read both Excel formats
without Microsoft Excel installed.

```python
from oscarkit import read_workbook

result = read_workbook("example.xls", recording_id="trial")
rec = result.recording
print([(c.channel, c.roi_id, c.label) for c in rec.columns])
print([(m.source_row, m.time_s, m.label) for m in rec.marks])
```

OscarKit recognizes original MetaFluor exports and edited sheets with a
time heading and named region columns. Use `sheet="Data"` to select among
matching sheets. A solitary column labeled `Ratio` gets a local region
label of `R1`. The result retains the original column address and label.

For a headerless sheet, specify the time unit and one-based column positions.
This example has a saved ratio in column 2. The researcher who edited the
sheet used a time with a blank ratio to mark a protocol change.

```python
from oscarkit.io import ColumnMapping

mapping = ColumnMapping(header=False, time_column=1, time_unit="min",
                        channels={"ratio": {"R1": 2}}, units={"ratio": "ratio"},
                        time_only="mark")
rec = read_workbook("edited.xlsx", mapping, recording_id="trial").recording
time_s = rec.timebase.time_s
values = rec.channel_values("ratio", "R1")
elapsed_s = time_s - rec.timebase.elapsed_zero_s
```

Sample times and mark times share the source clock in seconds. Subtract
`elapsed_zero_s` from either to show time since reset or the first sample.
Missing values retain their sample time. A mark at the time of a sample
keeps its own row. Inspect `result.issues` for unmapped columns and irregularities.

When a blank row could also be a missing measurement, the reader raises
`AmbiguousRowsError`. Its `candidates` give the original row numbers, times
and cells. Set `time_only="sample"` to keep time-only rows as missing samples.
In an acquisition sheet a lone number in the first signal column can also be
a mark label. Use `MetaFluorOptions(numeric_marker="mark", row_roles={18: "sample"})`
when that sheet uses numeric labels and row 18 is a measurement. Individual
row choices take precedence. The recording retains the selected conventions.

For a CSV export, pass the same mapping to `read_csv(path, mapping, recording_id="trial")`.
Set `delimiter`, `decimal` and `encoding` for the file's format.

The export manifest records how you selected each column and where the
reader found it. A mapping that names `R2 R1` will find that header if a
colleague moves the column. A mapping that specifies column 3 will read
whatever occupies column 3. Check the mapping when a headerless file changes.
The reader assigns the local name `R1` to a sole ratio with no region label.
