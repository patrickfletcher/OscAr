# Changelog

All notable changes are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

The Python successor to the MATLAB toolbox: a library and an optional desktop
inspector that use the same calculation.

### Added

- [Compare two features](docs/peaks.md#compare-two-features) in **Relationship**.
  Check harmonic matches between the spectral period and a reference crossing
  interval. Follow overlapping points and observations with missing values to
  their traces.

- [Compare two windows](docs/compare-windows.md) within each ROI.
  The Python example uses a project export to show which ROIs supply each
  change in raw mean, corrected window spread and mean peak crossing interval.

- Keep import issues and worksheet addresses in `recording.toml` with each
  imported recording. Read them through `Recording.import_issues`.
  Apply [ROI parent assignments](docs/import.md#assign-roi-parents-from-python)
  across recordings in one edit with `Draft.set_roi_parents`.

- Choose [feature bundles](docs/peaks.md#choose-a-bundle) for level and
  variation, cycles and plateaus, or spectrum and timing. Adjust the
  columns in **Values**. Follow an ROI in **Window order** or compare
  individual observations **By condition**. Select a dot or a missing
  observation to inspect its trace. **Diagnostics** counts availability
  separately for each feature.

- Choose **File → Include Excel feature workbook** to add
  [`features.xlsx`](docs/peaks.md#read-the-tables) to an export.
  Python callers can pass `include_workbook=True`.

- Keep navigating while OscarKit exports a saved project or one selected
  result. The status bar identifies the export and its destination.

- [Exclude or restore samples](docs/peaks.md#exclude-or-restore-samples)
  under **Inclusion and notes**. Check the readout, ROI, windows and
  overlapping reasons before applying a change.

- Control the [segment strip and excluded sample markers](docs/peaks.md#check-an-interruption)
  separately under **View**. Hover over the trace summary for both detectors'
  event counts, complete cycles and usable crossing intervals.

- Choose **View → Plateau states** to [inspect high, low and unknown states](docs/peaks.md#inspect-plateau-states).
  Open circles identify censored boundaries. The display starts off and
  works independently of **Show points**.

- Open **Measurement settings…** beside the project tabs or use **Settings…**
  on a single file. The [trace controls](docs/peaks.md#follow-one-roi-across-windows)
  group **Fit all** with **Fit window** and **Show points** with **Point types…**.
  Bridge tooltips now give the segment duration before and after subtracting bridged time.

- [Check an interruption](docs/peaks.md#check-an-interruption) on the raw
  trace. See the selected segments, bridges and excluded spans for each
  readout. Hover over an excluded sample for its value and reason.
  On short screens the plots scroll below the window controls.

- [Compare groups](docs/import.md#compare-groups) on **Cohort** by recording
  metadata or **Protocol**. Count recordings, windows or known biological
  units. **Show windows…** lists the contributors. **Edit metadata…**
  shows the sequence generated from window conditions.

- [Edit metadata](docs/import.md#enter-recording-metadata) adds and removes
  recording fields and suggests values from the same column. **Columns**
  controls visibility. `Draft.edit_metadata` applies the field and value
  changes as one undoable edit. The save review includes field declarations.

- [Add recording](docs/import.md#add-a-recording) extends the open draft with
  one Excel file or CSV. Check the channel names and recording ID before saving.

- [Cohort](docs/import.md#check-a-cohort) shows one row per recording,
  the conditions in time order and counts by condition. Choose a recording
  metadata field to count distinct biological units. **Show traces**
  returns to the selected recording, window and ROI.

- [Save project](docs/getting-started.md#save-a-cohort-and-protect-the-original-files)
  shows pending changes across recordings and writes them in the background.
  **Save changes** highlights unsaved edits on every tab.
  Projects keep read-only copies of imported files in `raw/` and check
  their digests in `.oscarkit/revision.json`. Re-import keeps earlier
  saved copies. Exports omit raw files. Python exposes
  `Recording.raw_filenames`, `Draft.pending_changes()` and `PendingChange`.

- [Inclusion and notes](docs/peaks.md#exclude-or-restore-measurements)
  edits the selected recording, window, ROI across all windows or ROI in
  one window. The menu lists each decision and the summary names the
  scope of every exclusion.

- [New project…](docs/import.md#start-a-project-from-excel-workbooks) saves
  one recording per selected Excel workbook. Check uncertain rows together.
  Reopen **File → Import report…** for worksheet details. Choose the
  [readouts and their order](docs/import.md#choose-readouts) once across the files.
  The recording list pairs distinct IDs with filenames.
  Two readouts enable **Overlay**.

- [New project from acquisition folders…](docs/import.md#open-metafluor-recording-folders)
  starts a project from Excel workbooks and optional MetaFluor `.RGN` files.
  Check workbook warnings by recording before opening a project.
  The ROI map can show recorded outlines. Attach or remove them per recording.
  Projects and their export copies keep the vertices and source details in
  an optional `[roi_outlines]` section of `recording.toml`.
  [Use the Python reader](docs/import.md#locate-an-roi-from-python)

- The [ROI map](docs/import.md#locate-an-roi) highlights the selected ROI
  below the explorer tree when a workbook provides its location and size.
  Click a shape to select it. Overlapping shapes offer a choice of ROIs.
  `resolve_roi_bounds` returns the matched pixel boxes as `RoiBounds`.

- [Assign subregions…](docs/import.md#check-roi-parents) suggests parent links across recordings.
  Review uncertain matches and apply the selected links together.
  **ROI parent…** lets you assign, change or clear a parent for all windows.
  The map highlights the selected ROI in gold. A size warning in the explorer,
  **Features** and **Diagnostics** helps you check for unassigned subregions.

- **View → Reference spectrum** shows the spectral peak, search range and
  named bands alongside the traces. A gap that prevents baseline fitting
  now has an explanation above the plot.
  [Check the selected window](docs/spectrum.md#check-the-selected-window)

- **Measurement settings…** previews the baseline, detector input and both
  detectors for each readout. Sampling, support, spectrum and agreement
  settings apply across readouts. [Change measurement settings](docs/peaks.md#change-measurement-settings)

- **Baseline** above the traces opens per-readout shortcuts and the fit editor.
  **Overlay** shows both signals as solid lines. Dashed lines on the raw plot
  show each fitted baseline in its readout color.

- Select a window on a raw trace. Drag either edge, type its time or step
  by one recorded sample. [Edit a window](docs/peaks.md#edit-a-window)

- Readers for original MetaFluor `.xls`, edited `.xlsx` and CSV files. They
  keep source rows, protocol marks and the original clock. A column mapping or
  a recognized layout selects channels and ROIs, and a declared sampling
  interval overrides the inferred one. [Import guide](docs/import.md)
- Recordings and observations from NumPy arrays, exact inclusive window
  selection, and the recording's sampling interval.
- Polynomial and quadratic-anchored Butterworth baselines, with subtraction or
  fractional change, fits split at breaks or exclusions, and counts of
  unavailable samples. [Baseline guide](docs/baseline.md)
- Segments that end at missing samples, gaps and exclusions, with optional
  bridges across short excluded runs. A cycle that crosses an excluded span
  keeps its record and leaves every summary.
- A Hann power spectrum of each window's reference segment, with named fixed
  bands, support tiers, an adaptive peak in a target range and relative
  primary power. [Spectrum guide](docs/spectrum.md)
- Optional fixed or spectrum-guided low-pass smoothing of the detector input.
  `prepare_detector_input` lets scripts try thresholds on the same input.
- Peak and plateau detectors with native sample indices, resolved thresholds,
  censored events, cycles, plateau states, and timing intervals for each
  segment and pooled across segments. [Peak guide](docs/peaks.md)
- Measurements named by the landmarks they join, such as `trough_to_trough_s`
  and `crossing_to_crossing_s`, with means, SDs and CVs. Amplitude, plateau
  occupancy and state widths, sample accounting, raw levels, spreads, RMS
  variation and agreement between detector timing and the adaptive peak.
  [Glossary](docs/glossary.md)
- `oscarkit.Status` gives the reason for every unavailable value.
- Settings files with shared project sections, processing sections for each
  readout, section notes, a reproducible settings identity, the `demo` preset
  and `check_settings`. `analyze` accepts a project's settings and uses its
  observation's readout.
- Projects of many recordings in one folder: readouts, metadata, ROI parents,
  window conditions, inclusion at four scopes with reasons, notes and sample
  exclusions. Edits can be undone. Saves are atomic, recover after an
  interruption and detect files changed outside OscarKit. Re-import matches
  ROIs by name and asks about the rest. `oscarkit.io.reimport_channel_keys`
  returns the channel keys that `LayoutOptions` needs to read a replacement
  source.
- Exports of features, events, cycles, segments, states,
  supplementary points, timing intervals and spectra. Each carries a data
  dictionary, and a manifest with the package version and source-control
  revision. A project export adds an inventory, a copy of the project's
  settings and curation, and optionally its samples.
- The `oscarkit-inspect` desktop inspector. It opens a recording, the example
  or a project, adds and trims windows, excludes an ROI in a window with a
  reason, undoes, saves, re-imports and exports. Linked plots show the
  raw samples, fitted baseline, corrected signal and detector input for
  each readout. Measurements run in the background as you select recordings,
  windows and ROIs. Compare two readouts on separate vertical axes, inspect
  events from both detectors and navigate with the keyboard. Display choices
  are local to each project on your computer. [Inspector controls](docs/peaks.md#follow-one-roi-across-windows)
- A manufactured practice recording with a measurement script, and a
  walkthrough from a peak on screen to its row in Excel.
  [Walkthrough](docs/getting-started.md)
- Packaging with uv and hatchling, tests with pytest, type checks with mypy,
  linting with ruff and pre-commit, and continuous integration.

### Changed

- After you open a [count across conditions](docs/peaks.md#check-which-ids-contribute),
  **Features** shows the number of matching ROIs or biological unit IDs beside
  the row count. **Any repeat** reminds you which windows can contribute.

- Hold [small ROIs awaiting parent review](docs/import.md#check-roi-parents) out of project feature tables.
  Choose **Review ROI** from **Features** or **Diagnostics** to inspect the trace.
  Assign a parent or exclude the ROI for an ambiguous parent.
  `Draft.planned()` skips them. `inventory.csv` and `manifest.json` retain
  the observations with a `parent_review` reason. Match tables by observation key.

- **Measurement settings…** labels fixed methods and lists the defined
  frequency bands under **Primary band**.

- The inspector limits memory used by earlier trace measurements.
  Revisiting an older selection can briefly show [**Pending**](docs/peaks.md#read-a-pulse-on-screen)
  while the inspector recalculates it.

- [Window edits](docs/peaks.md#edit-a-window) sit above the traces.
  **Condition** suggests existing labels and shows them above the raw trace.
  Dragging across a protocol mark records the crossing. Extending a
  window into its neighbor moves both edges in one undoable edit.
  During a drag, the inspector disables **Undo** and **Redo** to protect earlier edits.
  The **Open** commands and **Save as project…** also wait for release.
  Python callers can pass both windows to `Draft.set_window`.
  Use **Inclusion and notes** for all
  exclusions and restorations. Each exclusion still needs a reason.
- Alt+Up and Alt+Down no longer move the selection in the explorer.
- `Draft.window_roi` returns the local decision for one window and ROI.
  `Draft.exclude` keeps its notes. Restoring inclusion with no notes or
  reason removes the local row from `window_rois.csv`.
- Each project recording now starts with named windows from its protocol
  marks. A mark starts the next window. Without interior marks, **W1**
  covers the recording. Draft measurements require a window ID.
  Pass `windows=` to `Draft.start` or `Draft.add_recording` for curated
  bounds. Projects with empty window tables need a fresh import.
- **Explorer** shows the project's recordings, each recording's windows
  and a tree of ROIs. Ctrl+Up and Ctrl+Down move among top-level ROIs or
  siblings of a selected child. View commands
  and window edits sit above the plots. **Settings** opens measurement
  settings, baseline choices by readout and event point options.
  The inspector shows a summary for each readout. Choose a readout when
  exporting a single result. **Fit all** shows the full trace and keeps
  measurements within their windows. **File** holds the open, save and
  export commands.
- Both trace layouts show faint edges for unselected windows. Hover over
  a dashed protocol mark to see its label and time. Event points follow
  the detector input to its own panel. Overlaid readouts can also show
  both reference spectra on independent density scales.
- **Resolve source rows** shows how the default applies to each worksheet row.
- Use **File → Open recording…** (Ctrl+O on Windows) to choose an Excel or
  CSV file. For Excel, the column dialog names the sheet and keeps entries
  when the selected columns do not match.
  A space or period before the extension no longer prevents opening a recording.

- Compare a child ROI with its parent and siblings. **Fit window** (Ctrl+9)
  follows the selected window. **Fit all** (Ctrl+0) restores the full trace.
  Both commands fit the vertical axes too. Separate readouts use solid lines.
  New views start with smooth line edges and reveal sample dots as you zoom.
- Hover over a marker to inspect its sample and confirmation time.
  **Show points** hides or restores markers. **Point types…** updates
  the visible markers on separate or overlaid traces. The layout, zoom,
  selected window and readout stay in place.
- The inspector breaks lines at skipped sample times even with a longer
  analysis gap limit. Plot menus no longer offer transformations that can
  change a curve under its event markers.
- Crossing timing measures each slope between two adjacent retained samples.
  Beside a bridge, a pair that includes an excluded sample supplies no slope.
- Exports identify the code by the package version and source-control
  revision, and no longer list a version for each calculation rule.
- Names follow the [glossary](docs/glossary.md): `fit_baseline`,
  `PolynomialFit`, `AnchoredButterworthFit`, `ReadoutSettings`,
  `infer_sampling_interval` and `sampling_interval_s`. Settings files name the
  baseline fit `fit`, and exports name the `spectrum_sampling_interval_s` and
  `n_unfitted` columns. Export folders start with `export-`, and a segment's
  applied smoothing reads `spectrum_guided`.
- Settings, project and export files carry no format version. OscarKit reads
  none of the forms written by earlier development builds, and an unknown key
  in a settings file is an error that names it.
- `ReadoutSettings` declares each setting once: the `sampling` section holds
  the gap, bridge and step limits, `support` holds `minimum_intervals`, and
  the baseline takes `BaselineSettings` only. `save_settings` takes the
  settings first, and `Draft.settings` is gone; use `Draft.settings_for` or
  `Draft.settings_file`.
- A clock reset is read from the time column: a fall back to near zero. The
  text of a mark, such as "No clock reset", no longer drops rows. Any other
  fall in the time column stops the import. [Import guide](docs/import.md)
- A recording needs a known sampling interval. One without a single most
  common step opens only with a declared interval, so every observation has
  one, and the `unknown_sampling_interval` status is gone.
- A project refuses a recording whose unit for a readout differs from the
  readout's unit. Earlier, a second recording's µM values were labeled nM.
- An adaptive search range that holds no frequency bin reports
  `no_frequencies_in_band`, as a fixed band does.
- `ObservationResult.detector_values` is removed. Use `prepared.values` for
  the detector input, or `baseline.corrected` for the corrected signal.
- `period_supported` is now `enough_adjacent_intervals`, for what it counts:
  the longest run of adjacent intervals reaches the minimum. The plateau
  occupancy bounds are `plateau_high_state_occupancy_lower` and `_upper`.
- Recordings and ROIs keep an exclusion's reason in a `reason` field and
  column, as windows already did, and `notes` holds free text. `Window.note`
  is now `notes`. Curation errors name the recording, window or ROI.
- Exports write `spectra.csv` only when `include_spectra=True`. The manifest
  lists each recording's source once, under `sources`.
- `ConflictError` is removed; use `ProjectConflictError`.
- Every public result record, from `ObservationResult` to `SpectrumResult`,
  `BaselineResult` and `AnalysisSupport`, is defined in `oscarkit.results`.
- Moved the MATLAB toolbox to `matlab/` and froze it. The tag `matlab-final`
  marks its last commit at the repository root.

### Fixed

- [Features](docs/peaks.md#check-a-saved-feature) keeps the selected recording,
  window and ROI when you switch readouts or save edits, if the row still exists.
  **Measurement settings…** opens on the readout shown in **Features** or **Diagnostics**.
  Navigation keys in either table leave the hidden trace selection in place.

- Opening **Distinct IDs** shows both the ID count and the number of rows.
  Switching readouts clears the count filter even if you switch back while results load.

- Keep the raw trace visible when fractional correction fails for a whole
  window. Skip the empty corrected curve to prevent a plotting warning.

- **Edit metadata…** keeps the exact value you choose from the suggestion
  list, even if the cell loses focus as the list closes.

- The **Baseline** list keeps each readout's configured fit available after
  you switch to **Subtract constant** or **None** during a session.
- A request key covers the window's native samples and source rows, so two
  imports that place a window differently no longer share a key. An excluded
  ROI without the readout's channel also has a key.
- `SpectrumSettings` refuses an empty primary band name, which a saved project
  could not reopen.
- A channel alias renames a sole ratio column.
- A settings edit for one readout keeps its new notes and `based_on`.

## [0.1.0] - 2023-04-03

MATLAB release.

[Unreleased]: https://github.com/patrickfletcher/OscAr/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/patrickfletcher/OscAr/releases/tag/v0.1.0
