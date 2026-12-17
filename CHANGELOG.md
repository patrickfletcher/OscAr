# Changelog

All notable changes are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Script and inspector exports now share a versioned column catalog and data dictionary. Project exports include metadata, curation, cycle and timing records, reference spectrum bins, settings identities, source revision and optional normalized samples.

- One project save now covers every recording, including readout settings, metadata, ROI parents, window conditions, inclusion decisions, notes and sample exclusions. Undo and recovery cover added recordings.

- Recordings accept a declared sampling interval, native arrays or mapped tables. Source provenance records the requested and resolved columns. MetaFluor is a recognized layout.

- Settings files now store shared and per-readout choices, preserve section notes, and give each resolved recipe a reproducible identity. Scripts can load the demo preset and check settings against a sampling interval.

- Observation results now include sample accounting, raw and corrected levels, separate landmark statistics, plateau occupancy and widths, and harmonic errors against the reference spectrum.

- Each observation returns its reference spectrum, named band powers, relative primary power and spectral peak. An optional per-segment guide sets detector smoothing.

- Python scripts can measure plateau transitions with relative or absolute
  thresholds. Results include high and low states, censored edges and the
  native samples that confirm each crossing.
- `prepare_detector_input` lets scripts try different peak and plateau
  thresholds on the same filtered samples. Both detectors report each
  segment's resolved thresholds and retain cycles rejected at an exclusion.
- A headless Hann power spectrum with native support, internal interpolation
  counts, frequency in hertz and calibrated power density. [Spectrum guide](docs/spectrum.md)
- Fixed-band power with partial frequency bins and explicit reasons for a
  band outside the duration or sampling limits.
- Optional fixed low-pass smoothing for peak detection. Events refer to
  native times. The inspector and export report the selected filter.

- Polynomial baseline fits with subtraction in signal units or fractional
  change relative to baseline. Exports include the fit, units and unavailable
  sample counts. [Baseline guide](docs/baseline.md)
- Piecewise trends and bounded processing across explicitly excluded samples.
  Peak results retain the affected time spans and cycles crossing an exclusion.
- A quadratic-anchored Butterworth baseline for slower drift. The selected
  correction is returned on the original clock with the fit support and grid.

- Python package skeleton with uv, hatchling, pytest, mypy, ruff, pre-commit
  and continuous integration.
- Recording sampling interval inference and exact, inclusive window selection.
- Excel and CSV recording import with source-row mark decisions and original clocks.
- Unsmoothed peak detection with original event indices, cycle heights and supported edge timing.
- Optional peak measurement on every uninterrupted stretch. Saved projects
  keep the chosen policy, and exports identify the contributing samples.
- Writable Excel and CSV starter, read-only peak inspector and feature and event
  exports with the settings used for each observation.
- Desktop-first recording walkthrough, illustrated peak example and guidance
  for opening original and edited Excel files.
- Python and desktop saved sessions with named windows, undoable region exclusions,
  recoverable saves, and explicit region reconciliation on source re-import.

### Changed

- Python detector records use native `sample` indices, cycle `amplitude`
  and names that identify the landmarks timing each duration. Peak settings
  use `span_level`. Existing TOML files can still use `active_level`.
- At a bridge boundary, crossing timing requires two adjacent observed
  samples to measure the slope. Rule identifiers in exports use the names
  of the baseline, excluded-span and detector preparation rules.
- Python results report availability with `oscarkit.Status`. Its
  `description` explains each code. CSV and JSON use the string value.
- Peak results and feature exports report how many selected segments could
  not be analyzed. The status describes the segments that supplied measurements.
- Moved the MATLAB toolbox to `matlab/` and froze it. The tag `matlab-final`
  marks its last commit at the repository root.

## [0.1.0] - 2023-04-03

MATLAB release.

[Unreleased]: https://github.com/patrickfletcher/OscAr/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/patrickfletcher/OscAr/releases/tag/v0.1.0
