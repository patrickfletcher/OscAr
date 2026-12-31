# Changelog

All notable changes are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

OscarKit is the Python successor to the MATLAB toolbox. It is a library and a
desktop inspector that share one calculation. The [guides](docs/README.md)
describe each part.

### Added

- **Open recordings.** Read MetaFluor `.xls` exports, edited `.xlsx` copies, CSV
  files and NumPy arrays. OscarKit keeps the original clock, the source rows and
  your protocol marks. [Open your recordings](docs/import.md)
- **Curate projects.** Keep many recordings in one folder with their windows,
  conditions, metadata, exclusions and ROI parents. Every edit can be undone, and
  the original files stay unchanged. [Curate a project](docs/curate.md)
- **Measure.** Fit a baseline, detect peaks and plateaus, and estimate a power
  spectrum. Each value has a status that explains a blank.
  [What OscarKit measures](docs/measurements.md)
- **Choose settings on the trace.** Preview a change before you apply it to every
  recording. [Choose settings](docs/settings.md)
- **Compare two readouts.** Overlay two signals from the same regions, each with
  its own scale and settings. [Compare two readouts](docs/compare.md#compare-two-readouts)
- **Explore results.** Browse values, see them by condition, check timing against
  the spectrum, count what is missing and return to any trace.
  [Explore the results](docs/features.md)
- **Compare windows** within each ROI with an example script.
  [Compare conditions](docs/compare.md)
- **Export tables** for Excel or a statistics package, with the definition of
  every column. [Read the exported tables](docs/export.md)
- **Practice recording** that you can open from the inspector.
  [Inspect a practice recording](docs/getting-started.md)

### Changed

- OscarKit estimates the [sampling interval](docs/import.md#check-the-sampling-interval)
  in seconds. Regular samples go directly to the spectrum and filters.
  `recording.toml` identifies the new inference rule. Older projects keep
  their saved interval until you change it in **Edit → Sampling interval…**
  or with `Draft.set_sampling_interval`.
- The MATLAB toolbox moved to `matlab/` and is frozen. The tag `matlab-final`
  marks its last commit at the repository root. The [glossary](docs/glossary.md)
  lists the toolbox's names beside the new ones.

## [0.1.0] - 2023-04-03

MATLAB release.

[Unreleased]: https://github.com/patrickfletcher/OscAr/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/patrickfletcher/OscAr/releases/tag/v0.1.0
