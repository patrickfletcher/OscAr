# Glossary

Use this page when a label on the trace or in an exported table is
unfamiliar. The [practice recording](getting-started.md) shows where to
find these values. The later sections also define terms used when comparing
methods or curating recordings.

## Data and identity

| Term | Meaning |
| --- | --- |
| Recording | One acquisition, with its time axis, sample gaps and protocol marks. |
| Sample | One measurement time in the acquisition. Its `sample_index` starts at zero in the imported recording. Its `source_row` gives the original worksheet or CSV row, counting from one. |
| Source time | The time on the acquisition clock, displayed in seconds. An edited file can start after zero. |
| Protocol mark | An annotation at a time in the recording, such as a solution change. A dashed line shows the mark on the trace. |
| Sampling interval | The usual time between consecutive recorded samples. |
| Channel | A signal column in the source file, such as an acquired intensity or a ratio already calculated by the instrument. |
| Readout | A signal analyzed for every region of interest. It is a channel or a signal derived from channels, such as the ratio of two excitation channels. |
| Region of interest (ROI) | The part of an image you outlined for measurement. Each signal measured there gives one trace. |
| Field | The ROIs imaged together in one recording. |
| Window | The part of a recording selected for measurement. Choose **Full recording** to see the whole trace, or **Add window…** to name an interval. Samples at both bounds are included. |
| Commanded exposure | The interval in which the protocol applied a window's condition. A window can be trimmed inside it. |
| Observation | One measurement unit, identified by its recording, window, ROI and readout. |
| Biological unit | The source of biological replication, such as one donor or one cell culture. Metadata can link several recordings to one unit. |

## Signals and processing

| Term | Meaning |
| --- | --- |
| Trend, baseline | The slow component that correction removes or that a model fits. |
| Corrected trace | A readout after baseline correction, by subtraction or as a fraction of the baseline. |
| Detector input | The values used to locate peaks. The current peak detector uses an unsmoothed trace, optionally after constant subtraction. |
| Gap | Missing samples, or a delay between samples longer than the configured limit. |
| Stretch | A run of usable samples without a gap. |
| Sample exclusion | Samples removed from one readout before baseline fitting and measurement, with a recorded reason. |
| Processing bridge | Linear interpolation across a short exclusion, used only inside calculations that need a regular time grid. Measurements never treat bridged values as observations, and a cycle that crosses a bridge is rejected. |

## Measurements

| Term | Meaning |
| --- | --- |
| Size, variation | The P95–P5 spread or the root-mean-square variation of the corrected trace, including noise. |
| Rhythm | A pattern that repeats at least twice in the observed window. |
| Cycle | For peaks, one complete pulse bounded by two confirmed troughs with a confirmed maximum between them. |
| Landmark | A maximum, a minimum or a crossing identified on the trace. These appear in `events.csv`. |
| Confirmation time | For a peak, the time of the later sample that completes a sufficient reversal. The peak time is the time the signal reached its maximum. |
| Period, cycle cadence | The time between matching landmarks in adjacent cycles. The inspector shows the mean crossing interval in seconds. |
| Full-pattern period | The period of the whole repeating pattern. It can span several pulse cycles. |
| Height | The peak value minus the mean of its two bounding troughs, in signal units. |
| Active fraction (cycle half-height span) | The mean fraction of each complete peak cycle between its first rising and last falling half-height crossings. Dips inside that span remain part of it. |
| Plateau fraction (known-state occupancy) | High-state duration divided by known high-plus-low duration, under the plateau detector's thresholds. It includes known states at the window edges. |
| Regularity | The interval coefficient of variation (CV): the sample standard deviation of the intervals divided by their mean. |
| Support | The cycles, intervals and duration behind a value. |
| Supported cadence | A cadence that meets the recipe's support rules. |
| Censored edge | A turning point cut off by the start or end of the analyzed stretch. It stays visible and cannot bound a complete cycle. |

Half-height span measures the width of a pulse. Plateau occupancy measures
the share of time in a high state. [How the current peak measurements work](peaks.md)

## Curation and export

| Term | Meaning |
| --- | --- |
| Curation | A project's saved window bounds, exclusions, notes and concerns. |
| Exclusion | A decision to leave data out, with one specific reason and an explicit scope: an ROI in one window, an ROI throughout a recording, a window, or a recording. |
| Concern | A recorded problem that keeps the data in the cohort. |
| Recipe | The saved set of measurement settings. |
| Result export | A new run folder with one summary row per measured observation in `features.csv`, its landmarks in `events.csv`, and the input and settings in `manifest.json`. |
| Membership | The recordings, windows and ROIs included in a cohort or an export. |
| Snapshot | A named export of saved settings, included and excluded observations, features and events. |

## Evidence

| Term | Meaning |
| --- | --- |
| Reference | Comparison values used to test one named explanation. |
| Working rule | A versioned decision rule used while exploring, with explicit settings and measured performance on named references. |
| Sensitivity | A repeat of a calculation with one named alternative setting. |
| Error rate | The fraction of known reference cases that a rule misclassifies. State the error type and the reference set. |
| Reference positive rate | The fraction of reference cases that a rule calls positive. Use it when the true class of the cases is unknown. |
| Nuisance | Variation from optics, perfusion, bleaching or reporter chemistry. |
