# Glossary

This glossary gives the one meaning of each term used in the package's code,
documents and messages. Use these terms rather than synonyms.

## Data and identity

| Term | Meaning |
| --- | --- |
| Recording | One acquisition, with its time axis, sample gaps and protocol marks. |
| Channel | A signal as acquired, such as the intensity at one excitation wavelength. |
| Readout | A signal analyzed for every region of interest. It is a channel or a signal derived from channels, such as the ratio of two excitation channels. |
| Region of interest (ROI) | An image region measured as one trace for each readout. A child ROI has a named parent; a top-level ROI has none. A family is a parent and its children. |
| Field | The ROIs imaged together in one recording. |
| Window | A curated time interval of a recording, with one condition. All ROIs in the recording share its bounds. |
| Commanded exposure | The interval in which the protocol applied a window's condition. A window can be trimmed inside it. |
| Observation | One measurement unit, identified by its recording, window, ROI and readout. |
| Biological unit | The source of biological replication, such as one donor or one cell culture. Metadata can link several recordings to one unit. |

## Signals and processing

| Term | Meaning |
| --- | --- |
| Trend, baseline | The slow component that correction removes or that a model fits. |
| Corrected trace | A readout after baseline correction, by subtraction or as a fraction of the baseline. |
| Detector input | The signal supplied to the event detectors, after any detector smoothing. |
| Gap | Missing samples, or a delay between samples longer than the configured limit. |
| Stretch | A run of usable samples without a gap. |
| Sample exclusion | Samples removed from one readout before baseline fitting and measurement, with a recorded reason. |
| Processing bridge | Linear interpolation across a short exclusion, used only inside calculations that need a regular time grid. Measurements never treat bridged values as observations, and a cycle that crosses a bridge is rejected. |

## Measurements

| Term | Meaning |
| --- | --- |
| Size, variation | The P95–P5 spread or the root-mean-square variation of the corrected trace, including noise. |
| Rhythm | A pattern that repeats at least twice in the observed window. |
| Cycle | One complete detector-defined pulse, with its recorded landmarks. |
| Period, cadence | The interval between matching landmarks in adjacent cycles. |
| Full-pattern period | The period of the whole repeating pattern. It can span several pulse cycles. |
| Height | The trough-to-peak size of a cycle. |
| Active fraction (cycle half-height span) | The mean fraction of each complete peak cycle between its first rising and last falling half-height crossings. Dips inside that span remain part of it. |
| Plateau fraction (known-state occupancy) | High-state duration divided by known high-plus-low duration, under the plateau detector's thresholds. It includes known states at the window edges. |
| Regularity | The interval coefficient of variation (CV): the sample standard deviation of the intervals divided by their mean. |
| Support | The cycles, intervals and duration behind a value. |
| Supported cadence | A cadence that meets the recipe's support rules. |
| Censored edge | An event or interval cut off by a window boundary. |

Always state the definition with an active or plateau fraction. A half-height
span is not the same quantity as time spent in a high state.

## Curation and export

| Term | Meaning |
| --- | --- |
| Curation | A project's saved window bounds, exclusions, notes and concerns. |
| Exclusion | A decision to leave data out, with one specific reason and an explicit scope: an ROI in one window, an ROI throughout a recording, a window, or a recording. |
| Concern | A recorded problem that keeps the data in the cohort. |
| Recipe | The saved set of measurement settings. |
| Membership | The recordings, windows and ROIs included in a cohort or an export. |
| Snapshot | A named export of a saved membership and recipe, with features, events and inspection history. |

## Evidence

| Term | Meaning |
| --- | --- |
| Reference | Comparison values used to test one named explanation. |
| Working rule | A versioned decision rule used while exploring, with explicit settings and measured performance on named references. |
| Sensitivity | A repeat of a calculation with one named alternative setting. |
| Error rate | The fraction of known reference cases that a rule misclassifies. State the error type and the reference set. |
| Reference positive rate | The fraction of reference cases that a rule calls positive. Use it when the true class of the cases is unknown. |
| Nuisance | Variation from optics, perfusion, bleaching or reporter chemistry. |

## Method status

| Word | Meaning |
| --- | --- |
| Working | Used now for standard measurements. |
| Optional | Available for a named question. |
| Parked | Extended only for a named question that could change a decision. |
