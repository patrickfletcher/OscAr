# Roadmap to version 1.0

Purpose: order the remaining work into slices, each with a deliverable, a check and a stopping point.
Read when: choosing the next task, or checking what a slice must deliver.
Update when: a slice lands (delete its row and update the statuses in the architecture and the coverage table), or the scope or order of the work changes.

The core comes first. R1 and R2 restructure the working package into the
shapes that later work uses, and leave every value unchanged. R3–R7 port the
remaining core methods. The desktop rebuild starts after R2 and runs
alongside them. Sensitivity evidence, the reproduction check and the release
follow. Each method slice finishes with the
[completion steps](design/reproduction.md#how-a-method-port-is-completed). The
[architecture](design/architecture.md) describes the target of each slice.

## Library

| Slice | Deliverable | Check |
| --- | --- | --- |
| R1. One composition, shared records | `analyze` computes the baseline, support, reference spectrum, detector input and peaks once, through a `SupportResult`. Records shared by both detectors store their resolved thresholds and are keyword-only. Detector preparation is separate from detection. A `Status` enum with descriptions. Rule versions and named tolerances in `_rules`. One private module per method. The [resolved vocabulary](design/decisions.md#vocabulary-for-r1) is applied to code, guides, the inspector and the glossary. The [timing decision](design/decisions.md#timing) is settled. | Every known-answer, reference and inspector test passes with unchanged values. The prototype's peak, baseline and spectrum comparisons pass again. |
| R2a. Settings contract | Settings sections, schema version, reading and writing in `settings`, settings identity, complete settings per readout, readout declarations and field metadata | Round trip of every section; the identity is stable across platforms; earlier shorthand names still load |
| R2b. Project contract | Multi-recording layout with `recordings.csv` and declared metadata. Window condition. Exclusions at four scopes, sample exclusions and notes. `Observation` holds numerical inputs only. Typed source provenance, MetaFluor recognition in `_metafluor` and `Recording.from_arrays`. One project draft and one Save. The error hierarchy. Before starting, ask the first two [lab questions](design/decisions.md#lab-feedback-that-could-change-the-design). | Save and reopen reproduce two readouts with different corrections. Interrupted saves and conflicts recover. A re-import keeps decisions on their ROIs. Projects saved before R2 are disposable. |
| R2c. Export contract | Column catalog; `features`, `events`, `cycles`, `inventory`, `data_dictionary` and a manifest with schema versions; counts by event kind; `true` and `false`; `ObservationResult.features()` | An export schema test. Script and inspector exports agree byte for byte. Every column has a dictionary entry. |
| R3. Plateau detector | Relative-range and absolute modes on the shared records; states, occupancy and its bounds | Hand-counted states, a constant high trace with zero transitions, a censored first state and a gap. A captured reference and the prototype's comparison. |
| R4. Summaries | Sample accounting, raw level, baseline summaries, spread and RMS variation, median amplitude, dispersion, durations, slopes, and rising and falling timing separately | Known answers and the prototype's comparison |
| R5. Spectrum completion | Named bands from settings, relative primary power, support tiers, the adaptive peak, a spectrum table and the frequency flag on timing | Known answers, including Parseval's identity, and the prototype's comparison |
| R6. Guided detector input and agreement | The spectrum-guided cutoff as an explicit option, and event–spectrum agreement | The noise-only control, known pulses and the prototype's comparison |
| R7. After-gap exclusion rule | A saved rule that expands to sample exclusions on the full recording | A re-import and a trim keep the same affected samples |

## Desktop

Start after R2 and alternate with R3–R7. The
[desktop design](design/desktop.md) gives the architecture and the controls.

| Slice | Deliverable | Check |
| --- | --- | --- |
| D1. View model and project browser | A Qt-free view model. Recordings, windows and ROIs in one navigator with keyboard movement. One or two readouts on linked time axes. Adding recordings to a project. Background computation with a cache keyed by computation identity. Display preferences. | Selection and navigation tests without widgets. A stale result is never drawn. Plotted samples match a script for both readouts. Latency within the budgets on a named machine. |
| D2. Curate on the trace | Draggable bounds with a support preview, one-sample nudges and numeric entry. Windows proposed from protocol marks and accepted explicitly. Exclusions at four scopes with reasons, notes, undo, redo and Save project. | Trim, undo, redo, save and reopen; native indices match Python. Other windows keep their events. Affected markers clear at once. |
| D3. Settings editor | Generated from field metadata. A preview labelled **Preview** on the same axes. Saving names the readouts that change. | One shared value changed for both readouts appears identically in both detector inputs and in the exported settings |
| D4. Spectra, plateaus and availability | A spectrum panel with bands and the search range. Plateau states. Segments, bridges and excluded spans. Blanks explained where they appear. Export from the inspector. | Each drawn element matches its exported record. Pending, failed, excluded, unavailable and zero-event states look different. |

## After the core

| Slice | Deliverable |
| --- | --- |
| S1. Sensitivity evidence | The DPSS spectrum, threshold sweeps and, if needed, waveform recurrence, as [decided](design/decisions.md#sensitivity-evidence-after-the-core) |

## Validation and release

| Step | Deliverable | Done when |
| --- | --- | --- |
| V1. Lab sessions | The [lab questions](design/decisions.md#lab-feedback-that-could-change-the-design), asked with the rebuilt desktop on a clean lab machine | The findings have changed or confirmed labels, packaging and priorities |
| V2. Reproduction check | The comparison in the prototype that the reproduction target describes | Its [done-when conditions](design/reproduction.md#done-when) hold |
| V3. Public repository | The name is confirmed, the private-pattern check is clean and the user pushes | CI passes on Linux, Windows and macOS |
| V4. Release 1.0 | Guides for every working feature, the changelog, settled citation and credit, and installed distributions tested on the supported platforms | The release is tagged |
