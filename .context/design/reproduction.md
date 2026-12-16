# Reproduction target

Purpose: state what version 1.0 must reproduce from the prototype, how a port is checked, and what is covered now.
Read when: choosing the next method, porting one, or judging whether a redesign may change a value.
Update when: a measurement group's status changes, or the user accepts a deferral or an intended difference.

## The requirement

Version 1.0 reproduces every per-observation measurement in the
prototype's feature table under the prototype's own settings. It also
reproduces the event, cycle, state and spectrum records behind them.
Reproduction comes first. The redesign judges its structure, names and
defaults against that reproduction.

- A redesign may change structure, names, units and defaults.
- A changed value needs an [intended difference](api.md#143-intended-differences)
  with a manufactured case that shows the reason.
- OscAr's defaults can differ from the prototype's settings. The settings
  must still be able to express the prototype's choices exactly.
- The prototype's settings values stay with the prototype during the port.
  They are reference inputs, not recommended presets.

## Where the reference lives

The prototype is a private research project. On the development
workstation, the untracked `.local/reference.md` gives its location, the
files to read for each method and the comparison commands. Read its code,
tests and method notes before porting a method. Port the behavior and write
new code here. Never copy its recordings, results, scripts or identities
into this repository. [AGENTS.md](../../AGENTS.md) states the rule.

## How a method port is completed

| Step | Where | Evidence |
| --- | --- | --- |
| 1. Definition, units, support rule and known failure cases | Read in the prototype; write here | Rule entry in the [API design](api.md#142-versioned-algorithm-rules); public guide under `docs/` |
| 2. Known-answer tests | Here | Expected values derived by hand, by identity or by an independent reference |
| 3. Manufactured reference | Captured from the pinned prototype; stored here | A fixture in `tests/fixtures/` and a test that compares every field |
| 4. Comparison on real recordings | In the prototype, against an installed wheel | A pass, or a manufactured counterexample brought back here |
| 5. Status | Here | The coverage table below |

Exact fields must match exactly: statuses, counts, sample indices, segment
and cycle membership, landmarks and flags. Floating-point fields use the
[comparison tolerances](api.md#144-golden-comparisons-normalization-and-tolerances).

## Coverage

Status words: **Done** (all five steps), **Partial**, **Missing**,
**Deferred** (the user accepted a reason), **Adopter** (project metadata
that an adopter joins by observation key).

| Measurement group | What the prototype reports for each observation | OscAr status |
| --- | --- | --- |
| Import and membership | Source samples and marks, sampling interval, exact closed window membership | Done |
| Sample accounting | Sample, missing, excluded and observed counts; duration; excluded spans; sampling irregularities (count, largest deviation, largest step) | Partial: membership and excluded spans only |
| Raw level | Start, end, mean and median of retained native samples | Missing |
| Baseline correction | Fit status, support count, parameters, fit error; fitted curve mean, minimum and maximum; subtraction or fractional change; split fits when samples are excluded | Partial: curve summaries missing |
| Size of the corrected signal | Percentile ranges (P99–P1, P95–P5, interquartile, maximum–minimum); centered root-mean-square variation on the reference segment | Missing |
| Support | Policy, status, reference segment bounds, duration and sample count; usable samples; segment count; gap limit | Partial: no single support record |
| Spectrum | Regular-grid counts and coverage; total power; resolution; power in named fixed bands (slow context, primary, fast, target); relative primary power and its status; cycles at each band's lower edge and support tier; adaptive peak frequency, period, power, status and edge flag | Partial: grid, total power, resolution and individual band power done |
| Sensitivity spectrum | The same primary band, relative power and peak from a discrete prolate spheroidal sequence (DPSS) multitaper estimate | Missing |
| Detector input | No smoothing; fixed low-pass cutoff; spectrum-guided cutoff (a multiple of the spectral peak, capped at a fraction of the Nyquist frequency) | Partial: guided cutoff missing. Decision: port it as an explicit option. |
| Peak detector summary | Event and cycle counts; analyzed duration; cycle duration mean, standard deviation (SD) and coefficient of variation (CV); size mean and median; active and silent duration means; span fraction; slope means; rejected cycles | Partial: median, dispersion, active and silent durations and slopes missing |
| Plateau detector summary | The peak summary fields, plus known-state occupancy and its bounds, known and unknown duration, complete high and low states, their mean widths and the duration-weighted cycle fraction | Missing; next method |
| Timing | For each detector: mean, SD and CV of same-direction crossing intervals; interval count; longest adjacent run; rising and falling means separately; selected landmark; support flag; whether the frequency lies inside the adaptive search range | Partial: dispersion, separate edges and frequency flag missing |
| Event–spectrum agreement | Reference-segment timing compared with the adaptive spectral peak, per harmonic, in resolution cells; matched harmonic; agreement flag | Missing |
| Settings sweeps | Ranges of timing, size, span fraction and occupancy across detector threshold grids; fraction of settings with a value | Deferred until the rest is done |
| Waveform recurrence | Recurrence score and pair count | Deferred until the rest is done |
| Records | Segment, event, cycle, plateau state and supplementary point records; long spectrum table | Partial: events only |
| Curation | Window bounds and notes; region-in-window exclusions with reasons; readout-specific sample exclusions; after-gap exclusion rules | Partial: saved sample exclusions and rules missing |
| Labels and metadata | Window condition and its neighbors; biological unit; dates; region role | Adopter, except a window condition label here |
| Review checklist | A project-specific working rule built on these measurements | Adopter |

## Done when

1. Every row is Done, Deferred or Adopter.
2. The prototype converts a copy of its project and runs a pinned OscAr
   build with its own settings. Every covered column matches within the
   tolerances. That comparison runs in the prototype.
