# Judging an oscillation

Purpose: work out how OscarKit should help someone answer "does it oscillate?" and "how many oscillate?".
Read when: changing how detector and spectrum evidence is combined, named, displayed or counted, or writing guidance about it.
Update when: a rule is tried, chosen or dropped, or the terms for the answer change.

These are the questions many users bring. OscarKit supplies the evidence and
leaves the judgement to them. That is honest and incomplete. The design is
[open](decisions.md#open-decisions). The public guidance is
[Does it oscillate?](../../docs/measurements.md#does-it-oscillate)

## What the evidence can do today

A small test on 30 December 2026 counted how often each check passed. It used 200
manufactured traces per signal, each with 300 samples at 2 s. Noise has a
standard deviation of 1 before drift or pulses. Smoothing was off.

| Signal | Two intervals in a row | Peak detector at H1 | Both detectors at H1 |
| --- | ---: | ---: | ---: |
| White noise | 100% | 1% | 0% |
| Slow noise, AR(1) with coefficient 0.9 | 100% | 7% | 1% |
| Slow noise, AR(1) with coefficient 0.98 | 33% | 14% | 2% |
| Six pulses at random times | 83% | 21% | 12% |
| 60 s sine, amplitude equal to the noise | 100% | 0% | 0% |
| 60 s sine, amplitude 3 times the noise | 100% | 69% | 4% |
| 60 s sine, amplitude 10 times the noise | 100% | 100% | 99% |
| 200 s sine, amplitude 10 times the noise | 4% | 91% | 81% |
| 400 s sine, amplitude 10 times the noise | 0% | 0% | 0% |

- **The interval minimum does not separate noise from an oscillation.** Its name
  and its asterisk must not suggest that it does.
- **Agreement of both detectors with the spectrum does,** on these signals. This
  supports the user's idea of trusting a trace when they agree.
- **Agreement misses weak oscillations** until the detector input is smoothed. A
  fixed 0.05 Hz cutoff raised the weakest sine from 0% to 70%, and the middle one
  from 4% to 100%. All three kinds of noise stayed at about 5% or less.
- **Spectrum-guided smoothing weakens the check.** Agreement of both detectors on
  slow noise rose to 12%, because the spectrum also sets the filter.
- **A short window cannot answer.** A clean sine needs about five periods to give
  three complete cycles from any starting phase. The 200 s sine fits three times and gives too
  few intervals in a row. The 400 s sine fits once and a half.
- **Regularity is a separate question.** Random pulses repeat without a period.
  The coefficient of variation was near 0.5 for them and for noise, and below 0.1
  for a clear sine.

The test is provisional. It covers one duration, one sampling rate and default
thresholds. It has no drift with an oscillation and no real recording.

## Two readouts

A project can measure two signals in the same ROI and window. Agreement between
them is a further kind of evidence. A second test used 200 pairs of traces for each
case, with a fixed 0.05 Hz cutoff. The oscillations had an amplitude of 6 times the
noise and a period from 50 to 80 s.

| Pair | Mean intervals within 10% | All four detectors at H1 and intervals within 10% | Steady delay |
| --- | ---: | ---: | ---: |
| Independent white noise | 14% | 0% | 2% |
| Independent slow noise | 13% | 0% | 3% |
| Shared artifact plus noise | 46% | 1% | 34% |
| Locked oscillations | 100% | 100% | 100% |
| Unrelated oscillations, same period | 100% | 100% | 100% |
| Unrelated oscillations, own periods | 39% | 39% | 23% |

A delay counts as steady when the phase of one signal's rises within the other's
cycles has a mean resultant length above 0.8.

- **Agreement across readouts supports that an oscillation is real.** Independent
  noise did not pass.
- **It does not show that the signals are linked.** Unrelated oscillations with one
  period look locked in any single trace. A link needs the same delay across many
  ROIs and recordings.
- **A shared artifact imitates locking.** Movement and a shared channel reach both
  signals.
- Possible measures include the delay between events, its spread across ROIs, and
  coherence. None exists in OscarKit. Each needs a control that shifts one signal in
  time, or pairs signals from different ROIs.

## Default and detail

- **The default is short:** set a minimum range, look at the trace, check **H1** on
  both detectors, and choose one of three answers. It should serve most traces with a
  clear oscillation.
- **Doubt goes to "cannot tell".** Near the noise the checks miss real oscillations
  and pass some noise. Do not sharpen the default to decide these cases.
- **Detail is optional.** Regularity, smoothing, paired pulses and a second readout
  help someone who wants to look closer. Keep them out of the first steps.
- **Do not promote it yet.** The evidence is manufactured. Check the default on real
  recordings with judgements by eye before a guide calls it reliable.

## What a good answer needs

- **Three outcomes:** supported, not supported, and cannot tell. The third covers
  short, interrupted and excluded windows. Folding it into "no" would make a short
  window look like a drug effect.
- **The checks stay visible** beside the outcome, each with its value. The outcome
  never hides or removes a measurement.
- **One rule for every observation,** with its settings saved, exported and named
  in the settings identity. A rule tuned per condition would create the effect.
- **A person can disagree.** A judgement by eye is curation. Record it separately,
  with a reason, so the two can be compared.
- **Counts keep their denominator.** "8 of 12, and 3 cannot tell" is a result. "8
  oscillate" is not. Count by biological unit too.
- **It feeds the comparison.** Whether an ROI oscillates is a yes-or-no response,
  and its timing exists only among those that do. See
  [statistical models](comparison.md#statistical-models).

## Approaches

| Approach | For | Against |
| --- | --- | --- |
| Evidence side by side, and the user applies a rule | Works today | Repeated by hand for every ROI. Hard to report. |
| A named rule in the library, with visible checks | Same rule for a script, an export and the inspector | Needs measured error rates on named references before anyone relies on it |
| A test against a null, such as time-shifted or phase-randomized traces | Gives an error rate for each recording | A p-value answers "not this null", which is narrower than "oscillates". Costs many runs. |
| A judgement by eye, saved as curation | Uses what the expert sees | Slow, and it varies between people |

**Proposal.** Build the second and record the fourth beside it. Use the third to
measure the second. Start with the checks in the public guide, on manufactured
signals that include drift, uneven pulses, double pulses and short windows. Then
compare the rule with judgements by eye on recordings kept outside this
repository.

## Words

- Say that a trace **supports**, **does not support** or **cannot show** an
  oscillation. Avoid "is oscillatory", "significant" and "confirmed".
- Keep **pulse** and **cycle** for what a detector finds, whatever the outcome.
- **Oscillation** is the thing being judged. It is not the name of a column.
- Name the outcome after its rule, so that a changed rule cannot reuse the name.
