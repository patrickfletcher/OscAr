# Choose settings

The settings decide what counts as a pulse. OscarKit starts with no baseline, no
smoothing and no minimum range. No settings have been validated for a particular
signal, so choose them on your own traces.

1. Choose **Measurement settings…**. Each readout has its own tab. **Shared** holds
   the settings for all of them.
2. Change a value and wait for **Preview**. The summary shows the new result.
3. Enter each value in the unit beside its field. With time in minutes, frequencies
   are in cycles per minute. 0.01 Hz is 0.6 cycles per minute.
4. Move between windows and regions of interest (ROIs). Try a typical trace, a
   weak one, a drifting one and a quiet one.
5. Choose **Apply to draft**, then save the project.

Settings apply to every recording, so each condition is measured the same way.
Choose them before you compare conditions.

## Choose a baseline

A baseline is a slow curve that OscarKit fits to the trace. Use one to remove
drift, or to express a change relative to that curve. Choose a **Baseline method**
first. Then set **Correction**. While it is **None**, the baseline is drawn and
nothing is corrected.

| Your question | **Correction** | Example |
| --- | --- | --- |
| How much did the signal change, in its own units? | **Subtract** the baseline | 1.24 over a baseline of 1.20 gives 0.04. |
| How large is the change compared with the baseline? | **Fractional** change, (F − B) / B | 220 over a baseline of 200 gives 0.10, or 10%. |

- **Subtraction** suits ratios and voltages. **Fractional change** suits
  intensities that differ in brightness. It misleads when the baseline is near
  zero or negative, as it can be for a voltage.
- **Subtract the camera background first.** Do it before you import intensities. A
  background offset makes a fractional change smaller.
- **Start simple.** Use a polynomial of degree 0 or 1, which is a constant or a
  straight line. A more flexible fit can follow the slow part of a real response
  and remove it.
- **To compare levels, use the raw mean.** Each window gets its own baseline, so
  correction can remove the difference between two windows.

The anchored Butterworth method follows more complex drift. It fits a quadratic,
then adds the slow part of what remains.

- **Transition frequency** sets which changes count as slow. A period of 100 s is
  0.01 Hz. With subtraction, a sine wave at this frequency loses about half its
  amplitude. Keep the transition well below the frequency of your pulses.
- **Maximum interpolation gap** lets the fit cross excluded samples. Two sampling
  intervals cross one excluded sample. A wider exclusion leaves the window without
  corrected values.

The **Baseline** button above the traces is a shortcut to the same choices.
**Subtract constant** removes the mean of each window.

## Choose a minimum range

By default, OscarKit looks for pulses in any trace that is not flat. Noise then
gives cycles. Set a minimum range to stop this.

1. Find a quiet trace, recorded and corrected like the others. Read its
   **Signal range**.
2. Enter a value a little above it in **Minimum range**.
3. Check a weak trace and a noisy trace. The weak one should keep its pulses.

A segment whose range is at or below the minimum gives zero cycles. The value uses
the units of the corrected signal. After fractional change, 0.05 means 5%.

**One large pulse can hide small ones.** A turning point counts only if the signal
reverses by at least 35% of the segment's range. Five pulses of height 1, 1, 4, 1
and 1 gave no complete cycle in a test. Check the markers on a trace with uneven
pulses. Lower **Reversal fraction** to find the small ones. Then set
**Minimum reversal**, in signal units, above the noise.

## Smooth the detector input

**Detector smoothing** helps when fast noise breaks up a slow pulse. It changes
only what the detectors see.

- **Fixed** removes variation faster than **Fixed cutoff**. A sine wave at the
  cutoff loses half its amplitude. Set the cutoff well above the frequency of your
  pulses.
- **Spectrum guided** sets the cutoff from each trace's own spectrum. The detectors
  and the spectrum then share evidence, so their agreement
  [says less](measurements.md#does-it-oscillate). Noise can also set the cutoff.

A segment that is too short for the filter has no cycle count. The value is blank,
not zero, with the status `filter_unsupported`.

## Measure across an interruption

These settings are under **Shared**.

- **Detector segments.** The detectors use only the longest segment of a window.
  Choose **All segments** to use every one. A cycle still cannot cross a break.
- **Maximum bridge.** A bridge keeps both sides of a short exclusion in one
  segment. Measure its width between the last good sample before and the first
  good sample after. A cycle that overlaps the excluded time never counts. A
  bridge cannot join a gap or a missing sample.

## Choose a frequency range

Under **Shared**, enter the shortest and longest periods that interest you in
**Target period range**, such as `1, 10` for 1 to 10 min when time is in minutes.
OscarKit then searches for the strongest [spectral peak](spectrum.md) in that range.
It leaves out any period longer than half the segment, and can then report a shorter
one, marked **Edge** in **Features**. Use a window at least twice as long as the
longest period.

Choose **Add band** and enter a name and two frequency limits to measure the power in
that band. Set **Primary band** to the
band that answers your question.

## Keep settings in a file

A saved project holds its settings in `settings.toml`. The same format works
[in Python](python.md#choose-settings), and in the inspector with
`oscarkit-inspect recording.xlsx --settings settings.toml`. This example sets each
choice above for a readout named `ratio`.

```toml
[project.sampling]
bridge_max_s = 24

[project.support]
policy = "all_segments"
minimum_intervals = 2

[project.spectrum]
target_hz = [0.004, 0.02]
bands = [
    { name = "primary", low_hz = 0.006, high_hz = 0.012 },
    { name = "fast", low_hz = 0.012, high_hz = 0.02 },
]

[readouts.ratio.baseline]
correction = "subtract"
fit = { method = "polynomial", degree = 1 }

[readouts.ratio.detector_input]
minimum_range = 0.5
smoothing = "fixed"
lowpass_cutoff_hz = 0.02
note = "Three times the range of the quiet control."
```

Files use seconds and hertz. A `note` records why you chose a value.
