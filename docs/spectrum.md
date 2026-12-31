# Read a power spectrum

A power spectrum shows how the variation in a signal is spread over frequency.
A signal that repeats every 100 s has power near 0.01 Hz. OscarKit computes the
spectrum for the longest segment of each window, before any smoothing.

## Check it in the inspector

1. Select a window and a region of interest (ROI). Choose **Spectrum** on the
   toolbar.
2. Find the hollow marker. **Peak period** gives the period at that frequency.
   Compare it with the spacing of the pulses on the trace.
3. Check the shaded search range. Dashed edges mark named frequency bands.
   Hover over the heading for the limits.

With **View → Time unit → min**, frequency is in cycles per minute. Otherwise it
is in hertz (Hz). With **Overlay** on, each spectrum uses the scale that matches
its color. Compare the peak frequencies, not the heights.

If the marker is missing, read the reason above the plot. A flat signal has
zero power and no peak.

## What a spectral peak can tell you

- **It is not always the repetition rate.** A trace can repeat every 16 s and
  have its strongest peak at 8 s. Sharp pulses, or pulses in pairs, put power at
  multiples of the repetition frequency. **H2** in **Features** marks this case.
- **It does not prove an oscillation.** Noise, slow drift and a single step can
  each give a peak. See [Does it oscillate?](measurements.md#does-it-oscillate)
- **Short windows blur it.** The [frequency resolution](glossary.md#spectrum) is
  one divided by the length of the segment. A 100 s segment cannot separate
  0.010 Hz from 0.015 Hz, however smooth the curve looks.
- **The ends count less.** A Hann taper gives less weight to samples near the
  ends of the segment. The same pulse adds less power there.

## Total power and band power

**Total power** adds up the whole spectrum, in squared signal units. **Band
power** adds up one [frequency band](settings.md#choose-a-frequency-range).
Both include noise. Use the same band for every recording you compare.

A band needs enough data. The segment must hold at least two cycles at the
band's lowest frequency. The highest frequency must be at or below half the
sampling frequency, and within your target range if you set one. An unsupported
band stays blank, with a reason.

**[Check the sampling interval](import.md#check-the-sampling-interval) first.**
Even a small error can make OscarKit interpolate between samples.
Interpolation can reduce power at high frequencies.

## Find it in the export

| Question | Column in `features.csv` |
| --- | --- |
| Did OscarKit use the expected interval and all grid points directly? | `spectrum_sampling_interval_s` gives the interval in seconds. `spectrum_n_filled` is zero when no points needed interpolation. |
| Which frequency is strongest in the search range? | `adaptive_frequency_hz`, and its period `adaptive_spectral_period_s` |
| How much power is there in total? | `spectrum_total_power` |
| How much power lies in the band named `primary`? | `band.primary.power` |
| How many cycles support that band? | `band.primary.cycles_at_lower_edge`, and its tier in `band.primary.support_tier` |
| Does the peak detector agree with the spectrum? | `peak_agreement_agrees` and `peak_agreement_matched_harmonic` |

In Python, [calculate a spectrum](python.md#calculate-a-spectrum) for one trace.
