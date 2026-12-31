# Measure power across frequencies

A fluorescence trace can repeat every 16 seconds and still have its
strongest spectral component at 8 seconds. Sharp or double-peaked pulses
put power at multiples of the repetition frequency. Check the original
trace alongside the spectrum before assigning a period.

For a saved project, open **Features → Values**. Under **Bundle**, choose **Spectrum and timing**.
[Compare the peak with both detectors](peaks.md#compare-the-spectrum-with-the-detectors).
Use [**Relationship**](peaks.md#compare-two-features) to find harmonics and mismatches across recordings.
Choose **Show trace** to inspect one observation.

## Check the selected window

1. Select a window and an ROI in the explorer. Choose **Spectrum** on the toolbar
   or **View → Reference spectrum**.
   The spectrum uses the longest segment of
   the selected window, before detector smoothing.
2. Find the hollow marker on the spectrum. **Peak period** gives the period
   at that frequency. Compare it with the spacing between pulses on the
   corrected signal. The crossing interval below the plots comes from the
   peak detector.
3. Check the shaded search range. Dashed edges mark named frequency bands.
   Hover over the spectrum heading for limits and band availability.
   Use [Measurement settings…](peaks.md#change-measurement-settings) to
   preview a different target range or band.

With **Overlay** on, both spectra share the frequency axis.
Match each solid line to its axis by color. Read the circle on the left scale.
Read the diamond on the right scale. The density units and scales can differ.
Compare peak frequencies directly. Check each scale before comparing heights.

Choose **View → Time unit → min** to read frequency in cycles per minute.
Otherwise the inspector uses hertz (Hz). The density scale changes with
the frequency unit. The area under the curve stays the same.
Zooming in on frequency leaves the trace times alone.

If the marker is missing, read the reason above the spectrum.
A gap can prevent baseline fitting and leave the spectrum blank.
A flat signal can have zero power and still show a line at zero.

## Calculate a spectrum in Python

The Python function `estimate_spectrum` measures one ROI, readout and
window at a time. It uses the same baseline correction as the detectors, on
the window's reference segment: its longest segment. You can compute it
directly on an observation, independently of the range required to count
peaks.

```python
import numpy as np
from oscarkit import estimate_spectrum
from oscarkit.model import Observation

t = np.arange(256) * 0.5  # seconds
y = 2 * np.sin(2 * np.pi * t / 16) + 3 * np.cos(2 * np.pi * t / 8)
trace = Observation.from_arrays(t, y, sampling_interval_s=0.5, unit="ratio")
spectrum = estimate_spectrum(trace)
if spectrum.status == "ok":
    print(spectrum.frequency_hz[np.argmax(spectrum.psd)])  # 0.125 Hz
    print(round(spectrum.total_power, 2))  # 6.5 squared ratio units
```

`psd` gives power density in squared signal units per hertz. The integral
over all frequency bins gives the mean square weighted by the squared
Hann taper. The taper gives less weight to the ends of the segment. By
default the mean is removed before tapering. Choose `detrend="linear"` to
remove a straight line or `detrend="none"` to keep the mean.
[SciPy periodogram](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.periodogram.html)

**Check the time span.** At least ten retained samples and ten regularly
spaced points are needed. An unmarked missing sample or a long acquisition
delay splits the trace. A permitted bridge can supply interpolated grid
values. `observed_slices` identifies the source samples and `n_filled` counts
grid times that do not coincide with a retained sample within clock tolerance.
With all segments selected (`policy = "all_segments"`), pass `segment=0`,
`segment=1`, and so on to inspect them separately.

**Read frequency spacing in context.** In the example the evaluated bins
are about 0.001 Hz apart. The analyzed duration is 127.5 seconds, giving
an inverse duration of about 0.008 Hz. Extra bins from zero padding draw
the spectral curve more finely. A longer recording supplies the evidence
needed to distinguish nearby slow components.

## Measure a chosen period range

For periods between about 6.7 and 10 seconds, use the band from 0.10
to 0.15 Hz. Frequency is the reciprocal of period, so the longer period
sets the lower frequency. Apply the same band when comparing recordings.

```python
band = spectrum.band_power(0.10, 0.15)
print(band.status, round(band.power, 1), band.unit)  # ok 4.5 ratio^2
```

Band power measures variation at those frequencies, including any noise
in the band. The calculation includes the fraction of each bin that falls
inside the requested edges. By default the segment must span at least two
cycles at the lower edge. You can change this with `minimum_cycles`.
The upper edge must be at or below half the sampling frequency, and at or
below the upper edge of the target range when the settings give one.
A supported band on a flat trace gives zero. A band outside either limit
has an empty power value and a reason.

## Report the spectrum with each measurement

`analyze` and every export compute the same spectrum on each window's
reference segment. To name the frequency range of your question and the bands
to report, add a `[project.spectrum]` section to the settings file. For the
practice recording, these lines cover periods from 50 to 250 seconds.

```toml
[project.spectrum]
target_hz = [0.004, 0.02]
bands = [
    { name = "primary", low_hz = 0.006, high_hz = 0.012 },
    { name = "fast", low_hz = 0.012, high_hz = 0.02 },
]
```

| Question | Where to look in `features.csv` |
| --- | --- |
| Which frequency dominates the target range? | `adaptive_frequency_hz`, and its reciprocal `adaptive_spectral_period_s`. For R1 they give 0.00833 Hz and 120 s. |
| How much power lies in a band? | `band.primary.power`, in squared signal units. `band.primary.cycles_at_lower_edge` counts the cycles the segment holds at the band's lower edge, and `band.primary.support_tier` names its tier: unsupported, bare, limited or strong. |
| What share of the target's power lies in the primary band? | `spectrum_relative_primary_power` divides the primary band's power by the power from its lower edge to the target's upper edge. The band named `primary` is the primary band unless `primary_band` names another. |
| Do the detector and the spectrum agree? | `peak_agreement_agrees` compares the peak detector's mean interval between matching crossings with the adaptive peak. It describes both results and never removes a value. |

The control ROI also returns an adaptive peak, from its drift and noise. A
spectral peak alone does not show that a pattern repeats. Check the trace and
the detector's cycles as well.
