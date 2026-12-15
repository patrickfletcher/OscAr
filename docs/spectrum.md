# Measure power across frequencies

A fluorescence trace can repeat every 16 seconds and still have its
strongest spectral component at 8 seconds. Sharp or double-peaked pulses
put power at multiples of the repetition frequency. Check the original
trace alongside the spectrum before assigning a period.

The Python function `estimate_spectrum` measures one region, readout and
window at a time. It uses the same baseline correction and longest
retained stretch as the peak detector. You can compute it directly on an
observation, independently of the amplitude required to count peaks.

```python
import numpy as np
from oscarkit import estimate_spectrum
from oscarkit.model import Observation

t = np.arange(256) * 0.5  # seconds
y = 2 * np.sin(2 * np.pi * t / 16) + 3 * np.cos(2 * np.pi * t / 8)
trace = Observation.from_arrays(t, y, cadence_s=0.5, unit="ratio")
spectrum = estimate_spectrum(trace)
if spectrum.status == "ok":
    print(spectrum.frequency_hz[np.argmax(spectrum.psd)])  # 0.125 Hz
    print(round(spectrum.total_power, 2))  # 6.5 squared ratio units
```

`psd` gives power density in squared signal units per hertz. The integral
over all frequency bins gives the mean square weighted by the squared
Hann window. The taper gives less weight to the ends of the stretch. By
default the mean is removed before tapering. Choose `detrend="linear"` to
remove a straight line or `detrend="none"` to keep the mean.
[SciPy periodogram](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.periodogram.html)

**Check the time span.** At least ten retained samples and ten regularly
spaced points are needed. An unmarked missing sample or a long acquisition
delay splits the trace. A permitted bridge can supply interpolated grid
values. `observed_slices` identifies the source samples and `n_filled` counts
grid times that do not coincide with a retained sample within clock tolerance.
With all stretches selected, pass `segment=0`, `segment=1`, and so on to
inspect them separately.

**Read frequency spacing in context.** In the example the evaluated bins
are about 0.001 Hz apart. The analyzed duration is 127.5 seconds, giving
an inverse duration of about 0.008 Hz. Extra bins from zero padding draw
the spectral curve more finely. A longer recording supplies the evidence
needed to distinguish nearby slow components.
