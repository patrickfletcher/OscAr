# Choose what a change in signal means

Open a recording with the baseline set to **None** to inspect its original
values and protocol marks. Before measuring a pulse, decide what its amplitude
should mean. Let $F$ be the recorded value and $B$ the baseline at that time.

| Question | Calculation | Example |
| --- | --- | --- |
| How much did the ratio or intensity change in its original units? | Subtract the baseline, $F-B$. | A ratio of 1.24 against a baseline of 1.20 gives a change of 0.04 ratio units. |
| How large was the change compared with the local fluorescence level? | Use fractional change, $(F-B)/B$. | An intensity of 220 against 200 gives 0.10, or 10%. OscarKit exports the fraction with unit `1`. |

Subtraction is a useful starting point for a ratio whose differences already
have meaning. Fractional change can help compare intensities on different
brightness scales. Multiplying the entire intensity trace by two also doubles
its fitted baseline, leaving the fraction unchanged. Adding a background
offset changes the denominator and therefore changes the fraction.
Choose the correction for the question you want to answer.

**Choose the baseline separately.** A polynomial fit uses the finite,
unexcluded samples in your selected window. Degree 0 fits their mean.
Degree 1 fits a line and degree 2 fits a quadratic. A fit follows part of
any sustained biological change as well as drift. To compare steady levels
between exposures, keep the original signal available. Independently
centering each exposure can remove the difference you want to measure.

If the drift bends more than a quadratic can follow, a filtered baseline
can follow slower changes. OscarKit first fits a quadratic, then adds the
slow component of the remaining signal to that fit. Choose the transition
frequency with the pulse periods you want to preserve in mind. For example,
a period of 100 seconds corresponds to 0.01 Hz. A pulse repeating at that
frequency can lose substantial amplitude. For a long sine wave sampled at
regular intervals, subtraction retains half its amplitude at the transition,
away from the recording edges. Always inspect the original trace alongside
the fit when a slow response matters.

By default, one fit uses all retained samples in the selected window.
Set `split = "at_breaks"` in the readout's baseline section to fit separate
pieces on either side of an interruption. Choose `"when_excluded"` to split
only windows with an explicit sample exclusion. A piece too short for the
requested degree has no baseline. The other pieces can still give measurements.

The threshold for detecting a pulse uses the corrected signal's units.
For fractional change, a minimum range of 0.05 means 5% of baseline.
The default minimum range is zero. Use a quiet interval to choose a
positive threshold when fit roundoff or measurement noise matters.
[Choose a minimum range](peaks.md#choose-a-minimum-range)
At a fitted magnitude of $10^{-12}$ or less in source units, fractional
change is unavailable for that sample. Check whether your baseline is
meaningful even when it exceeds this numerical limit.

## Try both on one trace

`fit_baseline` fits a baseline and applies the chosen correction.

```python
from oscarkit import fit_baseline
from oscarkit.model import Observation
from oscarkit.settings import BaselineSettings, PolynomialFit

trace = Observation.from_arrays(
    [0, 1, 2, 3, 4], [90, 100, 120, 100, 90], sampling_interval_s=1, unit="counts"
)
for mode in ("subtract", "fractional"):
    baseline = BaselineSettings(fit=PolynomialFit(degree=0), correction=mode)
    result = fit_baseline(trace, baseline)
    print(result.corrected[2], result.unit)  # 20 counts, then 0.2 in unit 1
```

To use a fitted baseline for peaks, pass the same choice as
`ReadoutSettings(baseline=baseline)` to `analyze`. To save it in a
settings file, add a section like this one for the readout. The practice
recording's readout is named `ratio`.

```toml
[readouts.ratio.baseline]
correction = "fractional"
fit = { method = "polynomial", degree = 1 }
```

For a filtered fit, the following settings suit a recording sampled about
once per second. Here the interpolation limit is two seconds between
retained samples. The filter uses a one-second grid internally and returns
the baseline at the original retained times. Missing and excluded samples
stay empty. A longer gap within a fit makes that fit unavailable. Dropping
`grid_interval_s` uses the recording's sampling interval when known.

```toml
[readouts.ratio.baseline]
correction = "subtract"

[readouts.ratio.baseline.fit]
method = "anchored_butterworth"
transition_hz = 0.01
grid_interval_s = 1
max_interpolation_gap_s = 2
order = 3
```

The filter runs forward and backward with Gustafsson's edge treatment.
The transition frequency is the cutoff for one pass. If the last native
point falls between grid times, the last filtered residual is held there
while the quadratic continues to the native endpoint. Short windows and
numerically unsupported filter settings return a reason with the fit.
[SciPy Butterworth filter](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.butter.html) and [forward-backward filtering](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.filtfilt.html)

Other fluorescence packages also distinguish subtraction from normalization.
For example, CaImAn offers a subtraction-only option and separately sets
how it estimates baseline fluorescence. Its running-quantile estimate and
a polynomial fit can give different baselines on the same trace. [CaImAn 1.10.3 fluorescence settings](https://caiman.readthedocs.io/en/v1.10.3/core_functions.html#caiman.source_extraction.cnmf.estimates.Estimates.detrend_df_f)
