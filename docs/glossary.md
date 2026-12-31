# Glossary

Use this page when a label on the trace or a column in an exported table is
unfamiliar. The [practice recording](getting-started.md) shows where to find
these values. Each table gives the term OscarKit uses and its meaning. The last
column lists other names you may meet in the inspector, in earlier versions or
in other software. OscarKit's guides use the term in the first column.

## Recordings and identity

| Term | Meaning | Other names |
| --- | --- | --- |
| Recording | One acquisition, with its time axis, sample gaps and protocol marks. | |
| Sample | One measurement time in the acquisition. Its `sample_index` counts from zero in the imported recording. Its `source_row` gives the original worksheet or CSV row, counting from one. | |
| Source time | The time on the acquisition clock, in seconds. An edited file can start after zero. | |
| Protocol mark | An annotation at a time in the recording, such as a solution change. A dashed line shows the mark on the trace. | Time mark, source mark |
| Sampling interval | The usual time between consecutive samples, in seconds. OscarKit uses the most frequent step in the whole recording, unless you declare the interval. A recording without a single most frequent step needs a declared interval. Its reciprocal is the sampling frequency. | Cadence |
| Channel | A signal column in the source file, such as an acquired intensity or a ratio calculated by the instrument. | |
| Readout | A signal measured for every region of interest. Each readout reads one channel and has its own units and processing settings. | |
| Region of interest (ROI) | The part of an image you outlined for measurement. | Region |
| ROI box | The rectangle given by the top-left location, width and height of an ROI in pixels. The ROI map uses it to check a recorded outline or estimate an ellipse. | |
| ROI outline | The boundary drawn around an ROI during acquisition. A MetaFluor region file can supply its vertices in pixels. | |
| Parent ROI | An ROI that contains other ROIs. A child ROI names its parent in the project's ROI table. A top-level ROI has no parent. | ROI family |
| Trace | The samples of one readout for one ROI, as drawn on the screen. | |
| Window | The part of a recording selected for measurement. Its bounds are in seconds, and samples at both bounds are included. Every ROI in the recording shares the window. | Segment, in the MATLAB OscAr toolbox |
| Condition | A label for what the protocol applied during a window, such as a solution. It never changes a calculation. | Baseline period |
| Protocol | In [Cohort](import.md#check-a-cohort), the sequence of window conditions in time order. It includes repeats, unlabelled windows and excluded windows. | |
| Commanded exposure | The interval in which the protocol applied a window's condition. A window can be trimmed inside it. | |
| Observation | One measurement unit: one readout of one ROI in one window of one recording. Each row of `features.csv` is one observation, except that an ROI [awaiting a parent decision](peaks.md#read-the-tables) has no row. | |
| Bundle | A [starting set of columns](peaks.md#choose-a-bundle) in **Values**. The columns share a question. Each has its own availability count. | |
| Cohort | The recordings you inspect together. The [Cohort tab](import.md#check-a-cohort) shows their windows, conditions and ROI counts. | |
| Recording metadata | A set of named fields for each recording, such as donor ID, treatment group and batch. Each field has its own [column](import.md#enter-recording-metadata). | |
| Biological unit | A biological source of interest, such as one donor or one culture. Its ID can link several recordings. | |
| Experimental unit | The entity assigned independently to a treatment. The experimental design determines whether this is the biological unit. | |
| Project | A folder that holds the samples, settings and curation decisions for one or more recordings. It reopens after the source file moves. | |

## Samples and segments

| Term | Meaning | Other names |
| --- | --- | --- |
| Missing sample | A recorded time without a usable value. It ends a segment. | |
| Gap | A step between consecutive samples longer than the gap limit, which is 1.5 sampling intervals by default. A gap ends a segment. | Acquisition gap |
| Sample exclusion | Samples left out of the measurements of named readouts and ROIs, with a recorded reason. It covers a closed time span, or a number of samples after every gap. The project keeps the excluded values. | |
| Excluded span | The time from the sample before a run of excluded samples to the sample after it. At a window edge the span stops at the first or last sample in that window. | Footprint, repair, recovery |
| Segment | An uninterrupted part of a window. A missing sample, a gap or an exclusion that is not bridged ends it. Detectors and spectra never join segments. | Stretch, block |
| Bridge | A short exclusion whose retained neighbors stay in the same [segment](peaks.md#check-an-interruption). Only calculations that need a regular time grid interpolate between them. Interpolated values never count as observed samples. Bridges are off unless you set a maximum width. | Processing bridge |
| Run | The consecutive retained samples inside a bridged segment. | |
| Reference segment | A window's longest segment by duration. The earlier one wins a tie. It supplies the window's spectrum. | Longest segment |
| Support policy | Which segments the detectors measure: only the reference segment (`longest_segment`, the default) or every segment (`all_segments`). | |
| Regular grid | Evenly spaced times used inside the spectrum and the filters. Values filled onto the grid are counted and never reported as samples. | |

## Baseline and detector input

| Term | Meaning | Other names |
| --- | --- | --- |
| Baseline | A fitted slow curve: a polynomial fit, or a quadratic-anchored Butterworth fit. Settings files name it `fit` in the `baseline` section. | Trend |
| Baseline correction | Subtraction of the baseline, or fractional change. Without a correction, measurements use the recorded values. | |
| Fractional change | `(F − B) / B`, where `F` is the recorded value and `B` the baseline. Its unit is `1`. | ΔF/F0, for intensities |
| Corrected signal | A readout after baseline correction. | Corrected trace |
| Detector input | The values both detectors receive: the corrected signal, smoothed only when the settings ask for it. | |
| Smoothing | A low-pass filter on the detector input only. It is off by default. It can use a fixed cutoff in hertz or a spectrum-guided cutoff. The spectrum always uses the unsmoothed signal. | |
| Spectrum-guided smoothing | Smoothing whose cutoff comes from the adaptive peak of each segment's own spectrum. It is an explicit option, never a default. | |
| Range | The difference between two percentiles of a segment's detector input. By default they are its minimum and maximum. | |
| Minimum range | The [lower limit](peaks.md#choose-a-minimum-range) for a segment's range, in the detector input's units. Detection normally requires a range above this limit. The default is zero. With absolute thresholds, zero disables this check for the plateau detector. Even a flat segment can then have a [high or low state](peaks.md#inspect-plateau-states). | Minimum amplitude |
| Reversal threshold | How far the signal must move back from a maximum or minimum to confirm it. It is the larger of the minimum reversal and the reversal fraction times the range. | |
| Span level | The crossing level of a peak cycle: its trough level plus a fraction of its amplitude, one half by default. | Half-height level |
| Up and down thresholds | The plateau detector's levels. Rising above the up threshold enters the high state. Falling below the down threshold enters the low state. | |

## Events and cycles

| Term | Meaning | Other names |
| --- | --- | --- |
| Peak detector | Finds maxima and minima that the signal confirms by reversing past the reversal threshold. | |
| Plateau detector | Finds upward and downward threshold crossings between high and low states. | |
| Event | Any point a detector reports, of kind `maximum`, `minimum`, `up` or `down`. `events.csv` lists them. | Landmark, for any event |
| Crossing | The time the signal passes a level: the span level for peaks, or a threshold for plateaus. An `up` crossing rises and a `down` crossing falls. Its time can lie between two samples. | Transition |
| Landmark | An event that times cycles, such as a trough or an upward crossing. Each landmark measure is the time between two landmarks. | |
| Peak, trough | A peak cycle's maximum, and the two minima that bound it. | |
| Trough level | For a peak cycle, the mean of its two bounding minima. For a plateau cycle, its lowest value. | Baseline, in the MATLAB OscAr toolbox |
| Amplitude | A cycle's maximum minus its trough level, in signal units. A sine wave of amplitude A, in the signal-processing sense, gives 2A. | Height, peak-to-trough amplitude |
| Confirmation time | For a peak, the time of the later sample that completes a sufficient reversal. The peak time is when the signal reached its maximum. | |
| Censored | An event or state boundary that the detector cannot fully establish. A segment edge, an exclusion or an unknown starting state can limit what the detector observes. | Censored edge |
| Cycle | A peak cycle runs from one confirmed minimum to the next, with exactly one confirmed maximum between them. A plateau cycle runs from one upward crossing to the next, with exactly one downward crossing between them. | |
| Rejected cycle | A cycle that overlaps an excluded span. `cycles.csv` lists it with status `crosses_exclusion`, and no summary uses it. | |
| High, low and unknown states | The [plateau detector's states](peaks.md#inspect-plateau-states). A segment that starts between thresholds has an unknown state until its first crossing. | Active and silent phases |
| State width | The duration of a complete high or low state. A censored boundary leaves the full width unknown. | |
| Supplementary point | The first maximum and minimum of each accepted plateau cycle, listed in `points.csv`. They are not counted as events. | |
| High-state occupancy | High-state time divided by known high-plus-low time, under the plateau thresholds. Censored states count. `plateau_high_state_occupancy_lower` and `_upper` give its value if all unknown analyzed time were low or high. | Known-state occupancy; plateau fraction; duty cycle |

## Landmark measures

Each landmark marks a different part of a waveform. A crossing sits on a steep
edge and locates time precisely. A trough is wide and flat. OscarKit reports
each measure under its own name, so measures from different landmarks can be
compared. Each name joins the two landmarks it measures between, except
`outside_span_s` and `spectral_period_s`. "Period" alone names none of them.

| Name | Measure | Other names |
| --- | --- | --- |
| `trough_to_trough_s` | Time from one bounding trough of a peak cycle to the other | Cycle duration; period, in the MATLAB OscAr toolbox |
| `up_to_up_s` | Time between upward crossings in adjacent complete cycles | Period from rising crossings; the duration of a plateau cycle |
| `down_to_down_s` | Time between downward crossings in adjacent complete cycles | Period from falling crossings |
| `crossing_to_crossing_s`, with `crossing` set to `up` or `down` | The same, on the steeper crossing of each segment | Crossing interval; primary period |
| `up_to_down_s` | Time from a cycle's first upward crossing to its last downward crossing | Span duration; high duration; active duration |
| `up_to_down_fraction` | That time as a fraction of the cycle's duration | Span fraction; cycle high fraction; active fraction; `pf`, and its mean `pfMean`, in the MATLAB OscAr toolbox |
| `down_to_up_s` | Time from a downward crossing to the next upward crossing | Low duration, in a plateau cycle |
| `outside_span_s` | Time inside a peak cycle outside its span | Silent duration |
| `spectral_period_s` | Reciprocal of a spectral peak's frequency | Dominant period |

Statistics follow the name: `up_to_up_mean_s`, `up_to_up_sd_s`, `up_to_up_cv`
and `n_up_to_up`. In `features.csv` the detector comes first, as in
`peak_up_to_up_mean_s`. The adaptive peak's spectral period is
`adaptive_spectral_period_s`, and each fixed band's is
`band.<name>.peak.spectral_period_s`.
For plateau cycles, `cycle_up_to_up` summarizes the duration of each complete
cycle. The `up_to_up` columns use pairs of adjacent cycles.

## Timing and spread

| Term | Meaning | Other names |
| --- | --- | --- |
| Interval | The time between the same crossing in two adjacent complete cycles of one segment. Intervals never join segments, excluded spans or rejected cycles. | |
| Standard deviation (SD) | The sample standard deviation. | |
| Coefficient of variation (CV) | The SD of a measure divided by its mean. | Regularity |
| Enough adjacent intervals | A support flag. It is true when the longest run of adjacent intervals reaches the minimum, two intervals by default. White noise can meet this minimum. The flag alone cannot establish an oscillation. Its column ends in `timing_enough_adjacent_intervals`. | Period support; supported cadence |
| Raw mean | The arithmetic mean of the finite raw samples outside exclusions in a window, in the readout's units. | |
| Raw median | The median of those same raw samples, in the readout's units. | |
| Spread | The difference between two percentiles of the corrected signal. The inspector shows the 95th minus the 5th percentile across the window (`spread_p95_p5`). It includes noise. | Size |
| Signal range | The corrected signal's maximum minus its minimum. | |
| Root-mean-square (RMS) variation | The root mean square of the corrected signal about its mean, on the reference segment. | |
| Rhythm | A pattern that repeats at least twice in the observed window. | |
| Full-pattern period | The period of the whole repeating pattern. It can span several pulse cycles. | |

## Spectrum

| Term | Meaning | Other names |
| --- | --- | --- |
| Power spectrum | The power spectral density (PSD) of the reference segment's corrected signal, before any detector smoothing. OscarKit computes a periodogram with a Hann taper, in squared signal units per hertz. | |
| Total power | Power integrated over the entire reference spectrum, in squared corrected units. The taper gives more weight to the middle of the segment. | |
| Taper | A weighting applied to the samples before the spectrum is computed. | Window, in signal-processing texts |
| Detrending | Removal of the mean or a least-squares line from the reference segment before its spectrum is computed. It is separate from the baseline. | |
| Frequency resolution | The reciprocal of the spectrum's support duration, in hertz. Zero padding draws the curve more finely but adds no resolution. | |
| Resolution cell | The reciprocal of the reference segment's duration, in hertz. Agreement errors are counted in resolution cells. | |
| Fixed band | A named frequency range from the settings. Its band power integrates the spectrum over that range. Each band also reports its own spectral peak, in its `band.<name>.peak` columns. | |
| Support tier | How many cycles at a band's lower edge the segment's duration holds: unsupported, bare, limited or strong. The default boundaries are 2, 3 and 5 cycles. | |
| Target range | The frequency range the question is about. It bounds the adaptive peak search. | |
| Spectral peak | The unique largest maximum of the spectrum within a frequency range. Zero power, a flat spectrum or a tie gives no peak, and the status says which. | |
| Adaptive peak | The spectral peak in the search range. The search range is the target range, narrowed so that the segment holds the minimum number of cycles and each cycle holds at least five samples. | Dominant frequency |
| Relative primary power | Power in the primary band divided by power from the primary band's lower edge to the target range's upper edge. | |
| Harmonic | A whole-number multiple of a frequency. Sharp or double pulses put power at harmonics of their repetition frequency. | |
| Event–spectrum agreement | Whether a tested harmonic of the reference crossing frequency falls within the configured tolerance of the adaptive peak. The default tolerance is half a resolution cell. [H1 and H2](peaks.md#compare-the-spectrum-with-the-detectors) indicate matches at the crossing frequency and twice that frequency. [Relationship](peaks.md#compare-two-features) shows these matches for a spectral period and a reference crossing interval. | |

## Availability

| Term | Meaning | Other names |
| --- | --- | --- |
| Status | The reason a value is or is not available, such as `ok` or `no_complete_cycles`. Each group of values has its own status column. | |
| Unavailable value | An empty cell. Its status gives the reason. OscarKit never puts a zero in its place. | |
| Measured zero | A count that is truly zero, such as zero complete cycles on a flat segment. | |
| Support flag | A qualification that describes a value without removing it, such as enough adjacent intervals, a support tier, a near-edge flag or censoring. | |
| Unanalyzed segment | A selected segment that gave no measurement, for example one too short to filter. `n_unanalyzed_segments` counts them. | Partial result |

## Curation, settings and export

| Term | Meaning | Other names |
| --- | --- | --- |
| Raw file | A read-only copy of the original input file, including any unmeasured columns or worksheets. The project keeps it separately from the samples used for calculations. | |
| Pending change | A difference between the current draft and its starting or last saved state. Undoing the edit removes that difference. | |
| Curation | A project's saved window bounds, inclusion decisions, sample exclusions and notes. | |
| Inclusion | Whether a recording, a window, an ROI, or an ROI in one window is measured. An observation is measured only when all four are included. | |
| Exclusion | A decision to leave data out, with one specific reason and an explicit scope. An excluded observation keeps its row in `features.csv`, with its reason and no values. | |
| Note | Free text saved with a recording, window, ROI, ROI in one window or settings section that says why a choice was made, such as why a window's bounds are where they are. An exclusion keeps its reason separately. | |
| Settings | The saved scientific choices of a project. Shared sections, such as sampling and spectrum, apply to every readout. Processing sections, such as the baseline and the detectors, belong to one readout. | Recipe |
| Preset | A named settings file shipped with OscarKit, such as `demo` for the practice recording. A preset is not a validated scientific choice. | |
| Settings identity | The `settings_id` code computed from one readout's settings. Equal codes mean equal settings. Notes do not change it. | |
| Export | A new folder of tables written from results. Its name starts with `export-`, and a name is never reused. Spectrum tables and the [Excel feature workbook](peaks.md#read-the-tables) are optional. CSV files keep text exactly as saved. Excel can read text starting with `=`, `+`, `-` or `@` as a formula. Use the workbook for features. For other tables, choose **Data > From Text/CSV** and import those columns as text. | Snapshot, run folder |
| Inventory | `inventory.csv` lists each observation, its inclusion, any exclusion reasons and [pending ROI parent decisions](import.md#check-roi-parents). | Membership |
| Data dictionary | `data_dictionary.csv`: the name, unit, group, availability rule and definition of every exported column. | |
| Manifest | `manifest.json`: the package version, source revision, settings, source file digests and the samples behind each observation. | |

## Evidence

| Term | Meaning |
| --- | --- |
| Verification | A check that a calculation follows its definition, such as a hand-calculated answer. |
| Validation | Evidence that a method measures what a scientific use needs, on the signals and conditions it will meet. |
| Reference | Comparison values used to test one named explanation, such as other ROIs, other recordings or time-shifted traces. |
| Working rule | A versioned decision rule used while exploring, with explicit settings and measured performance on named references. |
| Sensitivity | A repeat of a calculation with one named alternative setting. |
| Error rate | The fraction of known reference cases that a rule misclassifies. State the error type and the reference set. |
| Reference positive rate | The fraction of reference cases that a rule calls positive. Use it when the true class of the cases is unknown. |
| Nuisance | Variation from optics, perfusion, bleaching or reporter chemistry. |
