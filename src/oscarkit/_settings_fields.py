"""Field definitions shared by settings files, validation and editing clients."""

from dataclasses import dataclass


@dataclass(frozen=True, slots=True)
class FieldInfo:
    """Display label, unit, accepted domain and help for one settings field."""

    label: str
    unit: str
    domain: str
    help: str
    advanced: bool = False


SETTING_FIELDS = {
    "sampling.max_gap_intervals": FieldInfo(
        "Maximum gap",
        "intervals",
        ">= 1",
        "End a segment when a step exceeds this multiple of the sampling interval.",
    ),
    "sampling.bridge_max_s": FieldInfo(
        "Maximum bridge",
        "s",
        ">= 0",
        "Bridge an excluded span up to this width between retained neighbours.",
    ),
    "sampling.step_tolerance_s": FieldInfo(
        "Step tolerance",
        "s",
        ">= 0",
        "Count steps that differ from the window median by more than this value.",
        True,
    ),
    "support.policy": FieldInfo(
        "Detector segments",
        "1",
        "longest_segment | all_segments",
        "Choose the segments that contribute detector measurements.",
    ),
    "support.minimum_intervals": FieldInfo(
        "Minimum adjacent intervals",
        "intervals",
        "integer >= 1",
        "Count a timing as having enough adjacent intervals at this run length.",
    ),
    "spectrum.estimator": FieldInfo(
        "Estimator", "1", "hann", "Use a Hann periodogram on the reference segment."
    ),
    "spectrum.detrend": FieldInfo(
        "Spectral detrending",
        "1",
        "none | constant | linear",
        "Remove the mean or a fitted line before computing the spectrum.",
    ),
    "spectrum.target_hz": FieldInfo(
        "Target frequency range",
        "Hz",
        "0 < low < high",
        "Limit the adaptive peak search to these frequency bounds.",
    ),
    "spectrum.bands": FieldInfo(
        "Fixed frequency bands",
        "Hz",
        "named bands",
        "Integrate the spectrum over each listed band.",
    ),
    "spectrum.bands.name": FieldInfo(
        "Band name",
        "1",
        "unique identifier",
        "Identify a fixed frequency band in the results.",
    ),
    "spectrum.bands.low_hz": FieldInfo(
        "Lower band edge", "Hz", "> 0", "Set the lower integration limit."
    ),
    "spectrum.bands.high_hz": FieldInfo(
        "Upper band edge", "Hz", "> lower edge", "Set the upper integration limit."
    ),
    "spectrum.primary_band": FieldInfo(
        "Primary band",
        "1",
        "band name",
        "Identify the numerator of relative primary power.",
    ),
    "spectrum.minimum_cycles": FieldInfo(
        "Minimum cycles",
        "cycles",
        "> 0",
        "Require this many cycles at the lower search or band edge.",
    ),
    "spectrum.limited_cycles": FieldInfo(
        "Limited support",
        "cycles",
        ">= minimum_cycles",
        "Qualify a fixed band with this many cycles as limited.",
        True,
    ),
    "spectrum.strong_cycles": FieldInfo(
        "Strong support",
        "cycles",
        ">= limited_cycles",
        "Qualify a fixed band with this many cycles as strong.",
        True,
    ),
    "spectrum.minimum_samples_per_cycle": FieldInfo(
        "Minimum samples per cycle",
        "samples",
        ">= 2",
        "Limit the highest adaptive search frequency.",
    ),
    "agreement.harmonics": FieldInfo(
        "Compared harmonics",
        "1",
        "increasing positive integers",
        "Compare these multiples of the detector frequency.",
    ),
    "agreement.half_cells": FieldInfo(
        "Agreement tolerance",
        "resolution cells",
        "> 0",
        "Match a harmonic within this absolute distance.",
    ),
    "baseline.correction": FieldInfo(
        "Correction",
        "1",
        "none | subtract | fractional",
        "Report the raw signal, the difference or the fractional change.",
    ),
    "baseline.split": FieldInfo(
        "Separate baseline fits",
        "1",
        "never | at_breaks | when_excluded",
        "Choose where to fit an independent baseline.",
    ),
    "baseline.fit.method": FieldInfo(
        "Baseline method",
        "1",
        "polynomial | anchored_butterworth",
        "Choose the baseline to fit to retained native samples.",
    ),
    "baseline.fit.degree": FieldInfo(
        "Polynomial degree", "1", "0 | 1 | 2", "Fit a constant, line or quadratic."
    ),
    "baseline.fit.transition_hz": FieldInfo(
        "Transition frequency",
        "Hz",
        "> 0 and below grid Nyquist",
        "Set the low-pass transition frequency.",
    ),
    "baseline.fit.max_interpolation_gap_s": FieldInfo(
        "Maximum interpolation gap",
        "s",
        "> 0",
        "Limit the gap the baseline grid may span.",
    ),
    "baseline.fit.grid_interval_s": FieldInfo(
        "Baseline grid interval",
        "s",
        "> 0",
        "Specify a grid interval or use the recording interval.",
        True,
    ),
    "baseline.fit.order": FieldInfo(
        "Filter order per pass",
        "1",
        "integer >= 1",
        "Apply this filter order in each direction.",
        True,
    ),
    "baseline.fit.anchor_degree": FieldInfo(
        "Anchor degree",
        "1",
        "2",
        "Fit a quadratic anchor before filtering the residual.",
        True,
    ),
    "baseline.fit.edge": FieldInfo(
        "Filter edges",
        "1",
        "gustafsson",
        "Choose the initial conditions of the forward and backward filters.",
        True,
    ),
    "detector_input.smoothing": FieldInfo(
        "Detector smoothing",
        "1",
        "off | fixed | spectrum_guided",
        "Choose how each detector segment is smoothed.",
    ),
    "detector_input.range_percentiles": FieldInfo(
        "Range percentiles",
        "%",
        "0 <= low < high <= 100",
        "Set the lower and upper anchors of the detector range.",
    ),
    "detector_input.minimum_range": FieldInfo(
        "Minimum range",
        "detector signal",
        ">= 0",
        "Require this range to detect events.",
    ),
    "detector_input.interpolate_crossings": FieldInfo(
        "Interpolate crossings",
        "1",
        "boolean",
        "Interpolate the threshold crossing between adjacent samples.",
    ),
    "detector_input.lowpass_cutoff_hz": FieldInfo(
        "Fixed cutoff", "Hz", "> 0", "Set the cutoff for fixed smoothing."
    ),
    "detector_input.guide_multiplier": FieldInfo(
        "Guide multiplier",
        "1",
        "> 0",
        "Multiply the segment's adaptive peak frequency by this value.",
        True,
    ),
    "detector_input.guide_nyquist_fraction": FieldInfo(
        "Guide cutoff limit",
        "1",
        "0 < value < 1",
        "Limit the guided cutoff to this fraction of Nyquist.",
        True,
    ),
    "peak.reversal_fraction": FieldInfo(
        "Reversal fraction",
        "1",
        "0 < value < 1",
        "Set the reversal threshold as a fraction of the detector range.",
    ),
    "peak.minimum_reversal": FieldInfo(
        "Minimum reversal",
        "detector signal",
        ">= 0",
        "Set a floor for the reversal threshold.",
    ),
    "peak.span_level": FieldInfo(
        "Span level",
        "1",
        "0 < value < 1",
        "Measure the peak span at this fraction of its amplitude.",
    ),
    "plateau.threshold_method": FieldInfo(
        "Plateau thresholds",
        "1",
        "relative_range | absolute",
        "Set levels as fractions of range or in detector signal units.",
    ),
    "plateau.up_threshold": FieldInfo(
        "Up threshold",
        "fraction or detector signal",
        ">= down_threshold",
        "Enter the high state on an upward crossing.",
    ),
    "plateau.down_threshold": FieldInfo(
        "Down threshold",
        "fraction or detector signal",
        "<= up_threshold",
        "Enter the low state on a downward crossing.",
    ),
}

for _section in (
    "sampling",
    "support",
    "spectrum",
    "agreement",
    "baseline",
    "detector_input",
    "peak",
    "plateau",
):
    SETTING_FIELDS[f"{_section}.note"] = FieldInfo(
        "Settings note", "text", "text", "Record why this section uses these values."
    )
