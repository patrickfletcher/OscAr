"""Column definitions and projections shared by result rows and exports."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from typing import Any

from oscarkit.model import ObservationKey
from oscarkit.results import ObservationResult
from oscarkit.settings import ReadoutSettings, settings_identity

type Cell = str | float | int | bool | None


@dataclass(frozen=True, slots=True)
class Column:
    """One exported field and its definition in the data dictionary."""

    name: str
    unit: str
    group: str
    definition: str
    availability: str
    path: str = ""


def common_columns(metadata: tuple[str, ...]) -> tuple[Column, ...]:
    """Build the identity, units and project labels shared by measurement tables."""
    common = [
        ("recording_id", "Recording identifier."),
        ("window_id", "Window identifier."),
        ("roi_id", "Region of interest identifier within the recording."),
        ("readout_key", "Project readout identifier."),
        ("raw_unit", "Unit of the source channel."),
        ("unit", "Unit of the corrected signal."),
        ("settings_id", "Identity of the resolved readout settings."),
    ]
    labels = (
        ("condition", "text", "Condition entered for this window."),
        ("window_start_s", "s", "Entered lower bound on the source clock."),
        ("window_end_s", "s", "Entered upper bound on the source clock."),
    )
    return (
        *[
            Column(
                k, "text", "identity", d, "Declared or supplied with the observation."
            )
            for k, d in common
        ],
        *[
            Column(k, u, "window", d, "Available for a curated window.")
            for k, u, d in labels
        ],
        *[
            Column(
                "metadata." + k,
                "text",
                "recording metadata",
                f"Project-declared recording field {k}.",
                "Empty when the recording has no value for this field.",
            )
            for k in metadata
        ],
    )


def feature_columns(settings: Iterable[ReadoutSettings]) -> tuple[Column, ...]:
    """Describe every scalar feature, including configured bands and harmonics."""
    columns: list[Column] = []

    def add(
        name: str, path: str, unit: str, group: str, definition: str, rule: str
    ) -> None:
        columns.append(Column(name, unit, group, definition, rule, path))

    def group(
        prefix: str,
        root: str,
        title: str,
        rule: str,
        rows: tuple[tuple[str, str, str], ...],
    ) -> None:
        for name, unit, definition in rows:
            add(prefix + name, root + name, unit, title, definition, rule)

    group(
        "",
        "samples.",
        "native samples",
        "Available for included observations with the stated native support.",
        (
            ("sampling_status", "status", "Availability of clock diagnostics."),
            ("raw_status", "status", "Availability of retained source signal levels."),
            ("corrected_status", "status", "Availability of corrected signal levels."),
            (
                "baseline_status",
                "status",
                "Availability of the fitted baseline summary.",
            ),
            ("n_samples", "samples", "Number of native samples inside the window."),
            ("n_missing", "samples", "Native samples with a missing source value."),
            (
                "n_excluded_finite",
                "samples",
                "Finite source samples covered by a sample exclusion.",
            ),
            ("n_observed", "samples", "Finite source samples outside exclusions."),
            (
                "missing_fraction",
                "1",
                "Fraction of native samples with a missing source value.",
            ),
            (
                "duration_s",
                "s",
                "Elapsed time from first to last native window sample.",
            ),
            ("median_step_s", "s", "Median native time step in the window."),
            ("largest_step_s", "s", "Largest native time step in the window."),
            (
                "max_step_deviation_s",
                "s",
                "Largest absolute deviation from the median step.",
            ),
            (
                "n_irregular_steps",
                "steps",
                "Steps beyond the configured tolerance from the median.",
            ),
            ("raw_start", "raw_unit", "First retained native signal value."),
            ("raw_end", "raw_unit", "Last retained native signal value."),
            ("raw_mean", "raw_unit", "Arithmetic mean of retained native values."),
            ("raw_median", "raw_unit", "Median of retained native values."),
            (
                "baseline_mean",
                "raw_unit",
                "Mean fitted baseline on its native support.",
            ),
            (
                "baseline_min",
                "raw_unit",
                "Lowest fitted baseline on its native support.",
            ),
            (
                "baseline_max",
                "raw_unit",
                "Highest fitted baseline on its native support.",
            ),
            (
                "baseline_rmse",
                "raw_unit",
                "Root mean squared fit error, weighted by component support.",
            ),
            (
                "n_fit_support",
                "samples",
                "Native samples supporting the fitted baseline.",
            ),
            (
                "spread_p99_p1",
                "unit",
                "99th minus first percentile of the corrected signal.",
            ),
            (
                "spread_p95_p5",
                "unit",
                "95th minus fifth percentile of the corrected signal.",
            ),
            ("spread_p75_p25", "unit", "Interquartile range of the corrected signal."),
            ("signal_range", "unit", "Maximum minus minimum corrected signal."),
            (
                "reference_spread_p95_p5",
                "unit",
                "95th minus fifth percentile on the reference segment.",
            ),
            (
                "reference_rms_variation",
                "unit",
                "Root mean squared deviation about the reference segment mean.",
            ),
        ),
    )
    group(
        "support_",
        "support.",
        "native support",
        "See support_status.",
        (
            ("status", "status", "Availability of native processing support."),
            (
                "n_segments",
                "segments",
                "Available native segments before policy selection.",
            ),
            ("n_usable", "samples", "Usable samples before segment selection."),
            ("n_selected", "samples", "Samples selected by the support policy."),
            ("n_excluded", "samples", "Samples marked by the native exclusion mask."),
            ("reference_segment", "index", "Index of the selected reference segment."),
            ("observed_duration_s", "s", "Observed time within selected native runs."),
        ),
    )
    add(
        "status",
        "support.status",
        "status",
        "observation",
        "Whether the observation was measured: ok, excluded, error, or why its "
        "native samples could not be analyzed. Each group's status says whether "
        "its own values are available.",
        "Always recorded.",
    )
    add(
        "n_unfitted",
        "baseline.n_unfitted",
        "samples",
        "baseline",
        "Retained samples without a fitted baseline.",
        "See baseline_status.",
    )
    add(
        "n_zero_denominator",
        "baseline.n_zero_denominator",
        "samples",
        "baseline",
        "Fractional corrections with a near-zero baseline divisor.",
        "See baseline_status.",
    )
    group(
        "spectrum_",
        "spectrum.",
        "reference spectrum",
        "See spectrum_status.",
        (
            ("status", "status", "Availability of the reference Hann periodogram."),
            ("segment", "index", "Segment used for the reference spectrum."),
            ("detrend", "text", "Detrending applied before computing the periodogram."),
            (
                "sampling_interval_s",
                "s",
                "Sampling interval of the regular spectral grid.",
            ),
            ("n_native", "samples", "Native samples used on the reference segment."),
            ("n_grid", "samples", "Samples on the completed regular grid."),
            ("n_filled", "samples", "Grid samples filled by interpolation."),
            ("n_inserted", "samples", "Grid points inserted between source samples."),
            (
                "n_timestamp_adjusted",
                "samples",
                "Grid samples adjusted for timestamp differences.",
            ),
            (
                "unused_tail_s",
                "s",
                "Time from the final grid point to the segment endpoint.",
            ),
            ("support_duration_s", "s", "Duration supporting spectral integration."),
            ("native_duration_s", "s", "Span between native reference endpoints."),
            (
                "window_coverage",
                "1",
                "Fraction of the window duration analyzed spectrally.",
            ),
            (
                "unanalyzed_duration_s",
                "s",
                "Window duration outside the reference spectral support.",
            ),
            (
                "denominator_low_hz",
                "Hz",
                "Lower integration edge for relative primary power.",
            ),
            (
                "denominator_high_hz",
                "Hz",
                "Upper integration edge for relative primary power.",
            ),
            ("nfft", "samples", "Transform length including zero padding."),
            (
                "resolution_hz",
                "Hz",
                "Reciprocal of the reference spectrum's regular-grid duration.",
            ),
            ("total_power", "unit^2", "Integrated reference spectral power."),
            (
                "relative_primary_power",
                "1",
                "Primary power divided by power within the denominator edges.",
            ),
            (
                "relative_primary_status",
                "status",
                "Availability of relative primary band power.",
            ),
        ),
    )
    peak_fields = (
        ("status", "status", "Availability of the unique spectral peak."),
        ("low_hz", "Hz", "Lower peak search edge."),
        ("high_hz", "Hz", "Upper peak search edge."),
        ("frequency_hz", "Hz", "Frequency of the unique maximum density."),
        ("spectral_period_s", "s", "Reciprocal of the spectral peak frequency."),
        ("density", "unit^2/Hz", "Density at the peak frequency."),
        ("power", "unit^2", "Integrated power within the search bounds."),
        (
            "near_edge",
            "1",
            "Peak lies within the configured resolution tolerance of a search edge.",
        ),
    )
    group(
        "adaptive_",
        "spectrum.adaptive.",
        "adaptive peak",
        "See adaptive_status.",
        peak_fields,
    )
    settings = tuple(settings)
    for band in sorted({b.name for r in settings for b in r.spectrum.bands}):
        prefix = "band." + band + "."
        root = "band:" + band + "."
        group(
            prefix,
            root,
            "fixed band",
            f"Requires configured band {band}. See {prefix}status.",
            (
                ("low_hz", "Hz", "Lower integration edge."),
                ("high_hz", "Hz", "Upper integration edge."),
                ("status", "status", "Availability of band integration."),
                ("power", "unit^2", "Integrated fixed-band power."),
                (
                    "cycles_at_lower_edge",
                    "cycles",
                    "Supported cycles at the lower edge.",
                ),
                (
                    "samples_per_cycle_at_upper_edge",
                    "samples",
                    "Samples per cycle at the upper edge.",
                ),
                (
                    "support_tier",
                    "text",
                    "Duration qualification at the lower band edge.",
                ),
            ),
        )
        group(
            prefix + "peak.",
            root + "peak.",
            "fixed-band peak",
            f"See {prefix}peak.status.",
            peak_fields,
        )
    for detector in ("peak", "plateau"):
        pre = detector + "_"
        root = detector + "."
        rule = "See " + pre + "status."
        group(
            pre,
            root,
            detector,
            rule,
            (
                ("status", "status", "Detector availability on selected segments."),
                ("reference_segment", "index", "Detector reference segment index."),
                ("n_events", "events", "Detected extrema or crossings."),
                ("n_cycles", "cycles", "Complete accepted cycles."),
                (
                    "n_unanalyzed_segments",
                    "segments",
                    "Selected segments the detector could not analyze.",
                ),
                (
                    "analyzed_duration_s",
                    "s",
                    "Total analyzed time on retained native runs.",
                ),
                (
                    "amplitude_mean",
                    "unit",
                    "Mean amplitude of complete accepted cycles.",
                ),
                (
                    "up_to_down_fraction_mean",
                    "1",
                    "Mean cycle fraction between up and down crossings.",
                ),
                ("cycle_status", "status", "Availability of accepted cycle measures."),
                (
                    "span_status",
                    "status",
                    "Availability of the measured up-to-down span.",
                ),
            ),
        )
        group(
            pre,
            root + "summary.",
            detector,
            rule,
            (
                ("amplitude_median", "unit", "Median amplitude of complete cycles."),
                (
                    "max_slope_mean",
                    "unit/s",
                    "Mean of the maximum native slopes of accepted cycles.",
                ),
                (
                    "min_slope_mean",
                    "unit/s",
                    "Mean of the minimum native slopes of accepted cycles.",
                ),
                (
                    "n_analyzed_segments",
                    "segments",
                    "Selected segments analyzed by the detector.",
                ),
                (
                    "n_rejected_cycles",
                    "cycles",
                    "Cycles rejected because they cross an exclusion.",
                ),
                *(
                    (
                        ("n_maximum", "events", "Detected maxima."),
                        ("n_minimum", "events", "Detected minima."),
                    )
                    if detector == "peak"
                    else (
                        ("n_up", "events", "Detected upward crossings."),
                        ("n_down", "events", "Detected downward crossings."),
                    )
                ),
                ("n_up_to_down", "cycles", "Cycles with an up-to-down duration."),
                (
                    "up_to_down_mean_s",
                    "s",
                    "Mean duration from an up crossing to its down crossing.",
                ),
                ("n_down_to_up", "cycles", "Cycles with a down-to-up duration."),
                (
                    "down_to_up_mean_s",
                    "s",
                    "Mean time from a down crossing to the next up crossing.",
                ),
                (
                    "down_to_up_status",
                    "status",
                    "Availability of down-to-up durations.",
                ),
            ),
        )
        if detector == "plateau":
            group(
                pre,
                root + "summary.",
                detector,
                rule,
                (
                    (
                        "up_to_down_fraction_weighted",
                        "1",
                        "Total up-to-down time divided by total accepted cycle time.",
                    ),
                ),
            )
        else:
            group(
                pre,
                root + "summary.",
                detector,
                rule,
                (
                    (
                        "outside_span_mean_s",
                        "s",
                        "Mean complete-cycle duration outside the measured peak span.",
                    ),
                ),
            )
        landmarks = [
            ("up_to_up", "timing.up_to_up", "up crossings in adjacent complete cycles"),
            (
                "down_to_down",
                "timing.down_to_down",
                "down crossings in adjacent complete cycles",
            ),
        ]
        landmarks.append(
            (
                "trough_to_trough",
                "summary.trough_to_trough",
                "bounding troughs of a peak cycle",
            )
            if detector == "peak"
            else (
                "cycle_up_to_up",
                "summary.cycle_up_to_up",
                "bounding up crossings of a complete plateau cycle",
            )
        )
        for name, path, definition in landmarks:
            for stat, tag, unit, meaning in (
                ("n", "n", "intervals", "Number of intervals"),
                ("mean_s", "mean_s", "s", "Mean time"),
                ("sd_s", "sd_s", "s", "Sample standard deviation of time"),
                ("cv", "cv", "1", "Coefficient of variation of time"),
                ("status", "status", "status", "Availability of the mean time"),
                (
                    "spread_status",
                    "spread_status",
                    "status",
                    "Availability of the sample spread",
                ),
            ):
                col = pre + ("n_" + name if tag == "n" else name + "_" + tag)
                add(
                    col,
                    root + path + "." + stat,
                    unit,
                    "landmark timing",
                    meaning + " between " + definition + ".",
                    "One measured interval supplies a mean. Two supply sample spread.",
                )
        group(
            pre + "timing_",
            root + "timing.",
            "crossing timing",
            "See the timing and spread statuses.",
            (
                ("status", "status", "Availability of selected crossing timing."),
                (
                    "spread_status",
                    "status",
                    "Availability of selected crossing spread.",
                ),
                ("crossing", "text", "Selected direction of the steeper crossings."),
                (
                    "n_intervals",
                    "intervals",
                    "Number of measured selected crossing intervals.",
                ),
                (
                    "longest_run",
                    "intervals",
                    "Longest run of adjacent measured intervals.",
                ),
                ("median_up_slope", "unit/s", "Median upward crossing slope."),
                (
                    "median_down_slope",
                    "unit/s",
                    "Median downward crossing slope magnitude.",
                ),
                (
                    "n_slope_cycles",
                    "cycles",
                    "Cycles contributing slopes to the direction choice.",
                ),
                (
                    "enough_adjacent_intervals",
                    "1",
                    "The longest run of adjacent intervals reaches the minimum. "
                    "It counts intervals and does not test for oscillation.",
                ),
                (
                    "frequency_in_search",
                    "1",
                    "Crossing frequency falls within the adaptive search range.",
                ),
            ),
        )
        for prop, unit, meaning in (
            ("crossing_to_crossing_mean_s", "s", "Mean selected crossing interval."),
            (
                "crossing_to_crossing_sd_s",
                "s",
                "Sample standard deviation of selected crossing intervals.",
            ),
            (
                "crossing_to_crossing_cv",
                "1",
                "Coefficient of variation of selected crossing intervals.",
            ),
            (
                "frequency_hz",
                "Hz",
                "Reciprocal of the selected mean crossing interval.",
            ),
        ):
            add(
                pre + prop,
                root + "timing." + prop,
                unit,
                "crossing timing",
                meaning,
                "See the timing and spread statuses.",
            )
        group(
            pre + "agreement_",
            detector + "_agreement.",
            "event-spectrum agreement",
            "See the agreement status.",
            (
                (
                    "status",
                    "status",
                    "Availability of comparison on the reference segment.",
                ),
                (
                    "reference_crossing_to_crossing_mean_s",
                    "s",
                    "Selected mean crossing interval on the reference segment.",
                ),
                (
                    "fundamental_difference_cells",
                    "resolution cells",
                    "Distance from the detector fundamental to the adaptive peak.",
                ),
                (
                    "smallest_error_cells",
                    "resolution cells",
                    "Smallest distance across the tested harmonics.",
                ),
                ("matched_harmonic", "1", "Closest tested harmonic within tolerance."),
                (
                    "agrees",
                    "1",
                    "A tested harmonic fell within the configured tolerance.",
                ),
            ),
        )
        for h in sorted({h for r in settings for h in r.agreement.harmonics}):
            add(
                pre + f"harmonic_{h}_error_cells",
                f"harmonic:{detector}:{h}",
                "resolution cells",
                "event-spectrum agreement",
                f"Distance from detector harmonic {h} to the adaptive peak.",
                "Requires both reference frequencies.",
            )
    group(
        "plateau_",
        "plateau.summary.states.",
        "plateau state",
        "See the occupancy, bounds or width status.",
        (
            (
                "occupancy_status",
                "status",
                "Availability of observed high-state occupancy.",
            ),
            ("bounds_status", "status", "Availability of occupancy bounds."),
            ("high_width_status", "status", "Availability of complete high widths."),
            ("low_width_status", "status", "Availability of complete low widths."),
            (
                "high_state_occupancy",
                "1",
                "Time in the high state divided by time in known states.",
            ),
            (
                "high_state_occupancy_lower",
                "1",
                "High-state occupancy if all unknown analyzed time was low.",
            ),
            (
                "high_state_occupancy_upper",
                "1",
                "High-state occupancy if all unknown analyzed time was high.",
            ),
            ("known_duration_s", "s", "Analyzed time in known high or low states."),
            ("unknown_duration_s", "s", "Analyzed time in unknown states."),
            ("n_complete_high", "intervals", "Uncensored high intervals."),
            ("n_complete_low", "intervals", "Uncensored low intervals."),
            ("high_width_mean_s", "s", "Mean width of uncensored high intervals."),
            ("low_width_mean_s", "s", "Mean width of uncensored low intervals."),
        ),
    )
    add(
        "detector_difference_cells",
        "detector_difference_cells",
        "resolution cells",
        "detector comparison",
        "Difference between pooled detector frequencies in reference resolution cells.",
        "Requires both frequencies and a reference duration.",
    )
    add(
        "exclusion_reason",
        "",
        "text",
        "curation",
        "Reason or reasons for excluding this observation.",
        "Empty for included observations.",
    )
    add(
        "diagnostic",
        "",
        "text",
        "calculation",
        "Exception type and message for a failed observation.",
        "Available when the observation status is error.",
    )
    return tuple(columns)


def identity_cells(
    key: ObservationKey, settings: ReadoutSettings, raw_unit: str
) -> dict[str, Cell]:
    """Return the identity, units and settings identity that every table repeats."""
    return {
        "recording_id": key.recording_id,
        "window_id": key.window_id,
        "roi_id": key.roi_id,
        "readout_key": key.readout,
        "raw_unit": raw_unit,
        "unit": "1" if settings.baseline.correction == "fractional" else raw_unit,
        "settings_id": settings_identity(settings),
        "condition": None,
        "window_start_s": None,
        "window_end_s": None,
    }


def features(result: ObservationResult) -> dict[str, Cell]:
    """Return the standalone feature row with native scalar types and missing values."""
    obs = result.observation
    row = identity_cells(obs.key, result.settings, obs.unit)
    row.update(
        (column.name, projected(result, column.path))
        for column in feature_columns((result.settings,))
        if column.path
    )
    row["diagnostic"] = None
    row["exclusion_reason"] = None
    return row


def projected(result: ObservationResult, path: str) -> Cell:
    """Read a returned value without repeating the calculation."""
    obj: Any = result
    if not path:
        return None
    if path.startswith("harmonic:"):
        _, det, h = path.split(":")
        agreement = getattr(result, det + "_agreement")
        return next(
            (e.error_cells for e in agreement.errors if e.harmonic == int(h)), None
        )
    if path.startswith("band:"):
        name, path = path[5:].split(".", 1)
        obj = next((b for b in result.spectrum.bands if b.name == name), None)
    for part in path.split("."):
        if obj is None:
            return None
        obj = getattr(obj, part)
    return obj  # type: ignore[no-any-return]


# Long-record fields carry the same definition wherever a table uses them.
_RECORD = {
    "detector": ("text", "Detector that returned this record."),
    "record_type": ("text", "Type of native detector record."),
    "segment": ("index", "Zero-based selected segment index."),
    "cycle": ("index", "Detector cycle index within its segment."),
    "kind": ("text", "Extremum or crossing recorded by the detector."),
    "sample_index": ("index", "Zero-based index on the full native recording."),
    "source_row": ("row", "One-based source table row. Empty for array input."),
    "time_s": ("s", "Event time on the acquisition clock."),
    "value": ("unit", "Detector signal at the event."),
    "confirmed_s": (
        "s",
        "Time at which a subsequent native sample confirmed the event.",
    ),
    "censored": ("1", "True when the extremum lacks a confirming reversal."),
    "threshold": ("unit", "Threshold used at this event."),
    "start_s": ("s", "Start on the native recording clock."),
    "end_s": ("s", "End on the native recording clock."),
    "peak_s": ("s", "Time of the cycle maximum."),
    "peak_value": ("unit", "Signal at the cycle maximum."),
    "trough_level": ("unit", "Trough level used in the amplitude calculation."),
    "amplitude": ("unit", "Cycle peak value minus its trough level."),
    "up_s": ("s", "Time of the upward threshold crossing."),
    "down_s": ("s", "Time of the downward threshold crossing."),
    "trough_to_trough_s": ("s", "Time between the bounding troughs of a peak cycle."),
    "up_to_up_s": (
        "s",
        "Time between the two upward crossings identified by this row.",
    ),
    "down_to_down_s": (
        "s",
        "Time between the two downward crossings identified by this row.",
    ),
    "crossing_to_crossing_s": (
        "s",
        "Time between crossings in the selected direction.",
    ),
    "up_to_down_s": ("s", "Time between the upward and downward crossings of a cycle."),
    "down_to_up_s": (
        "s",
        "Time from the down crossing to the next up crossing.",
    ),
    "down_to_up_status": ("status", "Availability of the down-to-up measure."),
    "outside_span_s": ("s", "Duration of a peak cycle outside its up-to-down span."),
    "up_to_down_fraction": (
        "1",
        "Up-to-down duration divided by complete-cycle duration.",
    ),
    "max_slope": ("unit/s", "Maximum native slope in this cycle."),
    "min_slope": ("unit/s", "Minimum native slope in this cycle."),
    "status": ("status", "Availability or rejection reason for this record."),
    "state": ("text", "Plateau state during this interval."),
    "left_censored": ("1", "The start of the state lies outside measured support."),
    "right_censored": ("1", "The end of the state lies outside measured support."),
    "timing_scope": (
        "text",
        "Pooled detector timing or independently selected segment timing.",
    ),
    "timing_crossing": ("text", "Crossing direction chosen for this segment."),
    "timing_status": (
        "status",
        "Availability of this segment's selected crossing timing.",
    ),
    "enough_adjacent_intervals": (
        "1",
        "The segment's longest run of adjacent intervals reaches the minimum.",
    ),
    "crossing": ("text", "Direction of the crossings in this interval."),
    "first_cycle": ("index", "First cycle defining this interval."),
    "second_cycle": ("index", "Adjacent second cycle defining this interval."),
    "first_peak_s": ("s", "Time of the maximum in the first cycle."),
    "second_peak_s": ("s", "Time of the maximum in the second cycle."),
    "start": ("index", "Inclusive native start index of the segment."),
    "stop": ("index", "Exclusive native stop index of the segment."),
    "runs": ("index pairs", "Retained native runs as half-open index pairs in JSON."),
    "analyzed_duration_s": ("s", "Analyzed time inside observed runs."),
    "smoothing": ("text", "Smoothing applied to this segment."),
    "cutoff_hz": ("Hz", "Cutoff applied to the detector input."),
    "guide_status": ("status", "Availability of the segment's spectral guide."),
    "search_low_hz": ("Hz", "Lower edge of the segment's adaptive search."),
    "search_high_hz": ("Hz", "Upper edge of the segment's adaptive search."),
    "lower": ("unit", "Lower anchor of the detector range."),
    "upper": ("unit", "Upper anchor of the detector range."),
    "reversal_threshold": ("unit", "Peak reversal threshold resolved on this segment."),
    "up_threshold": ("unit", "Resolved upper plateau threshold."),
    "down_threshold": ("unit", "Resolved lower plateau threshold."),
    "initial_state": ("text", "Plateau state at the start of the segment."),
    "estimator": ("text", "Spectrum estimator used for this bin."),
    "estimator_role": ("text", "Role of this spectrum in the analysis."),
    "frequency_hz": ("Hz", "Frequency of this spectral bin."),
    "density": ("density_unit", "One-sided power spectral density."),
    "density_unit": ("text", "Unit of the power spectral density."),
    "included": (
        "1",
        "All inclusion scopes permit this row and no parent review is pending.",
    ),
    "parent_review": (
        "text",
        "Reason this ROI is pending a parent decision. These rows have no features.",
    ),
    "exclusion_scopes": (
        "text",
        "Applicable excluded scopes in broad-to-narrow order.",
    ),
    "exclusion_reason": ("text", "Saved reasons for excluding this observation."),
    "readout_label": ("text", "Project readout label."),
    "roi_label": ("text", "Curated ROI label."),
    "parent_id": ("text", "Parent ROI identifier. A top-level ROI has no parent."),
    "recording_notes": ("text", "Notes for the recording."),
    "window_notes": ("text", "Boundary or curation notes for the window."),
    "roi_notes": ("text", "Notes for this ROI across all windows."),
    "window_roi_notes": ("text", "Notes for this ROI in this window."),
}
_EVENTS = (
    "detector record_type segment cycle kind sample_index source_row "
    "time_s value confirmed_s censored threshold"
)
TABLE_FIELDS = {
    "events": _EVENTS,
    "points": _EVENTS,
    "cycles": (
        "detector record_type segment cycle start_s end_s peak_s "
        "peak_value trough_level amplitude up_s down_s "
        "trough_to_trough_s up_to_up_s up_to_down_s down_to_up_s "
        "down_to_up_status outside_span_s up_to_down_fraction max_slope "
        "min_slope status"
    ),
    "segments": (
        "detector record_type segment start stop start_s end_s runs "
        "status analyzed_duration_s smoothing cutoff_hz guide_status "
        "search_low_hz search_high_hz lower upper reversal_threshold "
        "up_threshold down_threshold initial_state timing_crossing "
        "timing_status enough_adjacent_intervals"
    ),
    "states": (
        "detector record_type segment state start_s end_s left_censored right_censored"
    ),
    "timing_intervals": (
        "detector timing_scope segment crossing first_cycle second_cycle "
        "first_peak_s second_peak_s start_s end_s up_to_up_s "
        "down_to_down_s crossing_to_crossing_s status"
    ),
    "spectra": "estimator estimator_role frequency_hz density density_unit",
    "inventory": (
        "included exclusion_scopes exclusion_reason readout_label "
        "roi_label parent_id parent_review recording_notes window_notes roi_notes "
        "window_roi_notes"
    ),
}
_DICTIONARY = (
    ("table", "Name of the CSV file."),
    ("name", "Column header in that file."),
    ("unit", "Unit or the row field that supplies it."),
    ("group", "Measurement or record group."),
    ("availability", "Conditions for a populated cell."),
    ("definition", "Meaning of the field."),
)


def column_catalog(
    settings: Iterable[ReadoutSettings],
    metadata: tuple[str, ...],
    *,
    project: bool,
    spectra: bool,
) -> dict[str, tuple[Column, ...]]:
    """Build table headers and dictionary entries from the same definitions."""
    base = common_columns(metadata)
    tables = {"features": (*base, *feature_columns(settings))}
    for table, spec in TABLE_FIELDS.items():
        if (table == "inventory" and not project) or (
            table == "spectra" and not spectra
        ):
            continue
        rule = {
            "inventory": "Optional labels and reasons can be empty.",
            "spectra": "Returned frequency bins of an available reference spectrum.",
            "cycles": "See cycle status and the detector's cycle definition.",
            "timing_intervals": "See interval status and crossing direction.",
            "segments": "See segment status and the applied detector settings.",
        }.get(
            table,
            "Populated when the detector returned this event or state attribute.",
        )
        tables[table] = (
            *base,
            *(
                Column(k, _RECORD[k][0], table, _RECORD[k][1], rule)
                for k in spec.split()
            ),
        )
    tables["data_dictionary"] = tuple(
        Column(k, "text", "dictionary", d, "Always recorded.") for k, d in _DICTIONARY
    )
    return tables
