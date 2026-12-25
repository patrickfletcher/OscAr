"""Explain the support for a selected observation in any feature view."""

from oscarkit.results import Agreement, Status

from .availability import sample_details
from .cohort import condition_label
from .feature_pairs import Axes
from .feature_sets import CROSSINGS, SAMPLES, SPECTRUM, Feature, Heading
from .feature_table import explanation
from .results_model import Measurement, Reference, ResultRow


def _status(value: Status) -> str:
    if value == Status.NOT_REQUESTED:
        return "Not requested"
    return "OK" if value == Status.OK else value.description


def _number(value: float | None) -> str:
    return "—" if value is None else f"{value:.6g}"


def _match(a: Agreement) -> str:
    if a.agrees is None:
        return _status(a.status)
    match = f"H{a.matched_harmonic}" if a.agrees else "No match"
    return f"{match} ({_number(a.smallest_error_cells)} cells)"


def _smoothing(ref: Reference) -> str:
    if ref.cutoff_hz is None:
        if ref.guide_status != Status.NOT_REQUESTED:
            return " · No spectral guide. No smoothing applied."
        return ""
    if ref.filter_status != Status.OK:
        return f" · Filter unavailable · {_status(ref.filter_status)}"
    mode = "Spectrum-guided" if ref.guided else "Fixed"
    return f" · {mode} cutoff {ref.cutoff_hz:.6g} Hz"


def _spectrum(ref: Reference) -> str:
    peak = ref.peak
    coverage = f"{ref.coverage:.0%}" if ref.coverage is not None else "—"
    edge = " · Near edge" if peak.near_edge else ""
    tested = ref.peak_agreement.errors or ref.plateau_agreement.errors
    harmonics = ", ".join(f"H{h.harmonic}" for h in tested)
    comparison = (
        f"Tested {harmonics} within {ref.tolerance:g} cells"
        f" · Cells use the {_number(ref.native_duration_s)} s native span"
        if tested
        else "No harmonic comparison available."
    )
    return (
        f"Reference segment · {_number(ref.duration_s)} s grid · {coverage} of window"
        f" · Grid resolution {_number(ref.resolution_hz)} Hz · Detrend {ref.detrend}\n"
        f"Adaptive peak · {_number(peak.spectral_period_s)} s{edge}"
        f" · Search {_number(peak.low_hz)} to {_number(peak.high_hz)} Hz"
        f" · {_status(peak.status)}\n"
        f"Reference segment only · Peak · {_match(ref.peak_agreement)}    "
        f"Plateau · {_match(ref.plateau_agreement)}{_smoothing(ref)}\n"
        f"{comparison}\n"
        f"{ref.native} native · {ref.grid} grid samples · Step {ref.step_s:.6g} s"
        f" · {_number(ref.inserted)} inserted · {_number(ref.adjusted)} adjusted"
    )


def _support(m: Measurement, feature: Feature) -> str:
    selected = f"{m.selected} of {m.usable} usable samples selected"
    if feature in SPECTRUM:
        return _spectrum(m.reference)
    if feature in SAMPLES:
        segments = "segment" if m.segments == 1 else "segments"
        text = (
            sample_details(m.samples, m.raw_unit, m.unit)
            + f"\n{m.samples.n_observed} observed · {m.segments} {segments} · "
            f"{selected} for timing    "
            f"Baseline fit · {_status(m.samples.baseline_status)}"
        )
        if m.baseline != m.samples.corrected_status:
            text += f"    Processing · {_status(m.baseline)}"
        return text
    if feature in CROSSINGS:
        interval = m.peak if feature is Feature.PEAK_INTERVAL else m.plateau
        return (
            f"{feature.label} · Complete cycles · {_number(interval.cycles)}"
            f"    Intervals · {_number(interval.intervals)}"
            f"    Longest run · {_number(interval.longest)}\n"
            f"{selected} · {m.excluded} excluded · {_number(m.observed_s)} s observed"
            f"\nBaseline · {_status(m.baseline)}"
            f"    Reference spectrum · {_status(m.spectrum)}"
        )
    if feature in (Feature.OCCUPANCY, Feature.FRACTION):
        states = m.states
        return (
            f"Time high / known time · {_number(states.high_state_occupancy)}"
            f"    Known {_number(states.known_duration_s)} s"
            f" · Unknown {_number(states.unknown_duration_s)} s\n"
            f"Occupancy bounds · {_number(states.high_state_occupancy_lower)}"
            f" to {_number(states.high_state_occupancy_upper)} · {selected}\n"
            f"Complete plateau cycles · {_number(m.plateau.cycles)}"
            f"    Mean up-to-down fraction · {_number(m.fraction)}"
        )
    return (
        f"Complete peak cycles · {_number(m.peak.cycles)}"
        f"    Rejected · {_number(m.peak.rejected)}"
        f"    Analyzed · {_number(m.peak.analyzed_s)} s\n"
        f"Mean amplitude · {_number(m.amplitude)} {m.unit}"
        f"    Mean trough to trough · {_number(m.trough.mean_s)} s\n"
        f"{selected} · {m.excluded} excluded"
    )


def _identity(row: ResultRow, field: str | None) -> str:
    key = row.key
    target = f"{key.recording_id} · {key.window_id} · ROI {key.roi_id}"
    if row.parent is not None:
        target += f" · Parent {row.parent}"
    if field:
        target += f" · {field} {row.unit(field) or '—'}"
    return f"{target} · {key.readout}"


def _reading(row: ResultRow, heading: Heading) -> str:
    feature = heading.feature
    text = f"{feature.label} · {explanation(row, feature)}"
    if (value := row.value(feature)) is not None:
        text += f" · {value:.6g}" + (f" {heading.unit}" if heading.unit != "1" else "")
    return text


def details(row: ResultRow, heading: Heading, field: str | None) -> str:
    """Identify the exact value even when a plot hides the table."""
    text = f"{_identity(row, field)} · {_reading(row, heading)}"
    if row.measurement:
        text += "\n" + _support(row.measurement, heading.feature)
    return text


def pair_details(
    row: ResultRow, axes: Axes, definitions: dict[Feature, Heading], field: str | None
) -> str:
    """Explain both coordinates, including the reason for a missing one."""
    target = f"{_identity(row, field)} · {condition_label(row.condition)}"
    if row.measurement is None:
        return f"{target}\n{explanation(row, axes.x)}"
    ref = row.measurement.reference
    lines = [target]
    for axis, feature in (("X", axes.x), ("Y", axes.y)):
        reading = _reading(row, definitions[feature])
        if feature == Feature.PERIOD and ref.peak.near_edge:
            reading += " · Near edge"
        lines.append(f"{axis} · {reading}")
    if axes.reference and ref.agreement(axes.reference).agrees is not None:
        lines.append(
            f"Event-spectrum agreement · {_match(ref.agreement(axes.reference))}"
            f"{_smoothing(ref)}"
        )
    support = dict.fromkeys(_support(row.measurement, f) for f in (axes.x, axes.y))
    return "\n".join((*lines, *support))
