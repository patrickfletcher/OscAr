"""Availability of measurements returned by OscarKit."""

from enum import StrEnum
from typing import Self

__all__ = ["Status"]


class Status(StrEnum):
    """A measurement's availability, with a stable string value for exports."""

    OK = "ok", "The measurement is available."
    NO_SAMPLES = "no_samples", "There are no usable samples."
    TOO_FEW_SAMPLES = "too_few_samples", "Too few samples support this calculation."
    MISSING_INPUT = "missing_input", "A required input is missing."
    ALL_EXCLUDED = "all_excluded", "Sample exclusions cover the whole window."
    UNKNOWN_SAMPLING_INTERVAL = (
        "unknown_sampling_interval",
        "The recording's sampling interval is unknown.",
    )
    GAP_EXCEEDS_LIMIT = "gap_exceeds_limit", "A gap exceeds the interpolation limit."
    INSUFFICIENT_DURATION = (
        "insufficient_duration",
        "The observed duration is too short.",
    )
    BAND_EXCEEDS_NYQUIST = (
        "band_exceeds_nyquist",
        "The band exceeds the sampling limit.",
    )
    EMPTY_SEARCH_RANGE = "empty_search_range", "No supported frequency range remains."
    NO_FREQUENCIES_IN_BAND = (
        "no_frequencies_in_band",
        "No frequency bin lies in the band.",
    )
    FLAT_SPECTRUM = "flat_spectrum", "Power is flat across the search range."
    ZERO_POWER = "zero_power", "Power in the search range is zero or negligible."
    TIED_MAXIMUM = "tied_maximum", "Several frequency bins share the maximum power."
    BELOW_MINIMUM_RANGE = (
        "below_minimum_range",
        "The signal range is at or below its minimum.",
    )
    NO_COMPLETE_CYCLES = "no_complete_cycles", "There are no complete cycles."
    TOO_FEW_CYCLES = (
        "too_few_cycles",
        "Too few complete cycles support this measurement.",
    )
    NO_CROSSINGS = "no_crossings", "There are no usable crossings."
    TOO_FEW_INTERVALS = (
        "too_few_intervals",
        "Too few intervals support this measurement.",
    )
    NO_STATE_SUPPORT = "no_state_support", "There is no known high or low duration."
    NO_COMPLETE_STATES = (
        "no_complete_states",
        "There are no complete states of this kind.",
    )
    ZERO_DENOMINATOR = "zero_denominator", "The divisor is zero or too close to zero."
    CROSSES_EXCLUSION = "crosses_exclusion", "The cycle crosses an excluded span."
    FILTER_UNSUPPORTED = "filter_unsupported", "The filter cannot run on these samples."
    FIT_FAILED = "fit_failed", "The baseline fit failed."
    NUMERICAL_LIMIT = "numerical_limit", "The grid or result exceeds a numerical limit."
    NOT_APPLICABLE = "not_applicable", "This measurement does not apply here."
    NOT_REQUESTED = "not_requested", "The settings did not request this measurement."
    UPSTREAM_UNAVAILABLE = (
        "upstream_unavailable",
        "An earlier calculation is unavailable.",
    )
    EXCLUDED = "excluded", "A curation decision excluded this observation."
    ERROR = "error", "The calculation raised an unexpected error."

    _description: str

    def __new__(cls, value: str, description: str) -> Self:
        """Associate the export code with its description."""
        member = str.__new__(cls, value)
        member._value_ = value
        member._description = description
        return member

    @property
    def description(self) -> str:
        """Return the meaning of this status for a reader."""
        return self._description
