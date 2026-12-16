"""The public status vocabulary comes from the method contract's availability table."""

import json

from oscarkit import Status


def test_status_codes_and_descriptions() -> None:
    expected = {
        "ok",
        "no_samples",
        "too_few_samples",
        "missing_input",
        "all_excluded",
        "unknown_sampling_interval",
        "gap_exceeds_limit",
        "insufficient_duration",
        "band_exceeds_nyquist",
        "empty_search_range",
        "no_frequencies_in_band",
        "flat_spectrum",
        "zero_power",
        "tied_maximum",
        "below_minimum_range",
        "no_complete_cycles",
        "too_few_cycles",
        "no_crossings",
        "too_few_intervals",
        "no_state_support",
        "no_complete_states",
        "zero_denominator",
        "crosses_exclusion",
        "separate_cycle_runs",
        "filter_unsupported",
        "fit_failed",
        "numerical_limit",
        "not_applicable",
        "not_requested",
        "upstream_unavailable",
        "excluded",
        "error",
    }
    assert set(json.loads(json.dumps(list(Status)))) == expected
    for status in Status:
        assert str(status) == status.value == status.name.lower()
        assert status.description.strip()
