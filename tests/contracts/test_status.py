"""Statuses come from the method contract, and public text uses the glossary."""

import json
import re

from oscarkit import SETTING_FIELDS, Status, column_catalog
from oscarkit.settings import FrequencyBand, ReadoutSettings, SpectrumSettings

# Other names from the glossary's last column that public text must not use.
# "Transition" names a crossing there; the baseline filter's transition
# frequency is a different sense.
EARLIER_NAMES = (
    "active",
    "cadence",
    "censored edge",
    "corrected trace",
    "dominant",
    "duty cycle",
    "footprint",
    "height",
    "minimum amplitude",
    "partial result",
    "period support",
    "plateau fraction",
    "processing bridge",
    "recipe",
    "regularity",
    "run folder",
    "silent",
    "snapshot",
    "stretch",
    "transition",
    "trend",
)


def test_status_codes_and_descriptions() -> None:
    expected = {
        "ok",
        "no_samples",
        "too_few_samples",
        "missing_input",
        "all_excluded",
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


def test_public_names_and_texts_use_the_glossary_terms() -> None:
    band = FrequencyBand(name="slow", low_hz=0.01, high_hz=0.1)
    settings = ReadoutSettings(spectrum=SpectrumSettings(bands=(band,)))
    texts = [
        (column.name, text)
        for columns in column_catalog(
            [settings], ("animal",), project=True, spectra=True
        ).values()
        for column in columns
        for text in (column.name, column.group, column.definition, column.availability)
    ]
    texts += [
        (key, text)
        for key, info in SETTING_FIELDS.items()
        if key != "baseline.fit.transition_hz"
        for text in (key, info.label, info.help, info.domain)
    ]
    texts += [(status.value, status.description) for status in Status]
    for word in EARLIER_NAMES:
        joined = re.escape(word).replace(r"\ ", "[ _.-]")
        pattern = re.compile(rf"(?<![a-z]){joined}(s|es|ed)?(?![a-z])", re.I)
        assert not [where for where, text in texts if pattern.search(text)], word
