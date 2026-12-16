"""Check which filter settings the public constructor accepts."""

import numpy as np
import pytest

from oscarkit.settings import (
    AnalysisSettings,
    AnchoredButterworthTrend,
    PlateauSettings,
)


def test_filter_rejects_an_invalid_recipe() -> None:
    with pytest.raises(ValueError, match="Nyquist"):
        AnchoredButterworthTrend(
            transition_hz=0.5, grid_interval_s=1, max_interpolation_gap_s=1
        )
    with pytest.raises(ValueError, match="positive and finite"):
        AnchoredButterworthTrend(transition_hz=0.1, max_interpolation_gap_s=np.nan)
    with pytest.raises(ValueError, match="positive integer"):
        AnchoredButterworthTrend(transition_hz=0.1, max_interpolation_gap_s=1, order=0)


def test_plateau_threshold_domains() -> None:
    # Fractions of a range include the endpoints. Absolute levels can be negative.
    assert PlateauSettings(up_threshold=1, down_threshold=0).down_threshold == 0
    assert (
        PlateauSettings(
            threshold_method="absolute", up_threshold=-2, down_threshold=-2
        ).up_threshold
        == -2
    )
    with pytest.raises(ValueError, match="between 0 and 1"):
        PlateauSettings(down_threshold=-0.1)
    with pytest.raises(ValueError, match="at or below"):
        PlateauSettings(threshold_method="absolute", up_threshold=-2, down_threshold=-1)
    with pytest.raises(ValueError, match="finite"):
        PlateauSettings(up_threshold=np.nan)
    with pytest.raises(ValueError, match="PeakSettings for peak"):
        AnalysisSettings(peak=PlateauSettings())  # type: ignore[arg-type]
