"""Check which filter settings the public constructor accepts."""

import numpy as np
import pytest

from oscarkit.settings import AnchoredButterworthTrend


def test_filter_rejects_an_invalid_recipe() -> None:
    with pytest.raises(ValueError, match="Nyquist"):
        AnchoredButterworthTrend(
            transition_hz=0.5, grid_interval_s=1, max_interpolation_gap_s=1
        )
    with pytest.raises(ValueError, match="positive and finite"):
        AnchoredButterworthTrend(transition_hz=0.1, max_interpolation_gap_s=np.nan)
    with pytest.raises(ValueError, match="positive integer"):
        AnchoredButterworthTrend(transition_hz=0.1, max_interpolation_gap_s=1, order=0)
