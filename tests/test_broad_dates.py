"""Wide typical dates (examples/broad_dates.py)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "examples"))
pytest.importorskip("yaml")
broad_dates = pytest.importorskip("broad_dates")


def test_range_carries_the_model_error():
    lo, mid, hi = broad_dates.mixture_quantiles([150] * 20, 10.0)
    assert mid == 150
    assert (lo, hi) == (137, 163)  # 150 -/+ 1.28 x 10


def test_range_covers_about_eight_in_ten():
    rng = np.random.default_rng(1)
    years = rng.normal(150, 6, 24)
    lo, _, hi = broad_dates.mixture_quantiles(years, 10.0)
    truth = np.round(rng.choice(years, 20000) + rng.normal(0, 10, 20000))
    assert 0.77 < np.mean((truth >= lo) & (truth <= hi)) < 0.84
