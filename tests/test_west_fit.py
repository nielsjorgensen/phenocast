"""Early strays in western flowering records (examples/west_fit.py)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "examples"))
pytest.importorskip("yaml")
west_fit = pytest.importorskip("west_fit")


def test_isolated_winter_records_are_dropped():
    days = np.array([8, 8, 19, 162, 190, 190, 206, 206, 207, 212, 213, 227])
    assert west_fit.without_strays(days)[0] == 162


def test_a_continuous_season_is_untouched():
    days = np.array([117, 118, 127, 131, 132, 136, 137, 140, 142, 160])
    assert (west_fit.without_strays(days) == days).all()


def test_a_late_gap_does_not_cut_the_season():
    days = np.array([117, 118, 120, 121, 122, 123, 124, 180, 181, 182])
    assert west_fit.without_strays(days)[0] == 117
