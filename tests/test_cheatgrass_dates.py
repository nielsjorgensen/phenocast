"""The cheatgrass drying date: day straw photos become the majority."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "examples"))
pytest.importorskip("yaml")
cd = pytest.importorskip("cheatgrass_dates")


def test_drying_day_finds_the_crossing():
    doy = np.arange(120, 220)
    straw = doy >= 170
    assert cd.drying_day(doy, straw) == pytest.approx(169.5, abs=1)


def test_drying_day_rejects_greening():
    doy = np.arange(120, 220)
    assert cd.drying_day(doy, doy < 170) is None


def test_hand_labels_are_the_four_stages():
    import pandas as pd

    d = pd.read_csv(Path(__file__).parents[1] / "examples" / "data" / "cheatgrass_hand_labels.csv")
    assert set(d.stage) <= {"G", "P", "S", "X"} and d.id.is_unique and len(d) == 299
