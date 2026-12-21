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


def test_page_renders_from_the_committed_summary():
    import json

    import county_page
    import cheatgrass_page as cp

    places = json.loads(cp.SUMMARY.read_text())
    page = cp.render(places)
    shown = [p for p in places if p["years"] >= cp.MIN_YEARS]
    assert "@@" not in page and "Draft" not in page and "/Users/" not in page
    assert page.count('class="d b') == len(shown) == page.count('class="reach"')
    assert set(cp.NAMES) >= {p["site"] for p in places} and county_page.CHEATGRASS == cp.FILE
