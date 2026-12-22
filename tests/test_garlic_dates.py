"""Garlic mustard pod dates from labelled photos: the hand labels and the regions used to hold places out."""

import sys
from pathlib import Path

import pandas as pd
import pytest

EX = Path(__file__).parents[1] / "examples"
sys.path.insert(0, str(EX))
pytest.importorskip("yaml")
gd = pytest.importorskip("garlic_dates")


def test_hand_labels_use_the_five_stages():
    d = pd.read_csv(EX / "data" / "garlic_hand_labels.csv")
    assert set(d.stage) <= {"F", "G", "B", "R", "X"} and d.id.is_unique and len(d) == 495


def test_events_compare_flowers_with_pods():
    assert gd.EVENTS["pods"] == (("F",), ("G", "B"))
    assert gd.EVENTS["brown_pods"] == (("G",), ("B",))


@pytest.mark.parametrize("lat, lon, name", [(44.98, -93.27, "Upper Midwest"), (42.3, -83.0, "Great Lakes"),
                                            (38.0, -84.5, "Ohio Valley"), (36.0, -79.0, "Southeast"),
                                            (40.0, -75.2, "Mid-Atlantic"), (42.4, -71.1, "Northeast")])
def test_regions(lat, lon, name):
    assert gd.region(lat, lon) == name
