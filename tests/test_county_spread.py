"""Dates inside a county, from pixels (examples/county_spread.py)."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parents[1] / "examples"))
import county_spread as cs  # noqa: E402

COUNTY = np.array([["A"] * 6 + ["B"] * 6] * 5, dtype="U5")  # 30 pixels each
CENTRE = {"A": (0, 0), "B": (0, 6)}


def test_early_and_late_tenths_against_the_county_date():
    typical = np.full(COUNTY.shape, 120.0)
    typical[:, :6] = np.repeat([[120.0], [116.0], [124.0], [130.0], [140.0]], 6, axis=1)
    assert cs.offsets(typical, COUNTY, CENTRE, 6.0) == {"A": (-4, 20)}  # B does not vary
    assert cs.offsets(typical, COUNTY, CENTRE, 24.0) == {}  # no more than the model's own error: nothing is said


def test_counties_without_enough_dates_say_nothing():
    typical = np.tile(np.linspace(100, 150, 12), (5, 1))
    typical[4, 5] = np.nan
    assert set(cs.offsets(typical, COUNTY, CENTRE, 1.0)) == {"B"}
    few = np.where(COUNTY == "B", "", COUNTY)
    few[0, 6:12] = "B"  # six pixels only
    assert "B" not in cs.offsets(np.nan_to_num(typical, nan=150), few, CENTRE, 1.0)


def test_usual_date_needs_twenty_years_of_twenty_four():
    years = np.full((24, 1, 2), 100.0)
    years[:4, 0, 0], years[:5, 0, 1] = np.nan, np.nan
    assert cs.usual(years)[0, 0] == 100 and np.isnan(cs.usual(years)[0, 1])


def test_a_mountain_centre_keeps_its_sign():
    typical = np.full(COUNTY.shape, 100.0)
    typical[1:, :6] = np.linspace(100, 110, 24).reshape(4, 6)
    typical[0, :6] = 100
    typical[0, 0] = 140  # the centre pixel is the coolest place
    lo, hi = cs.offsets(typical, COUNTY, {"A": (0, 0)}, 5.0)["A"]
    assert lo < hi < 0


def test_areas_are_joined_and_shared_pixels_count_once(tmp_path, monkeypatch):
    import pytest
    pytest.importorskip("yaml")
    import pandas as pd
    import pixel_pilot as pp

    lon = np.array([-80.0, -80 + 1 / 24])
    for name, lat, day in (("a", [40 + 1 / 24, 40.0], 100.0), ("b", [40.0, 40 - 1 / 24], 110.0)):  # both hold the row at 40.0
        (tmp_path / name).mkdir()
        np.savez(tmp_path / name / "pilot_dates.npz", lat=np.array(lat), lon=lon, county=np.array([["X", "X"], ["X", ""]]), rose=np.full((24, 2, 2), day))
        pd.DataFrame({"key": ["rose"], "model_error": [5.0]}).to_csv(tmp_path / name / "pilot_summary.csv", index=False)
    monkeypatch.setattr(pp, "folders", lambda: {"a": tmp_path / "a", "b": tmp_path / "b"})
    P = cs.joined(whole=False)
    assert P["typical"]["rose"].tolist() == [[100, 100, 100, 110, 110]]
    assert len(set(zip(P["lat"][0], P["lon"][0]))) == P["lat"].size and (P["county"] == "X").all()
    assert cs.nearest(P, 40.0, -80.0) is not None and cs.nearest(P, 41.0, -80.0) is None
