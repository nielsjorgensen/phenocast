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


def _flat_weather(years, last_month=8):
    import pandas as pd

    days = pd.date_range(f"{years[0]}-01-01", f"{years[1]}-12-31")
    days = days[days.month <= last_month]
    return pd.DataFrame({"tmin_f": 45.0, "tmax_f": 55.0}, index=days)


def _place_and_model(threshold):
    from types import SimpleNamespace

    import pandas as pd

    pts = pd.DataFrame([{"state": "CO", "geoid": "08001", "name": "Adams County", "lat": 39.8, "lon": -104.9}])
    return pts, SimpleNamespace(start="04-01", base_F=40.0, threshold=threshold, loro=10.0)


def test_county_dates_count_from_the_start_date():
    pts, s = _place_and_model(95.0)  # 10 degree-days a day from 1 April: reached on 10 April
    (row,) = broad_dates.county_rows(s, pts, {"08001": _flat_weather((2001, 2024))}, "flowering_onset_broad_west")
    assert (row["stage"], row["geoid"], row["n_years"]) == ("flowering_onset_broad_west", "08001", 24)
    assert (row["doy_min"], row["doy_max"]) == (100, 101)  # leap years
    assert (row["doy_p10"], row["doy_p90"]) == (87, 113)  # the model's error, not the weather, sets the range


def test_no_county_date_where_the_threshold_is_rarely_reached():
    pts, s = _place_and_model(99999.0)
    assert broad_dates.county_rows(s, pts, {"08001": _flat_weather((2001, 2024))}) == []
    pts, s = _place_and_model(95.0)
    assert broad_dates.county_rows(s, pts, {"08001": _flat_weather((2001, 2015))}) == []  # fewer than 20 years
