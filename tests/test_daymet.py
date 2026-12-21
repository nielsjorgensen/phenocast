import numpy as np
import pandas as pd
import pytest

from phenocast.sources import daymet

HEADER = """Latitude: 43.07  Longitude: -89.4
Tile: 11926
Elevation: 268 meters
How to cite: Thornton et al. 2022
"""


def response(years):
    rows = ["year,yday,tmax (deg c),tmin (deg c)"]
    for y in years:
        for d in range(1, 366):
            rows.append(f"{y},{d},{10.0 + d / 100:.2f},{0.0 + d / 100:.2f}")
    return HEADER + "\n".join(rows) + "\n"


def test_parse_maps_leap_year_days_and_drops_dec_31():
    df = daymet.parse(response([2024]))
    dates = df["date"]
    assert dates.iloc[59] == pd.Timestamp("2024-02-29")  # yday 60 in a leap year
    assert dates.iloc[-1] == pd.Timestamp("2024-12-30")  # 31 Dec dropped
    assert list(df.columns) == ["date", "tmin", "tmax"]


def test_parse_rejects_other_text():
    with pytest.raises(ValueError):
        daymet.parse("<html>error</html>")


def test_fetch_point_converts_units_and_caches(monkeypatch, tmp_path):
    calls = []
    monkeypatch.setattr(daymet, "_fetch", lambda params, timeout: calls.append(params) or response([2023, 2024]))
    ds = daymet.fetch_point(43.07, -89.40, 2023, 2024, units="F", cache_dir=tmp_path)
    daymet.fetch_point(43.07, -89.40, 2023, 2024, units="F", cache_dir=tmp_path)
    assert len(calls) == 1
    assert ds.tmin.attrs["units"] == "F"
    np.testing.assert_allclose(ds.tmin.values[0], 0.01 * 9 / 5 + 32)
    assert ds.attrs["cache_file"].endswith(".csv") and "Thornton" in ds.attrs["citation"]


def test_unreleased_year_is_an_error_not_a_silent_substitute(monkeypatch):
    # The real API answers a request for an unreleased year with the latest year.
    monkeypatch.setattr(daymet, "_fetch", lambda params, timeout: response([2025]))
    with pytest.raises(ValueError, match="no data for \\[2026\\]"):
        daymet.fetch_point(43.07, -89.40, 2026, 2026)


def test_fetch_precip_caches(monkeypatch, tmp_path):
    body = "year,yday,prcp (mm/day)\n2024,1,2.5\n2024,2,0.0\n"
    calls = []
    monkeypatch.setattr(daymet, "_fetch", lambda params, timeout: calls.append(params) or body)
    for _ in range(2):
        p = daymet.fetch_precip(43.07, -89.40, 2024, 2024, cache_dir=tmp_path)
    assert len(calls) == 1 and calls[0]["vars"] == "prcp" and p.tolist() == [2.5, 0.0]

