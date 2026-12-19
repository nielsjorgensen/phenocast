import numpy as np
import pandas as pd
import pytest
import xarray as xr

from phenocast.season import (
    accumulate,
    event_dates,
    first_crossing,
    season_labels,
    season_start,
)


def test_calendar_year_seasons():
    times = pd.to_datetime(["2025-12-31", "2026-01-01", "2026-06-15"])
    assert list(season_labels(times)) == [2025, 2026, 2026]
    assert season_start(2026) == pd.Timestamp("2026-01-01")


def test_seasons_crossing_new_year_are_labelled_by_end_year():
    times = pd.to_datetime(["2025-12-09", "2025-12-10", "2026-03-01", "2026-12-10"])
    assert list(season_labels(times, "12-10")) == [2025, 2026, 2026, 2027]
    assert season_start(2026, "12-10") == pd.Timestamp("2025-12-10")


def test_spring_start_seasons_are_labelled_by_start_year():
    times = pd.to_datetime(["2025-02-28", "2025-03-01", "2026-02-28"])
    assert list(season_labels(times, "03-01")) == [2024, 2025, 2025]
    assert season_start(2025, "03-01") == pd.Timestamp("2025-03-01")


def test_bad_start_rejected():
    with pytest.raises(ValueError):
        season_labels(pd.to_datetime(["2026-01-01"]), "13-40")


def test_accumulate_series_restarts_each_season():
    idx = pd.date_range("2025-12-30", periods=4)  # 30, 31 Dec, 1, 2 Jan
    cum = accumulate(pd.Series([1.0, 2.0, 3.0, 4.0], index=idx))
    assert list(cum) == [1.0, 3.0, 3.0, 7.0]


def test_accumulate_missing_day_poisons_rest_of_season_only():
    idx = pd.date_range("2025-12-30", periods=4)
    cum = accumulate(pd.Series([1.0, np.nan, 3.0, 4.0], index=idx))
    assert cum.iloc[0] == 1.0 and np.isnan(cum.iloc[1])
    assert list(cum.iloc[2:]) == [3.0, 7.0]


def test_first_crossing_series():
    idx = pd.date_range("2026-01-01", periods=5)
    cum = pd.Series([0.0, 5.0, 10.0, 15.0, 20.0], index=idx)
    assert first_crossing(cum, 10.0) == pd.Timestamp("2026-01-03")
    assert first_crossing(cum, 99.0) is pd.NaT


def test_grid_accumulate_and_crossing_match_point_logic():
    time = pd.date_range("2026-01-01", periods=10)
    rates = np.array([[1.0, 2.0], [0.0, 5.0]])  # constant daily DD per cell
    dd = xr.DataArray(
        np.broadcast_to(rates, (10, 2, 2)).copy(),
        dims=("time", "y", "x"),
        coords={"time": time},
    )
    cum = accumulate(dd)
    assert cum.dims == ("time", "y", "x")
    dates = first_crossing(cum, 6.0)
    assert dates.dims == ("y", "x")
    assert pd.Timestamp(dates.values[0, 0]) == pd.Timestamp("2026-01-06")  # 1/day
    assert pd.Timestamp(dates.values[0, 1]) == pd.Timestamp("2026-01-03")  # 2/day
    assert np.isnat(dates.values[1, 0])  # never
    assert pd.Timestamp(dates.values[1, 1]) == pd.Timestamp("2026-01-02")  # 5/day


def test_event_dates_per_season_series_and_xarray_agree():
    time = pd.date_range("2024-01-01", "2026-12-31")
    rng = np.random.default_rng(1)
    values = rng.uniform(0, 3, len(time))
    series = pd.Series(values, index=time)
    by_series = event_dates(series, 300.0)
    assert list(by_series.index) == [2024, 2025, 2026]

    da = xr.DataArray(values, dims="time", coords={"time": time})
    by_xr = event_dates(da, 300.0)
    np.testing.assert_array_equal(by_xr.values, by_series.values.astype("datetime64[ns]"))
