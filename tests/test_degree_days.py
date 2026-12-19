import numpy as np
import pandas as pd
import pytest
import xarray as xr

from phenocast.degree_days import (
    METHODS,
    convert_degree_days,
    convert_temperature,
    degree_days,
)

# A fine grid over one day, for brute-force integration of each assumed profile.
T = np.linspace(0.0, 1.0, 200_001)


def profile_triangle(tmin, tmax):
    return tmin + (tmax - tmin) * (1.0 - np.abs(2.0 * T - 1.0))


def profile_sine(tmin, tmax):
    return (tmin + tmax) / 2.0 + (tmax - tmin) / 2.0 * np.sin(2.0 * np.pi * T)


def integrate(profile, base, upper):
    hi = np.inf if upper is None else upper
    return float(np.mean(np.clip(profile, base, hi) - base))


# (tmin, tmax) pairs that hit every case: all below, straddling base, between,
# straddling upper, straddling both, all above, and a flat day.
CASES = [(20, 40), (40, 60), (55, 75), (80, 100), (40, 100), (100, 110), (60, 60), (50, 50)]


@pytest.mark.parametrize("tmin,tmax", CASES)
@pytest.mark.parametrize("upper", [None, 90.0])
@pytest.mark.parametrize(
    "method,profile",
    [("single_triangle", profile_triangle), ("single_sine", profile_sine)],
)
def test_single_methods_match_numerical_integration(method, profile, tmin, tmax, upper):
    expected = integrate(profile(tmin, tmax), 50.0, upper)
    got = degree_days(tmin, tmax, base=50.0, upper=upper, method=method)
    assert got == pytest.approx(expected, abs=1e-3)


@pytest.mark.parametrize(
    "tmin,tmax,method,expected",
    [
        (50, 70, "simple", 10.0),
        (40, 50, "simple", 0.0),
        (40, 60, "single_triangle", 2.5),  # (60-50)^2 / (2*20)
        (40, 60, "single_sine", 10.0 / np.pi),  # mean on the base: W/pi
    ],
)
def test_hand_worked_values(tmin, tmax, method, expected):
    assert degree_days(tmin, tmax, base=50.0, method=method) == pytest.approx(expected)


def test_simple_upper_cutoff_caps_daily_mean():
    # mean 95, upper 90 -> capped at 90 - 50
    assert degree_days(90, 100, base=50.0, upper=90.0) == pytest.approx(40.0)


@pytest.mark.parametrize("kind", ["triangle", "sine"])
def test_double_methods_average_two_half_days(kind):
    tmin = np.array([40.0, 45.0, 52.0])
    tmax = np.array([70.0, 80.0, 75.0])
    single = f"single_{kind}"
    got = degree_days(tmin, tmax, base=50.0, upper=90.0, method=f"double_{kind}")
    tmin_next = np.array([45.0, 52.0, 52.0])  # last day reuses its own tmin
    expected = 0.5 * degree_days(tmin, tmax, base=50.0, upper=90.0, method=single) + 0.5 * (
        degree_days(tmin_next, tmax, base=50.0, upper=90.0, method=single)
    )
    np.testing.assert_allclose(got, expected)


@pytest.mark.parametrize("method", METHODS)
def test_methods_agree_when_day_never_crosses_a_threshold(method):
    # Entirely between base and upper: every method reduces to mean - base.
    # (Same tmin both days so the "double" methods' next-day tmin changes nothing.)
    got = degree_days(np.array([60.0, 60.0]), np.array([80.0, 82.0]), base=50.0, upper=95.0, method=method)
    assert got[0] == pytest.approx(20.0)


@pytest.mark.parametrize("method", METHODS)
def test_xarray_grid_matches_numpy(method):
    rng = np.random.default_rng(0)
    time = pd.date_range("2026-01-01", periods=30)
    tmin = rng.uniform(20, 70, size=(30, 3, 4))
    tmax = tmin + rng.uniform(0, 30, size=(30, 3, 4))
    dims = ("time", "y", "x")
    da_min = xr.DataArray(tmin, dims=dims, coords={"time": time}, attrs={"units": "F"})
    da_max = xr.DataArray(tmax, dims=dims, coords={"time": time})
    got = degree_days(da_min, da_max, base=50.0, upper=90.0, method=method)
    assert got.dims == dims
    assert got.attrs["units"] == "degree_days_F"
    np.testing.assert_allclose(
        got.values, degree_days(tmin, tmax, base=50.0, upper=90.0, method=method, axis=0)
    )


def test_xarray_time_not_first_axis():
    time = pd.date_range("2026-01-01", periods=3)
    tmin = xr.DataArray([[40.0, 45.0, 52.0]], dims=("site", "time"), coords={"time": time})
    tmax = xr.DataArray([[70.0, 80.0, 75.0]], dims=("site", "time"), coords={"time": time})
    got = degree_days(tmin, tmax, base=50.0, method="double_sine")
    expected = degree_days(
        np.array([40.0, 45.0, 52.0]), np.array([70.0, 80.0, 75.0]), base=50.0, method="double_sine"
    )
    np.testing.assert_allclose(got.values[0], expected)


def test_missing_values_propagate():
    got = degree_days(np.array([40.0, np.nan]), np.array([60.0, 70.0]), base=50.0, method="single_sine")
    assert np.isfinite(got[0]) and np.isnan(got[1])


def test_rejects_bad_arguments():
    with pytest.raises(ValueError):
        degree_days(40, 60, base=50.0, method="quadruple_sine")
    with pytest.raises(ValueError):
        degree_days(40, 60, base=50.0, upper=40.0)


def test_unit_conversion():
    assert convert_temperature(10.0, "C", "F") == pytest.approx(50.0)
    assert convert_temperature(54.0, "°F", "C") == pytest.approx(12.2222, abs=1e-4)
    assert convert_degree_days(100.0, "C", "F") == pytest.approx(180.0)
    # Degree-days computed in C and converted equal degree-days computed in F.
    dd_c = degree_days(5.0, 25.0, base=10.0, method="single_sine")
    dd_f = degree_days(41.0, 77.0, base=50.0, method="single_sine")
    assert convert_degree_days(dd_c, "C", "F") == pytest.approx(dd_f)
