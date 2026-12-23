import numpy as np
import pandas as pd
import pytest

from phenocast.validate import calendar_baseline, fit_thermal_time, observed_onsets, skill


def test_observed_onset_is_quantile_of_windowed_counts():
    idx = pd.date_range("2025-01-01", "2025-12-31")
    counts = pd.Series(0, index=idx)
    counts["2025-05-01"] = 1  # lone early record
    counts["2025-05-10":"2025-05-29"] = 5  # 100 obs
    counts["2025-09-01"] = 500  # outside the window, ignored
    out = observed_onsets(counts, q=0.05)
    assert out.loc[2025, "n_obs"] == 101
    # 5% of 101 = 5.05 -> reached on 10 May (1 + 5 = 6), not on the lone 1 May record
    assert out.loc[2025, "onset"] == pd.Timestamp("2025-05-10")


def test_seasons_with_too_few_observations_are_skipped():
    idx = pd.date_range("2024-01-01", "2025-12-31")
    counts = pd.Series(0, index=idx)
    counts["2024-06-01"] = 3
    counts["2025-06-01"] = 30
    out = observed_onsets(counts, min_obs=10)
    assert list(out.index) == [2025]


def test_calendar_baseline_is_leave_one_out_mean_day():
    # non-leap years: 1 May is day 120, 11 May day 130, 21 May day 140 (1 Jan = day 0)
    obs = pd.Series(pd.to_datetime(["2021-05-01", "2022-05-11", "2023-05-21"]), index=[2021, 2022, 2023])
    base = calendar_baseline(obs)
    assert base[2022] == pd.Timestamp("2022-05-11")  # mean(120, 140) = 130
    assert base[2021] == pd.Timestamp("2021-05-16")  # mean(130, 140) = 135


def test_skill_reports_bias_and_baseline():
    obs = pd.Series(pd.to_datetime(["2020-05-01", "2021-05-11", "2022-05-21"]), index=[2020, 2021, 2022])
    pred = obs + pd.Timedelta(days=2)
    s = skill(pred, obs)
    assert s.n == 3 and s.bias_days == 2 and s.mae_days == 2 and s.rmse_days == 2
    assert s.r == pytest.approx(1.0)
    assert s.beats_baseline  # baseline RMSE is ~11 days here


def _synthetic_site(seed, warmth):
    """Sinusoidal seasonal temperatures plus noise; `warmth` shifts the whole year."""
    rng = np.random.default_rng(seed)
    idx = pd.date_range("2018-01-01", "2025-12-31")
    doy = idx.day_of_year.to_numpy()
    year_anom = {y: rng.normal(0, 4) for y in range(2018, 2026)}
    mean = 45 + warmth - 25 * np.cos(2 * np.pi * (doy - 15) / 365) + np.array([year_anom[y] for y in idx.year])
    mean = mean + rng.normal(0, 3, len(idx))
    return pd.Series(mean - 8, index=idx), pd.Series(mean + 8, index=idx)


def test_fit_recovers_known_base_and_threshold():
    weather = {"a": _synthetic_site(1, 0.0), "b": _synthetic_site(2, 5.0)}
    true_base, true_threshold = 41.0, 600.0
    from phenocast import accumulate, degree_days, first_crossing

    rows = []
    for site, (tmin, tmax) in weather.items():
        dd = pd.Series(degree_days(tmin.to_numpy(), tmax.to_numpy(), base=true_base), index=tmin.index)
        cum = accumulate(dd)
        for year in range(2018, 2026):
            onset = first_crossing(cum[str(year)], true_threshold)
            rows.append({"site": site, "season": year, "onset": onset})
    observed = pd.DataFrame(rows)

    fit = fit_thermal_time(weather, observed, bases=range(32, 51, 3))
    assert true_base in fit.plausible_bases()
    if fit.base == true_base:
        assert fit.threshold == pytest.approx(true_threshold, rel=0.02)
    assert fit.loo_rmse_days < 1.5
    assert fit.skill.beats_baseline
    assert set(fit.scan.columns) >= {"base", "threshold", "rmse_days", "loo_rmse_days"}


def test_fit_needs_enough_observations():
    weather = {"a": _synthetic_site(1, 0.0)}
    observed = pd.DataFrame({"site": ["a"], "season": [2020], "onset": [pd.Timestamp("2020-05-01")]})
    with pytest.raises(ValueError):
        fit_thermal_time(weather, observed, bases=[40])


def test_skill_with_a_single_case_does_not_crash():
    obs = pd.Series(pd.to_datetime(["2021-05-01"]), index=[2021])
    s = skill(obs + pd.Timedelta(days=3), obs)
    assert s.n == 1 and s.bias_days == 3 and np.isnan(s.baseline_rmse_days)


def test_leave_one_year_out_excludes_same_year_cases():
    # Two sites in each of three years; the same-year site is the best predictor,
    # so holding out whole years must make the baseline worse, not better.
    obs = pd.Series(pd.to_datetime(["2021-05-01", "2021-05-02", "2022-05-20", "2022-05-21",
                                    "2023-05-10", "2023-05-11"]))
    years = obs.dt.year
    case = calendar_baseline(obs)
    by_year = calendar_baseline(obs, groups=years.to_numpy())
    err_case = (case - obs).dt.days.abs().mean()
    err_year = (by_year - obs).dt.days.abs().mean()
    assert err_year > err_case


def test_fit_with_year_holdout_runs_and_is_not_better():
    weather = {"a": _synthetic_site(1, 0.0), "b": _synthetic_site(2, 5.0)}
    from phenocast import accumulate, degree_days, first_crossing
    rows = []
    for site, (tmin, tmax) in weather.items():
        cum = accumulate(pd.Series(degree_days(tmin.to_numpy(), tmax.to_numpy(), base=41.0), index=tmin.index))
        for year in range(2018, 2026):
            rows.append({"site": site, "season": year, "onset": first_crossing(cum[str(year)], 600.0)})
    observed = pd.DataFrame(rows)
    by_case = fit_thermal_time(weather, observed, bases=[41])
    by_year = fit_thermal_time(weather, observed, bases=[41], holdout="season")
    assert by_year.loo_rmse_days >= by_case.loo_rmse_days - 1e-9


def test_fit_accepts_onsets_with_a_time_of_day():
    weather = {"a": _synthetic_site(1, 0.0)}
    observed = pd.DataFrame({"site": ["a"] * 4, "season": [2019, 2020, 2021, 2022],
                             "onset": pd.to_datetime(["2019-05-01 12:00", "2020-05-03 00:00", "2021-05-02 00:00", "2022-05-04 00:00"])})
    fit = fit_thermal_time(weather, observed, bases=[41])
    assert fit.table["onset"].iloc[0] == pd.Timestamp("2019-05-01")


def test_fit_names_sites_without_weather():
    observed = pd.DataFrame({"site": ["a", "b", "b"], "season": [2019, 2020, 2021],
                             "onset": pd.to_datetime(["2019-05-01", "2020-05-03", "2021-05-02"])})
    with pytest.raises(ValueError, match="no weather for sites"):
        fit_thermal_time({"a": _synthetic_site(1, 0.0)}, observed, bases=[41])


def _june_years(*years, n=11):
    """n photos a day apart from 1 June in each of these years: other seasons to compare against."""
    return [d for y in years for d in pd.date_range(f"{y}-06-01", periods=n)]


def _onsets(days, **kw):
    return observed_onsets(pd.Series(1, index=pd.DatetimeIndex(sorted(days))), q=0.05, window_end="09-30", **kw)


def test_observed_onsets_drops_early_strays():
    days = [pd.Timestamp("2024-02-17")] + list(pd.date_range("2024-06-01", periods=11)) + _june_years(2022, 2023)
    assert _onsets(days).loc[2024, "onset"] == pd.Timestamp("2024-02-17")
    out = _onsets(days, max_gap_days=21)
    assert out.loc[2024, "onset"] == pd.Timestamp("2024-06-01") and out.loc[2024, "n_obs"] == 11


def test_observed_onsets_stray_needs_two_other_seasons():
    days = [pd.Timestamp("2024-02-17")] + list(pd.date_range("2024-06-01", periods=11)) + _june_years(2023)
    assert _onsets(days, max_gap_days=21).loc[2024, "onset"] == pd.Timestamp("2024-02-17")


def test_observed_onsets_keeps_an_early_start_seen_in_other_years():
    # a gap after the first photo, but other years start just as early: not a stray
    early = [d for y in (2022, 2023) for d in pd.date_range(f"{y}-02-20", periods=11, freq="10D")]
    days = [pd.Timestamp("2024-02-17")] + list(pd.date_range("2024-06-01", periods=11)) + early
    assert _onsets(days, max_gap_days=21).loc[2024, "onset"] == pd.Timestamp("2024-02-17")


def test_observed_onsets_keeps_a_steady_start():
    days = list(pd.date_range("2024-05-01", periods=30, freq="3D")) + _june_years(2022, 2023)
    assert _onsets(days).equals(_onsets(days, max_gap_days=21))


def test_observed_onsets_drops_two_strays():
    days = [pd.Timestamp("2024-02-10"), pd.Timestamp("2024-03-15")] + list(pd.date_range("2024-06-01", periods=15)) + _june_years(2022, 2023)
    out = _onsets(days, max_gap_days=21)
    assert out.loc[2024, "onset"] == pd.Timestamp("2024-06-01") and out.loc[2024, "n_obs"] == 15


def test_observed_onsets_keeps_a_sparse_real_start():
    # three early photos a month ahead of the peak are more than two strays: kept
    days = list(pd.to_datetime(["2024-03-02", "2024-03-09", "2024-03-15"])) + list(pd.date_range("2024-06-01", periods=12, freq="2D"))
    days += _june_years(2022, 2023)
    assert _onsets(days).equals(_onsets(days, max_gap_days=21))


def test_observed_onsets_stray_needs_min_obs_after_removal():
    days = [pd.Timestamp("2024-02-17")] + list(pd.date_range("2024-06-01", periods=9)) + _june_years(2022, 2023)
    assert 2024 not in _onsets(days, max_gap_days=21).index
