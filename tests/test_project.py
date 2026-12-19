import numpy as np
import pandas as pd
import pytest

from phenocast.project import project_event


def constant_history(rates: dict[int, float]) -> pd.Series:
    """Past seasons where every day adds the same number of degree-days."""
    parts = []
    for year, rate in rates.items():
        idx = pd.date_range(f"{year}-01-01", f"{year}-12-31")
        parts.append(pd.Series(rate, index=idx))
    return pd.concat(parts)


def current_season(days: int, rate: float, year: int = 2026) -> pd.Series:
    return pd.Series(rate, index=pd.date_range(f"{year}-01-01", periods=days))


def test_each_analogue_finishes_the_season_with_its_own_rate():
    history = constant_history({2020: 1.0, 2021: 2.0, 2022: 4.0})
    # 10 days at 1 DD/day -> 10 DD so far; need 30 -> 20 more
    proj = project_event(current_season(10, 1.0), history, threshold=30.0)
    assert not proj.reached
    assert proj.accumulated == 10.0
    as_of = pd.Timestamp("2026-01-10")
    expected = {2020: as_of + pd.Timedelta(days=20), 2021: as_of + pd.Timedelta(days=10), 2022: as_of + pd.Timedelta(days=5)}
    assert proj.ensemble.to_dict() == expected
    assert proj.median == expected[2021]
    assert proj.probability_by(as_of + pd.Timedelta(days=10)) == pytest.approx(2 / 3)


def test_already_reached_reports_observed_date():
    history = constant_history({2020: 1.0})
    proj = project_event(current_season(10, 5.0), history, threshold=20.0)
    assert proj.reached
    assert proj.observed_date == pd.Timestamp("2026-01-04")
    assert proj.status() == "reached"
    assert proj.median == pd.Timestamp("2026-01-04")


def test_years_that_never_reach_threshold_count_as_late():
    history = constant_history({2020: 0.0, 2021: 0.0, 2022: 1.0})
    proj = project_event(current_season(10, 0.0), history, threshold=50.0)
    assert proj.probability_this_season() == pytest.approx(1 / 3)
    assert pd.isna(proj.median)
    assert proj.status() == "unlikely"


@pytest.mark.parametrize(
    "rate,status",
    [(10.0, "imminent"), (3.0, "approaching"), (1.0, "not yet")],
)
def test_status_windows(rate, status):
    history = constant_history({2020: rate, 2021: rate})
    proj = project_event(current_season(10, 0.0), history, threshold=30.0)
    # 30 DD at `rate`/day: 3 days, 10 days, 30 days away
    assert proj.status() == status


def test_incomplete_and_current_seasons_are_skipped():
    history = constant_history({2020: 1.0, 2026: 9.0})
    partial = pd.Series(1.0, index=pd.date_range("2021-03-01", "2021-12-31"))
    proj = project_event(current_season(10, 1.0), pd.concat([history, partial]), threshold=30.0)
    assert list(proj.ensemble.index) == [2020]


def test_current_must_start_at_season_start_without_gaps():
    history = constant_history({2020: 1.0})
    late_start = pd.Series(1.0, index=pd.date_range("2026-01-05", periods=5))
    with pytest.raises(ValueError):
        project_event(late_start, history, threshold=30.0)
    gappy = current_season(10, 1.0).drop(pd.Timestamp("2026-01-03"))
    with pytest.raises(ValueError):
        project_event(gappy, history, threshold=30.0)
    with_nan = current_season(10, 1.0)
    with_nan.iloc[2] = np.nan
    with pytest.raises(ValueError):
        project_event(with_nan, history, threshold=30.0)


def test_non_january_season_start():
    idx = pd.date_range("2018-03-01", "2021-02-28")
    history = pd.Series(1.0, index=idx)
    current = pd.Series(1.0, index=pd.date_range("2025-03-01", periods=10))
    proj = project_event(current, history, threshold=20.0, start="03-01")
    assert proj.season == 2025
    assert set(proj.ensemble) == {pd.Timestamp("2025-03-20")}


def test_summary_mentions_projection():
    history = constant_history({2020: 1.0, 2021: 2.0})
    text = project_event(current_season(10, 1.0), history, threshold=30.0).summary()
    assert "Projected" in text and "analogue years" in text


def test_pre_season_outlook_uses_analogues_from_day_one():
    history = constant_history({2020: 1.0, 2021: 2.0})
    empty = pd.Series(dtype=float, index=pd.DatetimeIndex([]))
    proj = project_event(empty, history, threshold=30.0, season=2027)
    assert proj.accumulated == 0.0 and proj.as_of == pd.Timestamp("2026-12-31")
    assert set(proj.ensemble) == {pd.Timestamp("2027-01-30"), pd.Timestamp("2027-01-15")}


def test_empty_current_without_season_is_an_error():
    with pytest.raises(ValueError, match="pass `season`"):
        project_event(pd.Series(dtype=float, index=pd.DatetimeIndex([])), constant_history({2020: 1.0}), 30.0)


def test_model_error_widens_ranges_symmetrically():
    history = constant_history({2020: 1.0})  # one analogue: crossing on a single date
    base = project_event(current_season(10, 1.0), history, threshold=30.0)
    centre = base.median
    wide = base.with_model_error(6.0)
    assert wide.median == centre
    lo, hi = wide.quantile(0.1), wide.quantile(0.9)
    # 1.2816 sd either side, to the day
    assert (centre - lo).days in (7, 8) and (hi - centre).days in (7, 8)
    assert wide.probability_by(centre) == pytest.approx(0.5, abs=0.04)
    assert base.quantile(0.1) == base.quantile(0.9) == centre  # no spread without model error


def test_model_error_applies_to_a_reached_event_too():
    proj = project_event(current_season(10, 5.0), constant_history({2020: 1.0}), threshold=20.0).with_model_error(5.0)
    assert proj.reached
    assert proj.quantile(0.1) < proj.observed_date < proj.quantile(0.9)


def test_never_reached_members_cap_probability():
    history = constant_history({2020: 0.0, 2021: 1.0})
    proj = project_event(current_season(10, 0.0), history, threshold=50.0).with_model_error(5.0)
    assert proj.probability_by(pd.Timestamp("2026-12-31")) == pytest.approx(0.5, abs=1e-6)
    assert pd.isna(proj.quantile(0.9))


def test_negative_model_error_rejected():
    proj = project_event(current_season(10, 1.0), constant_history({2020: 1.0}), threshold=30.0)
    with pytest.raises(ValueError):
        proj.with_model_error(-1)
