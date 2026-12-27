"""examples/range_check.py must give the same ranges as phenocast's own projection."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import phenocast as pc

sys.path.insert(0, str(Path(__file__).parents[1] / "examples"))
import range_check as rc  # noqa: E402

rng = np.random.default_rng(1)
days = pd.date_range("2001-01-01", "2025-12-31")
season = 18 * np.sin((days.day_of_year.to_numpy() - 100) / 365 * 2 * np.pi)
dd = pd.Series(np.maximum(0, season + 4 + rng.normal(0, 6, len(days)) + np.repeat(rng.normal(0, 2, 25), [366 if y % 4 == 0 else 365 for y in range(2001, 2026)])), index=days)


def matrix(start):
    v = dd.where(dd.index.strftime("%m-%d") >= start, 0.0)
    t = pd.DataFrame({"y": v.index.year, "d": v.index.day_of_year, "v": v.to_numpy()}).pivot(index="y", columns="d", values="v").fillna(0.0)
    return t.index.to_numpy(), t.to_numpy().cumsum(1)


def test_same_ranges_as_project_event():
    start = "03-01"
    years, cum = matrix(start)
    for season, known, sd in [(2019, 100, 4.0), (2021, 130, 6.5), (2023, 160, 3.0), (2022, 175, 9.0)]:  # no leap years: project_event aligns by day of season
        cutoff = pd.Timestamp(season, 1, 1) + pd.Timedelta(days=known - 1)
        now = dd[(dd.index >= f"{season}-{start}") & (dd.index <= cutoff)]
        past = dd[(dd.index.year != season) & (dd.index.year <= 2024)]
        p = pc.project_event(now, past, 900.0, start, season=season).with_model_error(sd)
        c, n = rc.centres(cum, years, season, 900.0, known, 60)
        mine = rc.limits(c, n, sd)
        assert all(abs(a - p.quantile(q).day_of_year) <= 1 for a, q in zip(mine, (0.1, 0.5, 0.9)))
        lo, hi = mine[0], mine[2]
        assert [bool(rc.holds(x, c, n, [sd])[0]) for x in (lo - 1, lo, hi, hi + 1)] == [False, True, True, False]


def test_smallest_error_needs_both_moments():
    grid = np.array([1.0, 2.0, 3.0])
    assert rc.smallest(np.array([[0.9, 0.7], [0.9, 0.8], [1, 1]]), grid) == 2.0
    assert rc.smallest(np.array([[0.1, 0.1], [0.2, 0.1], [0.3, 0.2]]), grid) == 3.0


def test_interval_score_charges_ten_days_a_day_outside():
    assert rc.interval_score(150, 140, 160) == 20
    assert rc.interval_score(163, 140, 160) == 50
    assert rc.interval_score(139, 140, 160) == 30
