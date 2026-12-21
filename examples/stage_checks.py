"""Checks behind the stages that did not make it into the forecast (VALIDATION.md, 2026-12-22).

  garlic   garlic mustard first pods and ripe fruit from Nature's Notebook, 2009-2025: degree-day fit
           against the site's usual date and a latitude line; and the flower-to-fruit gap on the same plants
  west KEY within-site onset swings against spring warmth, winter chill and rain (scotch_broom,
           yellow_star_thistle; needs output/west/<key>_labelled_onsets.csv from west_fit.py --labels)

Run:  cd examples && ../.venv/bin/python stage_checks.py garlic
"""

from __future__ import annotations

import functools
import sys

import numpy as np
import pandas as pd

import calibrate_plants as cp
import range_fit as rf
import species_fit as spf
from phenocast.sources import daymet, npn

YEARS = (2009, 2025)
GARLIC_MUSTARD_NPN = 308
_npn_fetch = npn.individual_phenometrics  # kept before garlic() points species_fit at npn_records
rf.daymet_near = functools.lru_cache(maxsize=400)(rf.daymet_near)  # one lookup per place, failures included


def npn_records(species_id: int) -> pd.DataFrame:
    """Nature's Notebook records 2009-2025, fetched in two parts as earlier runs cached them."""
    return pd.concat([_npn_fetch([species_id], a, b, cache_dir=cp.CACHE)
                      for a, b in (("2009-01-01", "2016-12-31"), ("2017-01-01", "2025-12-31"))], ignore_index=True)


def latitude_rule(d: pd.DataFrame, hold: str) -> pd.Series:
    """Errors of a straight line of onset day on latitude, fitted without the held-out year or region."""
    out, y = pd.Series(np.nan, index=d.index), d.onset.dt.day_of_year
    for k, g in d.groupby(hold):
        t = d[d[hold] != k]
        if t.lat.nunique() > 1:
            b, a = np.polyfit(t.lat, y[t.index], 1)
            out[g.index] = a + b * g.lat - y[g.index]
    return out


def garlic() -> None:
    rf.YEARS = YEARS
    rf.daymet_near.__wrapped__.__defaults__ = (YEARS,)
    spf.npn.individual_phenometrics = lambda ids, a, b, **k: npn_records(ids[0])
    for phase in ("Fruits", "Ripe fruits"):
        d = spf.npn_onsets(GARLIC_MUSTARD_NPN, phase)
        scan = pd.DataFrame([spf.evaluate(d, s, b, loro=False) for s in ("01-01", "02-01", "03-01") for b in (32, 35, 38, 41, 44)])
        best = scan.dropna(subset=["loyo"]).sort_values("loyo").iloc[0]
        f = spf.evaluate(d, best.start, float(best.base_F))
        print(f"{phase}: {len(d)} site-years, {d.site.nunique()} sites; from {f['start']} base {f['base_F']:.0f} F: "
              f"unseen years {f['loyo']} d, unseen regions {f['loro']} d; usual date {rf.rmse(rf.local_calendar(d)):.1f} d; "
              f"latitude line {rf.rmse(latitude_rule(d, 'season')):.1f} / {rf.rmse(latitude_rule(d, 'region')):.1f} d")
    r = npn_records(GARLIC_MUSTARD_NPN)
    r = r[r.numdays_since_prior_no.between(0, 14)]
    first = lambda ph: r[r.phenophase_description == ph].groupby(["individual_id", "first_yes_year"]).first_yes_doy.min()  # noqa: E731
    for phase in ("Fruits", "Ripe fruits"):
        gap = (first(phase) - first("Open flowers")).dropna()
        gap = gap[gap > 0]
        print(f"{phase} after first open flower, same plant: {len(gap)} plant-years, median {gap.median():.0f} d, SD {gap.std():.1f} d")


def west(key: str) -> None:
    d = pd.read_csv(cp.OUT / "west" / f"{key}_labelled_onsets.csv", parse_dates=["onset"])
    d = d[d.groupby("site").season.transform("nunique") >= 3]
    rows = []
    for site, g in d.groupby("site"):
        t = rf.daymet_near(g.lat.iloc[0], g.lon.iloc[0], years=(2016, 2025))
        mean = (t.tmin.to_series() + t.tmax.to_series()) / 2
        rain = daymet.fetch_precip(g.lat.iloc[0], g.lon.iloc[0], 2016, 2025, cache_dir=cp.CACHE)
        sel = lambda x, a, b: x[(x.index >= pd.Timestamp(a)) & (x.index <= pd.Timestamp(b))]  # noqa: E731
        for r in g.itertuples():
            y, winter = r.season, sel(mean, f"{r.season - 1}-11-01", f"{r.season}-02-28")
            rows.append({"site": site, "doy": r.onset.day_of_year, "warmth_feb_apr": sel(mean, f"{y}-02-01", f"{y}-04-30").mean(),
                         "chill_days": int(((winter >= 32) & (winter <= 45)).sum()),
                         "rain_oct_mar": sel(rain, f"{y - 1}-10-01", f"{y}-03-31").sum(), "rain_mar_may": sel(rain, f"{y}-03-01", f"{y}-05-31").sum()})
    x = pd.DataFrame(rows)
    a = x.groupby("site").transform(lambda c: c - c.mean())  # within-site swings
    cols = ["warmth_feb_apr", "chill_days", "rain_oct_mar", "rain_mar_may"]
    coef, *_ = np.linalg.lstsq(a[cols].to_numpy(), a.doy, rcond=None)
    r2 = 1 - ((a.doy - a[cols].to_numpy() @ coef) ** 2).sum() / (a.doy ** 2).sum()
    print(f"{key}: {len(x)} site-years at {x.site.nunique()} sites; onset swings SD {a.doy.std():.1f} d; "
          + ", ".join(f"{c} r {np.corrcoef(a[c], a.doy)[0, 1]:+.2f}" for c in cols) + f"; all four R2 {r2:.2f} (in sample)")


if __name__ == "__main__":
    {"garlic": garlic, "west": lambda: west(sys.argv[2])}[sys.argv[1]]()
