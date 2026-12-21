"""When do Amur honeysuckle and the maples above it leaf out? Thresholds for mismatch_study.py.

One observation is a place (0.1 degree) and spring: the median day its marked plants first had
unfolded leaves ("leaves" in Nature's Notebook). The model is the forecasts' own: degree-days above a base,
from a start date, reach a threshold. It is scored leaving out one year, then one region, at a time,
against two rivals: a straight line of date on latitude (all there is in places without observations)
and the place's own mean date in its other years.

Run:  cd examples && ../.venv/bin/python mismatch_leaf_model.py      (after mismatch_data.py)
"""

from __future__ import annotations

import functools
import sys

import numpy as np
import pandas as pd

import phenocast as pc
import range_fit as rf
from mismatch_data import OUT

STARTS, BASES = ("01-01", "02-01", "03-01"), (32, 35, 38, 41, 44, 47, 50)
GROUPS = {"Amur honeysuckle": ["Amur honeysuckle"], "Bush honeysuckles": ["Amur honeysuckle", "Morrow's honeysuckle"],
          "Maples": ["Sugar maple", "Red maple"], "Spicebush": ["Spicebush"]}
YEARS = (2009, 2025)


def region(lat: float, lon: float) -> str:
    return ("South" if lat < 38.5 else "North") + (" east" if lon > -80 else " west")


@functools.lru_cache(400)
def weather(lat: float, lon: float) -> tuple[np.ndarray, np.ndarray, pd.DatetimeIndex]:
    ds = rf.daymet_near(lat, lon, YEARS)
    t = ds.tmin.to_series()
    return t.to_numpy(), ds.tmax.to_series().to_numpy(), t.index


@functools.lru_cache(20000)
def cumulative(lat, lon, start: str, base: float) -> dict[int, np.ndarray]:
    """Degree-days since the start date by day of year (index 0 = 1 January), for each year."""
    tmin, tmax, idx = weather(lat, lon)
    dd = np.asarray(pc.degree_days(tmin, tmax, base=base, method="simple"), float)
    month, day = (int(v) for v in start.split("-"))
    dd[(idx.month < month) | ((idx.month == month) & (idx.day < day))] = 0
    return {y: np.cumsum(dd[idx.year == y]) for y in range(YEARS[0], YEARS[1] + 1)}


def observations(species: list[str], phase: str = "leaves") -> pd.DataFrame:
    d = pd.read_csv(OUT / "leafout.csv")
    d = d[d.species.isin(species) & (d.phase == phase) & (d.year <= YEARS[1])]
    d = d.assign(lat=d.lat.round(1), lon=d.lon.round(1))
    d = d.groupby(["lat", "lon", "year"]).agg(doy=("doy", "median"), plants=("plant", "nunique")).reset_index()
    cells = pd.read_csv(OUT / "cells.csv").rename(columns={"cla": "lat", "clo": "lon"})
    d = d.merge(cells, on=["lat", "lon"])
    return d.assign(region=[region(a, b) for a, b in zip(d.lat, d.lon)], place=d.lat.astype(str) + "," + d.lon.astype(str))


def rmse(e) -> float:
    e = np.asarray(e, float)
    return float(np.sqrt(np.nanmean(e**2)))


def day_reached(cum: np.ndarray, threshold: float) -> float:
    hit = np.flatnonzero(cum >= threshold)
    return float(hit[0] + 1) if hit.size else np.nan


def score(d: pd.DataFrame, start: str, base: float, holdout: str) -> np.ndarray:
    cums = [cumulative(r.lat, r.lon, start, base)[r.year] for r in d.itertuples()]
    at = np.array([c[int(r.doy) - 1] for c, r in zip(cums, d.itertuples())])
    key = d[holdout].to_numpy()
    return np.array([day_reached(c, at[key != k].mean()) for c, k in zip(cums, key)]) - d.doy.to_numpy()


def fit(name: str, phase: str = "leaves") -> dict:
    d = observations(GROUPS[name], phase)
    scan = sorted((rmse(score(d, s, b, "year")), s, b) for s in STARTS for b in BASES)
    loyo, start, base = scan[0]
    at = [cumulative(r.lat, r.lon, start, base)[r.year][int(r.doy) - 1] for r in d.itertuples()]
    by_region = score(d, start, base, "region")
    lat_err = np.concatenate([np.polyval(np.polyfit(d.lat[d.region != g], d.doy[d.region != g], 1), d.lat[d.region == g]) - d.doy[d.region == g]
                              for g in d.region.unique()])
    own = [r.doy - d.doy[(d.place == r.place) & (d.year != r.year)].mean() for r in d.itertuples()]
    return {"group": name, "phase": phase, "place_years": len(d), "places": d.place.nunique(), "years": d.year.nunique(), "start": start, "base_F": base,
            "threshold": round(float(np.mean(at)), 1), "loyo": round(loyo, 1), "loro": round(rmse(by_region), 1), "bias": round(float(np.nanmean(by_region)), 1),
            "latitude_rule": round(rmse(lat_err), 1), "own_mean": round(rmse(own), 1)}


if __name__ == "__main__":
    names = sys.argv[1:] or list(GROUPS)
    out = pd.DataFrame([fit(n, p) for n in names for p in ("leaves", "breaking leaf buds")])
    out.to_csv(OUT / "leaf_models.csv", index=False)
    pd.set_option("display.width", 220, "display.max_columns", 30)
    print(out.to_string(index=False))
