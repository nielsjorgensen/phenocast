"""First-flowering thresholds for the West, from elevation-matched iNaturalist sightings.

Sites are built from the sightings, not from a city list. Starting where flowering-tagged
sightings (all species together) are densest, a site takes those within RADIUS_KM of its centre
and within BAND_M of the centre's elevation, and the rest are left for other sites. Its weather
is Daymet at the centre. Two sites can therefore share a valley and a mountainside.

Onset is the 5th percentile of a site-year's flowering dates, as in species_fit.py, after dropping
early strays: where a gap of more than GAP_DAYS falls within the first fifth of the season's
sightings, those before it go. Mild western winters leave dried heads and odd out-of-season flowers
that people tag as "flowers"; this rule was added after a first run without it.

The rest follows species_fit.py too: 10 or more sightings a site-year, a scan of start dates and bases, leave-one-year-out (LOYO) and leave-one-
region-out (LORO) errors, and the site's own usual date as the rival. A species found in one region
only is tested by leaving out one site at a time (LOSO) and is valid in that region alone. Two more rivals test what a
map needs in places without observations, both leave-one-region-out: a straight line of date on
latitude and elevation, and the eastern threshold where phenocast has one.

Run:  cd examples && ../.venv/bin/python west_fit.py [key ...]      (after west_data.py)
"""

from __future__ import annotations

import sys

import numpy as np
import pandas as pd

import phenocast as pc
import range_fit as rf
import species_fit as spf
from west_data import OUT, SPECIES, YEARS

# chosen from how many site-years each gives, before any model was fitted (50 km as in the East)
RADIUS_KM, BAND_M, MIN_POOL, MIN_OBS = 50.0, 200.0, 60, 10
GAP_DAYS, WINDOW_END = 21, 288  # 15 October
MAX_LOYO = 10.0
STARTS = ("01-01", "02-01", "03-01", "04-01")


def km(lat, lon, la, lo):
    return 111.2 * np.hypot(lat - la, (lon - lo) * np.cos(np.radians(la)))


def region(lat: float, lon: float) -> str:
    """Broad climate regions, used only to hold regions out."""
    if lat >= 42 and lon < -121.5:
        return "Northwest coast"
    if lat < 42 and lon < -118 and not (lon > -120 and lat > 38):
        return "California"
    if lat >= 42 and lon < -114:
        return "Inland Northwest"
    if lat >= 37 and lon < -109.5 and lat < 42:
        return "Great Basin"
    if lat < 37:
        return "Southwest"
    return "Rockies"


def observations() -> pd.DataFrame:
    elev = pd.read_csv(OUT / "elevation.csv", dtype={"cell": str}).set_index("cell").elevation_m
    rows = []
    for key, *_ in SPECIES:
        d = pd.read_csv(OUT / f"{key}_observations.csv", parse_dates=["observed_on"])
        d = d[d.accuracy_m.isna() | (d.accuracy_m <= 2000)]  # too vague to place at an elevation
        d["key"] = key
        rows.append(d)
    d = pd.concat(rows, ignore_index=True)
    d["elev"] = [elev.get(f"{la:.2f},{lo:.2f}", np.nan) for la, lo in zip(d.lat, d.lon)]
    return d.dropna(subset=["elev"]).reset_index(drop=True)


def build_sites(d: pd.DataFrame) -> tuple[pd.DataFrame, pd.Series]:
    """Greedy sites (see module docstring) and each observation's site (-1: none)."""
    site = pd.Series(-1, index=d.index)
    d = d.assign(gla=(d.lat / 0.1).round() * 0.1, glo=(d.lon / 0.1).round() * 0.1, band=(d.elev / 150).round() * 150)
    lat, lon, elev = d.lat.to_numpy(), d.lon.to_numpy(), d.elev.to_numpy()
    free, rows, tried = np.ones(len(d), bool), [], set()
    while True:
        counts = d[free].groupby(["gla", "glo", "band"]).size().sort_values(ascending=False)
        counts = counts[[k not in tried for k in counts.index]]
        if counts.empty or counts.iloc[0] < 5:
            break
        k = counts.index[0]
        tried.add(k)
        core = d[free & (d.gla == k[0]) & (d.glo == k[1]) & (d.band == k[2])]
        la, lo, el = core.lat.median(), core.lon.median(), core.elev.median()
        take = free & (km(lat, lon, la, lo) <= RADIUS_KM) & (np.abs(elev - el) <= BAND_M)
        if take.sum() < MIN_POOL:
            continue
        name = f"W{len(rows):03d}"
        rows.append({"site": name, "lat": round(la, 4), "lon": round(lo, 4), "elev": round(el), "pool": int(take.sum()), "region": region(la, lo)})
        site[take] = len(rows) - 1
        free &= ~take
    return pd.DataFrame(rows), site


def without_strays(days: np.ndarray) -> np.ndarray:
    """Sorted days of year without early sightings cut off from the season by a long gap."""
    head = max(1, int(np.ceil(len(days) * 0.2)))
    cuts = [i for i in range(1, head + 1) if i < len(days) and days[i] - days[i - 1] > GAP_DAYS]
    return days[cuts[-1]:] if cuts else days


def onsets(d: pd.DataFrame, sites: pd.DataFrame, key: str) -> pd.DataFrame:
    rows = []
    for (i, season), g in d[(d.key == key) & (d.site >= 0)].groupby(["site", d.observed_on.dt.year]):
        days = np.sort(g.observed_on.dt.day_of_year.to_numpy())
        days = without_strays(days[days <= WINDOW_END])
        if len(days) < MIN_OBS or not YEARS[0] <= season <= YEARS[1]:
            continue
        s = sites.iloc[i]
        day = np.quantile(days, 0.05, method="lower")
        if day <= 7:  # already flowering at New Year: the true start is unknown (as in species_fit.py)
            continue
        rows.append({"site": s.site, "lat": s.lat, "lon": s.lon, "elev": s.elev, "region": s.region, "season": int(season),
                     "onset": pd.Timestamp(season, 1, 1) + pd.Timedelta(days=int(day) - 1), "n_obs": len(days)})
    return pd.DataFrame(rows)


def loso(d0: pd.DataFrame, start: str, base: float) -> float:
    d, cums = rf.add_weather(d0, base, start)
    return rf.rmse(rf.score(d, cums, "single", "site"))


def geography_rule(d: pd.DataFrame) -> float:
    """Leave-one-region-out RMSE of onset day on latitude and elevation."""
    y, err = d.onset.dt.day_of_year.to_numpy(float), []
    x = np.column_stack([np.ones(len(d)), d.lat, d.elev])
    for r in d.region.unique():
        out = (d.region == r).to_numpy()
        coef, *_ = np.linalg.lstsq(x[~out], y[~out], rcond=None)
        err += list(x[out] @ coef - y[out])
    return rf.rmse(pd.Series(err))


def eastern(d: pd.DataFrame, key: str) -> float:
    try:
        e = pc.catalog.get(key, "flowering_onset_range")
    except KeyError:
        return np.nan
    w, cums = rf.add_weather(d, float(e.base), e.start)
    err = [(p - r.onset).days for r in w.itertuples() if pd.notna(p := rf.predict(cums[r.site], r.season, e.threshold))]
    return rf.rmse(pd.Series(err))


def fit(key: str, common: str, d0: pd.DataFrame) -> dict:
    row = {"key": key, "common_name": common, "site_years": len(d0), "sites": d0.site.nunique() if len(d0) else 0,
           "seasons": d0.season.nunique() if len(d0) else 0, "regions": d0.region.nunique() if len(d0) else 0}
    if len(d0) < 15 or row["seasons"] < 3 or row["sites"] < 5:
        return row | {"verdict": "too little data"}
    scan = pd.DataFrame([spf.evaluate(d0, s, b, loro=False) for s in STARTS for b in spf.BASES])
    best = scan.dropna(subset=["loyo"]).sort_values("loyo").iloc[0]
    final = spf.evaluate(d0, best.start, float(best.base_F))
    row |= {"start": final["start"], "base_F": final["base_F"], "threshold": final["threshold"], "loyo": final["loyo"],
            "loro": final["loro"] if row["regions"] > 1 else np.nan, "loso": round(loso(d0, final["start"], final["base_F"]), 2), "lat_r": final["lat_r"], "calendar": round(rf.rmse(rf.local_calendar(d0)), 2),
            "geography": round(geography_rule(d0), 2) if row["regions"] > 1 else np.nan, "eastern": round(eastern(d0, key), 2)}
    ok = (len(d0) >= spf.MIN_SITE_YEARS and row["seasons"] >= spf.MIN_SEASONS and row["loyo"] < row["calendar"]
          and (row["loro"] if row["regions"] > 1 else row["loso"]) <= row["loyo"] + spf.LORO_SLACK)
    # species_fit.py's results were also held back by hand at about 10 days or more; here it is a rule
    return row | {"verdict": "rejected" if not ok else "accepted" if row["loyo"] < MAX_LOYO else "too imprecise"}


def main(keys: list[str]):
    d = observations()
    sites, d["site"] = build_sites(d)
    sites.to_csv(OUT / "sites.csv", index=False)
    print(f"{len(d)} sightings; {len(sites)} sites hold {(d.site >= 0).mean():.0%}; by region: {sites.region.value_counts().to_dict()}", flush=True)
    rows = []
    for key, common, *_ in SPECIES:
        if keys and key not in keys:
            continue
        o = onsets(d, sites, key)
        o.to_csv(OUT / f"{key}_onsets.csv", index=False)
        rows.append(fit(key, common, o))
        print({k: v for k, v in rows[-1].items() if k != "common_name"}, flush=True)
    pd.DataFrame(rows).to_csv(OUT / "summary.csv", index=False)


if __name__ == "__main__":
    main(sys.argv[1:])
