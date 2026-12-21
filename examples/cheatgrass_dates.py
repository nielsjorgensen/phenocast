"""When cheatgrass dries out, from labelled photos (label_flowers/cheatgrass_label.py).

Photos are grouped into places as in west_fit.py (within 50 km and 200 m of elevation, at least
MIN_POOL photos). In each place and year, the drying date is when straw-coloured plants become the
majority: a logistic curve of "straw" against day of year, fitted from the season's green peak on so
last year's dead stalks are left behind. Each date's resampling SD (photos drawn with replacement)
shows how much is photo noise. The script then tests a degree-day model against each place's usual
date, and compares typical dates with Nature's Notebook ripe-fruit and seed-drop records nearby.

Run:  cd examples && ../.venv/bin/python cheatgrass_dates.py
"""

from __future__ import annotations

import numpy as np
import pandas as pd

import range_fit as rf
import species_fit as spf
import west_fit as wf
import west_data as wd
from phenocast.sources import npn

HERE = wd.cp.OUT / "label_flowers" / "cheatgrass"
MIN_POOL, MIN_PHOTOS = 40, 10
NPN_CHEATGRASS = 133


def logit_fit(x: np.ndarray, y: np.ndarray, iters: int = 50) -> tuple[float, float]:
    """Intercept and slope of a one-variable logistic regression (Newton's method on centred x)."""
    m, sd = x.mean(), x.std() or 1.0
    z, b = (x - m) / sd, np.zeros(2)
    X = np.column_stack([np.ones_like(z), z])
    for _ in range(iters):
        p = 1 / (1 + np.exp(-X @ b))
        b = b + np.linalg.solve(X.T @ (X * (p * (1 - p))[:, None]) + 1e-6 * np.eye(2), X.T @ (y - p))
        if np.abs(b).max() > 50:  # perfectly separated: steep enough
            break
    return b[0] - b[1] * m / sd, b[1] / sd


def drying_day(doy: np.ndarray, straw: np.ndarray) -> float | None:
    b0, b1 = logit_fit(doy.astype(float), straw.astype(float))
    if b1 <= 0:
        return None
    d = -b0 / b1
    return d if doy.min() - 10 <= d <= doy.max() + 10 else None


def dates() -> pd.DataFrame:
    elev = pd.read_csv(wd.OUT / "elevation.csv", dtype={"cell": str}).set_index("cell").elevation_m
    a = pd.read_csv(HERE / "labelled.csv", parse_dates=["observed_on"]).rename(columns={"lng": "lon"})
    a = a[a.accuracy_m.isna() | (a.accuracy_m <= 2000)].reset_index(drop=True)
    a["elev"] = [elev[f"{la:.2f},{lo:.2f}"] for la, lo in zip(a.lat, a.lon)]
    wf.MIN_POOL = MIN_POOL
    sites, a["site"] = wf.build_sites(a)
    rows = []
    for (s, y), g in a[a.site >= 0].groupby(["site", a.observed_on.dt.year]):
        g = g.assign(doy=g.observed_on.dt.day_of_year)
        if (g.stage == "G").sum() < 3:
            continue
        w = g[g.doy >= g[g.stage == "G"].doy.median()]
        straw = (w.stage == "S").to_numpy()
        if len(w) < MIN_PHOTOS or straw.sum() < 3 or (~straw).sum() < 3 or (d := drying_day(w.doy.to_numpy(), straw)) is None:
            continue
        rng, boot = np.random.default_rng(int(y) * 1000 + int(s)), []
        for _ in range(200):
            k = rng.integers(0, len(w), len(w))
            if (e := drying_day(w.doy.to_numpy()[k], straw[k])) is not None:
                boot.append(e)
        p = sites.iloc[s]
        rows.append({"site": p.site, "lat": p.lat, "lon": p.lon, "elev": p.elev, "region": p.region, "season": int(y),
                     "dried": round(d, 1), "photos": len(w), "straw": int(straw.sum()), "resample_sd": round(float(np.std(boot)), 1)})
    return pd.DataFrame(rows)


def npn_check(d: pd.DataFrame) -> pd.DataFrame:
    """Nature's Notebook cheatgrass sites within 100 km and 300 m of a photo place: their median first ripe
    fruit and seed drop against the place's median drying date."""
    rec = pd.concat([npn.individual_phenometrics([NPN_CHEATGRASS], a, b, cache_dir=wd.cp.CACHE)
                     for a, b in (("2009-01-01", "2016-12-31"), ("2017-01-01", "2025-12-31"))])
    places = d.groupby("site").agg(lat=("lat", "first"), lon=("lon", "first"), elev=("elev", "first"), dried=("dried", "median"))
    rows = []
    for phase in ("Ripe fruits", "Recent fruit or seed drop"):
        x = rec[(rec.phenophase_description == phase) & rec.numdays_since_prior_no.between(0, 21)]
        for k, v in x.groupby("site_id").agg(lat=("latitude", "first"), lon=("longitude", "first"),
                                             elev=("elevation_in_meters", "first"), doy=("first_yes_doy", "median")).iterrows():
            dist = 111 * np.hypot(places.lat - v.lat, (places.lon - v.lon) * np.cos(np.radians(v.lat)))
            ok = (dist <= 100) & ((places.elev - v.elev).abs() <= 300)
            if ok.any():
                j = dist[ok].idxmin()
                rows.append({"phase": phase, "npn_site": k, "npn_day": v.doy, "place": j, "km": round(dist[j]), "photo_day": places.dried[j]})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    d = dates()
    d.to_csv(HERE / "dried_dates.csv", index=False)
    print(f"{len(d)} place-years at {d.site.nunique()} places over {d.season.nunique()} seasons; median day {d.dried.median():.0f}; "
          f"photo noise (resampling SD, root mean square) {np.sqrt((d.resample_sd ** 2).mean()):.1f} d")
    print("by region:", d.groupby("region").dried.median().round().to_dict())
    o = d.assign(onset=pd.to_datetime(d.season.astype(str)) + pd.to_timedelta(d.dried.round().astype(int) - 1, unit="D"))
    scan = pd.DataFrame([spf.evaluate(o, s, b, loro=False) for s in ("01-01", "02-01", "03-01") for b in (32, 38, 44, 50)])
    best = scan.dropna(subset=["loyo"]).sort_values("loyo").iloc[0]
    f = spf.evaluate(o, best.start, float(best.base_F))
    print(f"degree days from {f['start']}, base {f['base_F']:.0f} F: unseen years {f['loyo']} d, unseen regions {f['loro']} d; "
          f"usual date {rf.rmse(rf.local_calendar(o)):.1f} d; latitude and elevation line {wf.geography_rule(o):.1f} d")
    c = npn_check(d)
    for phase, g in c.groupby("phase"):
        e = g.photo_day - g.npn_day
        print(f"{phase}: {len(g)} Nature's Notebook sites near a photo place ({g.place.nunique()} places); "
              f"photo date minus field date: mean {e.mean():+.1f} d, RMSE {np.sqrt((e ** 2).mean()):.1f} d")
