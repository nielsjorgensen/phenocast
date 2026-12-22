"""When garlic mustard sets pods, from labelled photos (label_flowers/garlic_label.py).

Photos are grouped into places as in west_fit.py (within 50 km, at least MIN_POOL photos; elevation is
not used in the East). Rosettes (first-year plants, present all summer) are left out. In each place and
year, the pod date is when plants carrying pods (green or brown) outnumber plants in flower without pods:
a logistic curve of "pods" against day of year, fitted from the season's middle flowering photo on.
The brown-pod date does the same for brown pods against green ones, from the middle green-pod photo on.
Each date's resampling SD (photos drawn with replacement) shows how much is photo noise. The script then
tests a degree-day model against each place's usual date and a latitude line, and compares typical
dates with Nature's Notebook first-fruit and ripe-fruit records nearby.

Run:  cd examples && ../.venv/bin/python garlic_dates.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

import range_fit as rf
import species_fit as spf
import west_fit as wf
import west_data as wd
from cheatgrass_dates import drying_day as crossing_day
from phenocast.sources import npn

sys.path.insert(0, str(Path(__file__).resolve().parent / "label_flowers"))
from garlic_label import region  # noqa: E402

HERE = wd.cp.OUT / "label_flowers" / "garlic"
MIN_POOL, MIN_PHOTOS = 40, 10
NPN_GARLIC = 308
EVENTS = {  # name: (stages before, stages after)
    "pods": (("F",), ("G", "B")),
    "brown_pods": (("G",), ("B",)),
}


def dates(event: str = "pods") -> pd.DataFrame:
    before, after = EVENTS[event]
    a = pd.read_csv(HERE / "labelled.csv", parse_dates=["observed_on"]).rename(columns={"lng": "lon"})
    a = a[(a.accuracy_m.isna() | (a.accuracy_m <= 2000)) & a.stage.isin(before + after)].reset_index(drop=True)
    a["elev"] = 0.0
    wf.MIN_POOL = MIN_POOL
    sites, a["site"] = wf.build_sites(a)
    sites["site"] = [f"E{i:03d}" for i in range(len(sites))]
    sites["region"] = [region(la, lo) for la, lo in zip(sites.lat, sites.lon)]
    rows = []
    for (s, y), g in a[a.site >= 0].groupby(["site", a.observed_on.dt.year]):
        g = g.assign(doy=g.observed_on.dt.day_of_year)
        first = g.stage.isin(before)
        if first.sum() < 3:
            continue
        w = g[g.doy >= g[first].doy.median()]
        late = w.stage.isin(after).to_numpy()
        if len(w) < MIN_PHOTOS or late.sum() < 3 or (~late).sum() < 3 or (d := crossing_day(w.doy.to_numpy(), late)) is None:
            continue
        rng, boot = np.random.default_rng(int(y) * 1000 + int(s)), []
        for _ in range(200):
            k = rng.integers(0, len(w), len(w))
            if (e := crossing_day(w.doy.to_numpy()[k], late[k])) is not None:
                boot.append(e)
        p = sites.iloc[s]
        rows.append({"site": p.site, "lat": p.lat, "lon": p.lon, "region": p.region, "season": int(y), "day": round(d, 1),
                     "photos": len(w), "after": int(late.sum()), "resample_sd": round(float(np.std(boot)), 1)})
    return pd.DataFrame(rows)


def npn_check(d: pd.DataFrame, phase: str) -> pd.DataFrame:
    """Nature's Notebook garlic mustard sites within 100 km of a photo place: their median first-yes day
    (bracketed within 21 days) against the place's median photo date."""
    rec = pd.concat([npn.individual_phenometrics([NPN_GARLIC], a, b, cache_dir=wd.cp.CACHE)
                     for a, b in (("2009-01-01", "2016-12-31"), ("2017-01-01", "2025-12-31"))])
    places = d.groupby("site").agg(lat=("lat", "first"), lon=("lon", "first"), day=("day", "median"))
    x = rec[(rec.phenophase_description == phase) & rec.numdays_since_prior_no.between(0, 21)]
    rows = []
    for k, v in x.groupby("site_id").agg(lat=("latitude", "first"), lon=("longitude", "first"), doy=("first_yes_doy", "median")).iterrows():
        dist = 111 * np.hypot(places.lat - v.lat, (places.lon - v.lon) * np.cos(np.radians(v.lat)))
        if (dist <= 100).any():
            j = dist.idxmin()
            rows.append({"phase": phase, "npn_site": k, "npn_day": v.doy, "place": j, "km": round(dist[j]), "photo_day": places.day[j]})
    return pd.DataFrame(rows)


def test(d: pd.DataFrame) -> dict:
    o = d.assign(onset=pd.to_datetime(d.season.astype(str)) + pd.to_timedelta(d.day.round().astype(int) - 1, unit="D"), elev=0.0)
    scan = pd.DataFrame([spf.evaluate(o, s, b, loro=False) for s in ("01-01", "02-01", "03-01") for b in (32, 38, 44, 50)])
    best = scan.dropna(subset=["loyo"]).sort_values("loyo").iloc[0]
    f = spf.evaluate(o, best.start, float(best.base_F))
    return f | {"usual": round(rf.rmse(rf.local_calendar(o)), 1), "latitude": round(wf.geography_rule(o), 1)}


if __name__ == "__main__":
    for event, phase in (("pods", "Fruits"), ("brown_pods", "Ripe fruits")):
        d = dates(event)
        d.to_csv(HERE / f"{event}_dates.csv", index=False)
        if d.empty:
            print(event, ": no place-years")
            continue
        print(f"\n{event}: {len(d)} place-years at {d.site.nunique()} places over {d.season.nunique()} seasons; median day {d.day.median():.0f}; "
              f"photo noise (resampling SD, root mean square) {np.sqrt((d.resample_sd ** 2).mean()):.1f} d")
        print("  by region:", d.groupby("region").day.median().round().to_dict())
        if len(d) >= 15 and d.season.nunique() >= 3:
            f = test(d)
            print(f"  degree days from {f['start']}, base {f['base_F']:.0f} F: unseen years {f['loyo']} d, unseen regions {f['loro']} d; "
                  f"usual date {f['usual']} d; latitude line {f['latitude']} d")
        c = npn_check(d, phase)
        if len(c):
            e = c.photo_day - c.npn_day
            print(f"  Nature's Notebook '{phase}': {len(c)} sites near {c.place.nunique()} places; "
                  f"photo date minus field date: mean {e.mean():+.1f} d, RMSE {np.sqrt((e ** 2).mean()):.1f} d")
