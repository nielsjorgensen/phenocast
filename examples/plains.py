"""Do eastern dates hold on the Plains, 97 to 104 W, where no species has a fitting site? (rules 10-13 of docs/EXTENSION_PROTOCOL.md)

The check follows south_check.py: people's flowering tags around 25 cities, 50 km, ten or more a year, against the unchanged threshold. Counties and
their weather are kept in the same form as south_counties.py, for the local species explorer only.

Run:  cd examples && ../.venv/bin/python plains.py weather <2024_Gaz_counties_national.txt>   # Daymet, about 90 MB, cached
      cd examples && ../.venv/bin/python plains.py fetch     # tags, about 1 request/s
      cd examples && ../.venv/bin/python plains.py           # scores, writes output/plains_check.csv
"""

from __future__ import annotations

import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

import calibrate_plants as cp
import range_fit as rf
import south_check as sc
import south_counties as so
import species_fit as spf

EDGE, WEST = -97.0, -104.0
POINTS = Path(__file__).parent / "data" / "counties_plains.csv"
WEATHER = cp.OUT / "plains_daymet_jan-aug_2001-2024.csv.gz"
CHECK = cp.OUT / "plains_check.csv"
BOX = {"swlat": 28.5, "swlng": -104.5, "nelat": 49, "nelng": -96.4}
CITIES = {"Wichita KS": (37.69, -97.34), "Salina KS": (38.84, -97.61), "Hays KS": (38.88, -99.33), "Garden City KS": (37.97, -100.87), "Grand Island NE": (40.93, -98.34),
          "North Platte NE": (41.12, -100.77), "Scottsbluff NE": (41.87, -103.66), "Norfolk NE": (42.03, -97.42), "Rapid City SD": (44.08, -103.23), "Pierre SD": (44.37, -100.35),
          "Aberdeen SD": (45.46, -98.49), "Mitchell SD": (43.71, -98.03), "Bismarck ND": (46.81, -100.78), "Minot ND": (48.23, -101.30), "Grand Forks ND": (47.93, -97.03),
          "Jamestown ND": (46.91, -98.71), "Oklahoma City OK": (35.47, -97.52), "Lawton OK": (34.60, -98.39), "Enid OK": (36.40, -97.88), "Fort Worth TX": (32.76, -97.33),
          "Austin TX": (30.27, -97.74), "San Antonio TX": (29.42, -98.49), "Abilene TX": (32.45, -99.73), "Lubbock TX": (33.58, -101.86), "Amarillo TX": (35.20, -101.83)}


def points() -> pd.DataFrame:
    return pd.read_csv(POINTS, dtype={"geoid": str})


def weather(gazetteer: str):
    g = pd.read_csv(gazetteer, sep="\t", dtype={"GEOID": str}).rename(columns=str.strip)
    g = g.rename(columns={"USPS": "state", "GEOID": "geoid", "NAME": "name", "INTPTLAT": "lat", "INTPTLONG": "lon"})
    g = g[(g.lon <= EDGE) & (g.lon >= WEST) & (g.lat > 25)]
    g[["state", "geoid", "name", "lat", "lon"]].sort_values("geoid").to_csv(POINTS, index=False)
    parts, failed = [], []
    with ThreadPoolExecutor(4) as ex:
        for i, r in enumerate(ex.map(so.one, points().itertuples()), 1):
            (failed if isinstance(r, str) else parts).append(r)
            if i % 100 == 0:
                print(i, "done", len(failed), "failed", flush=True)
    print("failed:", failed)
    if len(failed) > 0.02 * len(g):
        raise SystemExit("too many failures: run again, finished counties are cached")
    pd.concat(parts).to_csv(WEATHER, index=False, compression="gzip")
    print(len(parts), "counties ->", WEATHER.name, round(WEATHER.stat().st_size / 1e6), "MB")


def use_plains():
    """Point south_check.py's fetching and first-date rules at the Plains."""
    sc.OUT, sc.BOX, sc.CITIES = cp.OUT / "plains_tags", BOX, CITIES


def verdicts() -> dict[str, tuple[bool, float, bool]]:
    """By species: gets Plains dates, the error to give them, and whether that rests on its own site-years (south_check.py's rule)."""
    from species_explorer import species_list
    d = pd.read_csv(CHECK).dropna(subset=["error"])
    ok = lambda e: bool(len(e) >= 5 and rf.rmse(e) <= 15 and abs(e.mean()) <= 7)  # noqa: E731
    n = d.groupby("key").size()
    few, out = d[d.key.isin(n.index[n < 5])], {}
    for s in species_list():
        own, group = d.error[d.key == s["event"].species], few.error[few.broad == s["broad"]]
        e = own if len(own) >= 5 else group
        out[s["event"].species] = (ok(e), rf.rmse(e) if len(e) else np.nan, len(own) >= 5)
    return out


def main():
    from species_explorer import species_list
    use_plains()
    rows = []
    for s in species_list():
        e, fitted = s["event"], s["onsets"].drop_duplicates("site")
        for r in sc.onsets(e.species).itertuples():
            if spf._km(r.lat, r.lon, fitted.lat, fitted.lon).min() < 70:  # a city used in the fit is no test (the Texas species)
                continue
            p = rf.predict(rf.cum_dd(r.lat, r.lon, float(e.base), e.start), r.season, e.threshold)
            rows.append({"key": e.species, "broad": s["broad"], "site": r.site, "lat": r.lat, "lon": r.lon, "season": r.season, "onset": r.onset, "error": (p - r.onset).days if pd.notna(p) else np.nan})
    d = pd.DataFrame(rows)
    d.to_csv(CHECK, index=False)
    score = lambda g: pd.Series({"site_years": len(g), "sites": g.site.nunique(), "bias": g.error.mean(), "rmse": rf.rmse(g.error)})  # noqa: E731
    t = d.groupby(["broad", "key"]).apply(score, include_groups=False).round(1)
    t["verdict"] = np.where(t.site_years < 5, "pooled", np.where((t.rmse <= 15) & (t.bias.abs() <= 7), "yes", "no"))
    print(t.to_string())
    few = d[d.key.isin(t.index[t.site_years < 5].get_level_values("key"))]
    print("\npooled over species with fewer than five:\n" + (few.groupby("broad").apply(score, include_groups=False).round(1).to_string() if len(few) else "none"))


if __name__ == "__main__":
    if sys.argv[1:2] == ["weather"]:
        weather(sys.argv[2])
    elif sys.argv[1:] == ["fetch"]:
        use_plains()
        sc.fetch()
    else:
        main()
