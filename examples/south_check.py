"""Do estimated dates hold south of 35 N, where no species has a fitting site?

For each species, people's flowering tags between 24 and 35 N, east of 97 W, are gathered around southern cities (50 km, ten
or more a year, the same first-flowering rule as the fits) and compared with the date its unchanged threshold gives there.
None of these places was used in a fit, so this is a straight test.

Marks set before scoring: a species keeps its estimates south of 35 N if it has five or more southern site-years and misses by at most
15 days (root mean square) with a mean error within 7 days. With fewer than five, the decision rests on all such species pooled within its
group (weather models, or typical dates), by the same marks, five site-years included.

Run:  cd examples && ../.venv/bin/python south_check.py fetch     # one species list per file, about 1 request/s
      cd examples && ../.venv/bin/python south_check.py           # scores, writes output/south_check.csv
"""

from __future__ import annotations

import sys

import numpy as np
import pandas as pd

import calibrate_plants as cp
import phenocast as pc
import range_fit as rf
import species_fit as spf
from phenocast.validate import observed_onsets

OUT = cp.OUT / "south_tags"
BOX = {"swlat": 24, "swlng": -97, "nelat": 35, "nelng": -75}
CITIES = {"Atlanta GA": (33.75, -84.39), "Athens GA": (33.95, -83.38), "Augusta GA": (33.47, -81.97), "Macon GA": (32.84, -83.63),
          "Columbus GA": (32.46, -84.99), "Savannah GA": (32.08, -81.09), "Greenville SC": (34.85, -82.39), "Columbia SC": (34.0, -81.03),
          "Charleston SC": (32.78, -79.93), "Wilmington NC": (34.23, -77.94), "Huntsville AL": (34.73, -86.59), "Birmingham AL": (33.52, -86.8),
          "Montgomery AL": (32.37, -86.3), "Mobile AL": (30.69, -88.04), "Tupelo MS": (34.26, -88.7), "Jackson MS": (32.3, -90.18),
          "Hattiesburg MS": (31.33, -89.29), "Little Rock AR": (34.75, -92.29), "Texarkana AR": (33.43, -94.05), "Shreveport LA": (32.53, -93.75),
          "Baton Rouge LA": (30.45, -91.19), "New Orleans LA": (29.95, -90.07), "Lafayette LA": (30.22, -92.02), "Dallas TX": (32.78, -96.8),
          "Tyler TX": (32.35, -95.3), "College Station TX": (30.63, -96.33), "Houston TX": (29.76, -95.37), "Pensacola FL": (30.42, -87.22),
          "Tallahassee FL": (30.44, -84.28), "Jacksonville FL": (30.33, -81.66), "Gainesville FL": (29.65, -82.32), "Orlando FL": (28.54, -81.38),
          "Tampa FL": (27.95, -82.46), "Miami FL": (25.76, -80.19)}


def window(key: str) -> tuple[int, str]:
    if key == "garlic_mustard":
        return 56061, "07-15"
    import export_species_bundles as us
    return us.SPECS[key][3], us.SPECS[key][5]


def fetch():
    sys.path.insert(0, "label_flowers")
    from scale_lists import paged, row
    from species_explorer import species_list
    OUT.mkdir(exist_ok=True)
    for s in species_list():
        key = s["event"].species
        f = OUT / f"{key}.csv"
        if not f.exists():
            rows = [row(o) for o in paged({"taxon_id": window(key)[0], "term_id": 12, "term_value_id": 13, "quality_grade": "research,needs_id",
                                           "photos": "true", "d1": "2017-01-01", "d2": "2025-12-31", **BOX})]
            pd.DataFrame([r for r in rows if r], columns=["id", "observed_on", "lat", "lng"]).to_csv(f, index=False)
            print(key, len(rows), flush=True)


def onsets(key: str) -> pd.DataFrame:
    d, end, rows = pd.read_csv(OUT / f"{key}.csv", parse_dates=["observed_on"]), window(key)[1], []
    for city, (lat, lon) in CITIES.items():
        a = np.sin(np.radians(d.lat - lat) / 2) ** 2 + np.cos(np.radians(lat)) * np.cos(np.radians(d.lat)) * np.sin(np.radians(d.lng - lon) / 2) ** 2
        near = d[2 * 6371 * np.arcsin(np.sqrt(a)) <= 50]
        if len(near) < 10:
            continue
        counts = near.groupby("observed_on").size()
        counts = counts.reindex(pd.date_range("2017-01-01", "2025-12-31"), fill_value=0)
        for season, r in observed_onsets(counts, q=0.05, window_end=end, min_obs=10, max_gap_days=spf.STRAY_GAP_DAYS).iterrows():
            if r.onset.day_of_year > 7:  # as in the fits: already flowering on 1 January is not a first date
                rows.append({"site": city, "lat": lat, "lon": lon, "season": int(season), "onset": r.onset})
    return pd.DataFrame(rows, columns=["site", "lat", "lon", "season", "onset"])


def verdicts() -> dict[str, tuple[bool, float, bool]]:
    """By species: keeps its estimates south of 35 N, the error to give them, and whether that rests on its own site-years."""
    d = pd.read_csv(cp.OUT / "south_check.csv").dropna(subset=["error"])
    ok = lambda e: bool(len(e) >= 5 and rf.rmse(e) <= 15 and abs(e.mean()) <= 7)  # noqa: E731
    n = d.groupby("key").size()
    few = d[d.key.isin(n.index[n < 5])]
    from species_explorer import species_list
    out = {}
    for s in species_list():
        own, group = d.error[d.key == s["event"].species], few.error[few.broad == s["broad"]]
        e = own if len(own) >= 5 else group
        out[s["event"].species] = (ok(e), rf.rmse(e), len(own) >= 5)
    return out


def main():
    from species_explorer import species_list
    rows = []
    for s in species_list():
        e = s["event"]
        for r in onsets(e.species).itertuples():
            p = rf.predict(rf.cum_dd(r.lat, r.lon, float(e.base), e.start), r.season, e.threshold)
            rows.append({"key": e.species, "broad": s["broad"], "site": r.site, "lat": r.lat, "season": r.season, "onset": r.onset,
                         "edge": s["onsets"].lat.min(), "start": e.start, "error": (p - r.onset).days if pd.notna(p) else np.nan})
    d = pd.DataFrame(rows)
    d.to_csv(cp.OUT / "south_check.csv", index=False)
    score = lambda g: pd.Series({"site_years": len(g), "sites": g.site.nunique(), "bias": g.error.mean(), "rmse": rf.rmse(g.error)})  # noqa: E731
    t = d.groupby(["broad", "key"]).apply(score, include_groups=False).round(1)
    t["keeps"] = np.where(t.site_years < 5, "pooled", np.where((t.rmse <= 15) & (t.bias.abs() <= 7), "yes", "no"))
    print(t.to_string())
    print("\npooled over species with fewer than five:")
    few = d[d.key.isin(t.index[t.site_years < 5].get_level_values("key"))]
    print(few.groupby("broad").apply(score, include_groups=False).round(1).to_string() if len(few) else "none")
    print("\nall:")
    print(d.groupby("broad").apply(score, include_groups=False).round(1).to_string())


if __name__ == "__main__":
    fetch() if sys.argv[1:] == ["fetch"] else main()
