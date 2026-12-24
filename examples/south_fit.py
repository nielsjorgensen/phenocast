"""First-flowering models for plants that matter in the South, fitted on people's flowering tags only.

The species are chosen by how many southern counties have them on record, not by how many states regulate them (several
southern states only regulate weed seed). The site network is the dense eastern one plus the southern cities of south_check.py that lie at least
70 km from it, as two new regions. Everything else is as in species_fit.py: the same first-flowering rule, scan, cross-validation and
acceptance rule (30 site-years over 5 seasons, better than each site's usual date, regions left out within 1.5 days of years left out).
Those that fail are scored for typical dates: 20 site-years over 5 seasons, regions left out within 15 days and no worse than a
latitude line by more than half a day.

Accepted species are then tested on spring 2026, which no fit has used, with the marks of spring_2026_test.py. The forecast date, four weeks before
the median date in the fit and three later, was set before any 2026 photo was fetched; no 2026 record is left out by hand.

Run:  cd examples && ../.venv/bin/python south_fit.py        # reads output/south_fit/tags/<key>.csv
      cd examples && ../.venv/bin/python south_fit.py 2026 LISI ORUM
"""

from __future__ import annotations

import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

import calibrate_plants as cp
import range_fit as rf
import south_check as sc
import species_fit as spf
from phenocast.validate import observed_onsets

OUT = cp.OUT / "south_fit"
# key: common name, scientific name, last day of the window for first flowers
SPECIES = {
    "LISI": ("Chinese privet", "Ligustrum sinense", "07-15"), "ORUM": ("Star-of-Bethlehem", "Ornithogalum umbellatum", "06-30"),
    "MEAZ": ("Chinaberry", "Melia azedarach", "06-30"), "PATO2": ("Princess tree", "Paulownia tomentosa", "06-30"),
    "CLTE4": ("Sweet autumn clematis", "Clematis terniflora", "11-15"), "TOAR": ("Spreading hedge parsley", "Torilis arvensis", "07-31"),
    "TRSE6": ("Chinese tallow", "Triadica sebifera", "07-31"), "NADO": ("Nandina", "Nandina domestica", "07-31"),
}
# Records left out after looking at the photos. Every first photo of a site-year more than 21 days ahead of the second was listed (nine, in three
# species); four had openly licensed photos and were viewed. One was wrong: a privet dated 2 March whose flowering photo is from another season.
EXCLUDE = {150085156}
INAT = {'LISI': 128769, 'ORUM': 56137}
GULF = {"AL", "MS", "LA", "AR", "TX"}


def km(lat, lon, lat2, lon2):
    a = np.sin(np.radians(lat2 - lat) / 2) ** 2 + np.cos(np.radians(lat)) * np.cos(np.radians(lat2)) * np.sin(np.radians(lon2 - lon) / 2) ** 2
    return 2 * 6371 * np.arcsin(np.sqrt(a))


def network() -> dict:
    out = dict(spf.sites("dense"))
    for city, (lat, lon) in sc.CITIES.items():
        if min(km(lat, lon, a, b) for a, b, _ in out.values()) >= 70:
            out[city] = (lat, lon, "Gulf South" if city[-2:] in GULF else "Atlantic South")
    return out


def onsets(key: str, last: int = 2025) -> pd.DataFrame:
    files = [OUT / "tags" / f"{key}.csv"] + ([OUT / "tags" / f"{key}_2026.csv"] if last == 2026 else [])
    d, rows = pd.concat([pd.read_csv(f, parse_dates=["observed_on"]) for f in files]).drop_duplicates("id"), []
    d = d[~d.id.isin(EXCLUDE)]
    for site, (lat, lon, region) in network().items():
        near = d[km(lat, lon, d.lat, d.lng) <= rf.RADIUS_KM]
        if len(near) < 10:
            continue
        counts = near.groupby("observed_on").size().reindex(pd.date_range("2017-01-01", f"{last}-12-31"), fill_value=0)
        for season, r in observed_onsets(counts, q=0.05, window_end=SPECIES[key][2], min_obs=10, max_gap_days=spf.STRAY_GAP_DAYS).iterrows():
            if r.onset.day_of_year > 7:
                rows.append({"site": site, "lat": lat, "lon": lon, "region": region, "season": int(season), "onset": r.onset, "n_obs": int(r.n_obs)})
    return pd.DataFrame(rows, columns=["site", "lat", "lon", "region", "season", "onset", "n_obs"])


def latitude_line(d: pd.DataFrame) -> float:
    err = []
    for region, test in d.groupby("region"):
        train = d[d.region != region]
        b, a = np.polyfit(train.lat, train.onset.dt.day_of_year, 1)
        err.extend(a + b * test.lat - test.onset.dt.day_of_year)
    return rf.rmse(err)


def fit(key: str) -> dict:
    d = onsets(key)
    south = d.region.isin(["Gulf South", "Atlantic South"])
    row = {"key": key, "name": SPECIES[key][0], "site_years": len(d), "south": int(south.sum()), "sites": d.site.nunique(), "seasons": d.season.nunique()}
    if len(d) < 20 or row["seasons"] < 5 or d.region.nunique() < 2:
        return {**row, "verdict": "too little data"}
    d.to_csv(OUT / f"{key}_onsets.csv", index=False)
    scan = pd.DataFrame([spf.evaluate(d, s, b, loro=False) for s in spf.STARTS for b in spf.BASES])
    scan.to_csv(OUT / f"{key}_scan.csv", index=False)
    best = scan.dropna(subset=["loyo"]).sort_values("loyo").iloc[0]
    f = spf.evaluate(d, best.start, float(best.base_F))
    w, cums = rf.add_weather(d, float(best.base_F), best.start)
    w["error"] = np.asarray(rf.score(w, cums, "single", "region"))
    w.to_csv(OUT / f"{key}_errors.csv", index=False)
    row |= {"start": f["start"], "base": f["base_F"], "threshold": f["threshold"], "loyo": f["loyo"], "loro": f["loro"], "lat_r": f["lat_r"],
            "calendar": round(rf.rmse(rf.local_calendar(d)), 2), "lat_line": round(latitude_line(d), 2)}
    ok = len(d) >= spf.MIN_SITE_YEARS and f["loyo"] < row["calendar"] and f["loro"] <= f["loyo"] + spf.LORO_SLACK
    broad = f["loro"] <= 15 and f["loro"] <= row["lat_line"] + 0.5
    return {**row, "verdict": "accepted" if ok and f["loyo"] <= 10 else "typical dates" if broad else "rejected"}


def test_2026(keys):
    import spring_2026_test as st
    sys.path.insert(0, "label_flowers")
    from scale_lists import paged, row

    fits = pd.read_csv(OUT / "summary.csv").set_index("key")
    for key in keys:
        f = OUT / "tags" / f"{key}_2026.csv"
        if not f.exists():
            got = [row(o) for o in paged({"taxon_id": INAT[key], "term_id": 12, "term_value_id": 13, "quality_grade": "research,needs_id", "photos": "true",
                                          "d1": "2026-01-01", "d2": "2026-12-10", "swlat": 24, "swlng": -97, "nelat": 47, "nelng": -66})]
            pd.DataFrame([g for g in got if g], columns=["id", "observed_on", "lat", "lng"]).to_csv(f, index=False)
        d, fit = pd.read_csv(OUT / f"{key}_onsets.csv", parse_dates=["onset"]), fits.loc[key]
        sds = (0, 3, 4, 5, 6, 7)
        sk = rf.forecast_skill(d, fit.start, sds=sds, base=float(fit.base))
        cover = {s: float(sk[f"in_{s}"].mean()) for s in sds}
        sd = min(cover, key=lambda s: abs(cover[s] - 0.8) + (0.01 if cover[s] < 0.8 else 0))  # as in species_fit.py
        ahead = pd.Timestamp("2026-01-01") + pd.Timedelta(days=int(d.onset.dt.day_of_year.median()) - 1 - 28)
        st.run(key, {"fit": pd.Series({"base_F": fit.base, "threshold": fit.threshold, "start": fit.start, "model_sd_days": sd}), "fitted": d,
                     "every": onsets(key, 2026).rename(columns={"site": "city", "n_obs": "n"}), "name": SPECIES[key][0],
                     "dates": (ahead.strftime("%m-%d"), (ahead + pd.Timedelta(days=21)).strftime("%m-%d"))})


def main(keys):
    with ProcessPoolExecutor(4) as ex:
        t = pd.DataFrame(ex.map(fit, keys))
    t.to_csv(OUT / "summary.csv", index=False)
    print(t.to_string(index=False))


if __name__ == "__main__":
    test_2026(sys.argv[2:]) if sys.argv[1:2] == ["2026"] else main(sys.argv[1:] or list(SPECIES))
