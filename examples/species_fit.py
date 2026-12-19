"""Range-wide first-flowering thresholds for many invasive plants, with an acceptance test.

For each species, the same method as range_fit.py (garlic mustard):
- onsets: 5th percentile of the year's iNaturalist photos annotated "flowers" (research +
  needs-ID) within 50 km of the range_fit sites (West excluded), 2017-2025, >= 10 photos;
- weather: Daymet at each site; simple degree-days;
- scan: start date (1 Jan, 1 Feb, 1 Mar, 1 Apr) x base (32-50 F), one threshold per config;
- scores: leave-one-year-out (LOYO) and leave-one-region-out (LORO) RMSE, against each
  site's own mean onset day in its other years (local calendar);
- confirmation: Nature's Notebook "Open flowers" onsets (prior "no" within 14 days) with the
  chosen config, where there are enough;
- forecast calibration (accepted species): model error that gives ~80 % coverage of
  10-90 % ranges for forecasts made 15 Mar / 1 Apr / 15 Apr.

A species is accepted when it has >= 30 site-years over >= 5 seasons, its best LOYO RMSE is
below the local calendar's, and its LORO RMSE is within 1.5 days of its LOYO RMSE.

Run:  cd examples && ../.venv/bin/python species_fit.py            # all species
      ../.venv/bin/python species_fit.py wild_parsnip purple_loosestrife
Writes examples/output/species_fit_summary.csv and species_fit/<key>_scan.csv.
"""

from __future__ import annotations

import sys

import numpy as np
import pandas as pd

import calibrate_plants as cp
import phenocast as pc
import range_fit as rf
from phenocast.sources import inaturalist, npn
from phenocast.validate import observed_onsets

# key, common name, scientific name, iNaturalist id (registry), Nature's Notebook id, window end
SPECIES = [
    ("callery_pear", "Callery pear", "Pyrus calleryana", 119793, 1632, "06-30"),
    ("amur_honeysuckle", "Amur honeysuckle", "Lonicera maackii", 82342, 1246, "07-15"),
    ("tatarian_honeysuckle", "Tatarian honeysuckle", "Lonicera tatarica", 77836, 770, "07-15"),
    ("autumn_olive", "Autumn olive", "Elaeagnus umbellata", 64697, 1857, "07-15"),
    ("japanese_barberry", "Japanese barberry", "Berberis thunbergii", 58727, 1438, "07-15"),
    ("dames_rocket", "Dame's rocket", "Hesperis matronalis", 47697, 1742, "07-31"),
    ("multiflora_rose", "Multiflora rose", "Rosa multiflora", 78882, 1248, "07-31"),
    ("oriental_bittersweet", "Oriental bittersweet", "Celastrus orbiculatus", 64540, 1854, "07-31"),
    ("leafy_spurge", "Leafy spurge", "Euphorbia esula", 162821, 163, "08-31"),
    ("yellow_flag_iris", "Yellow flag iris", "Iris pseudacorus", 47779, None, "08-31"),
    ("japanese_honeysuckle", "Japanese honeysuckle", "Lonicera japonica", 77835, 1247, "08-31"),
    ("tree_of_heaven", "Tree of heaven", "Ailanthus altissima", 57278, 1719, "08-31"),
    ("wild_parsnip", "Wild parsnip", "Pastinaca sativa", 59778, 1827, "09-30"),
    ("musk_thistle", "Musk thistle", "Carduus nutans", 76007, 1726, "09-30"),
    ("canada_thistle", "Canada thistle", "Cirsium arvense", 60132, 156, "09-30"),
    ("crown_vetch", "Crown vetch", "Securigera varia", 127186, None, "09-30"),
    ("spotted_knapweed", "Spotted knapweed", "Centaurea stoebe", 76214, 155, "10-15"),
    ("purple_loosestrife", "Purple loosestrife", "Lythrum salicaria", 61321, 172, "10-15"),
    ("common_teasel", "Common teasel", "Dipsacus fullonum", 56002, None, "10-15"),
    ("common_tansy", "Common tansy", "Tanacetum vulgare", 55971, 2183, "10-15"),
]
STARTS = ("01-01", "02-01", "03-01", "04-01")
BASES = (32, 35, 38, 41, 44, 47, 50)
MIN_SITE_YEARS, MIN_SEASONS, LORO_SLACK = 30, 5, 1.5
OUT = cp.OUT / "species_fit"


def inat_onsets(inat_id: int, window_end: str) -> pd.DataFrame:
    rows = []
    for name, (lat, lon, region) in rf.SITES.items():
        if region == "West":
            continue
        counts = inaturalist.daily_counts(inat_id, lat=lat, lng=lon, radius_km=rf.RADIUS_KM, start=f"{rf.YEARS[0]}-01-01",
                                          end="2026-12-10", annotation="flowers", quality_grade="research,needs_id",
                                          cache_dir=cp.CACHE)
        for season, r in observed_onsets(counts, q=0.05, window_end=window_end, min_obs=10).iterrows():
            if rf.YEARS[0] <= season <= rf.YEARS[1]:
                rows.append({"site": name, "lat": lat, "lon": lon, "region": region, "season": int(season),
                             "onset": r.onset})
    return pd.DataFrame(rows)


def npn_onsets(npn_id: int) -> pd.DataFrame:
    records = npn.individual_phenometrics([npn_id], f"{rf.YEARS[0]}-01-01", f"{rf.YEARS[1]}-12-31", cache_dir=cp.CACHE)
    if records.empty:
        return pd.DataFrame()
    spring = records[records["first_yes"].dt.month <= 9]
    on = npn.site_onsets(spring, "Open flowers", max_prior_no_days=14)
    if on.empty:
        return on
    state = records.drop_duplicates("site_id").set_index("site_id")["state"]
    rows = []
    for r in on.itertuples():
        region = rf.STATE_REGION.get(state.get(r.site_id))
        if region and region != "West" and rf.YEARS[0] <= r.season <= rf.YEARS[1]:
            key, la, lo = cp.cell_key(r.latitude, r.longitude)
            rows.append({"site": key, "lat": la, "lon": lo, "region": region, "season": int(r.season), "onset": r.onset})
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    df = df.groupby(["site", "season"], as_index=False).agg(lat=("lat", "first"), lon=("lon", "first"),
                                                              region=("region", "first"), onset=("onset", "median"))
    df["onset"] = pd.to_datetime(df["onset"]).dt.normalize()
    return df


def evaluate(d0: pd.DataFrame, start: str, base: float, loro: bool = True) -> dict:
    if (d0.onset.dt.strftime("%m-%d") <= start).any():  # some plants flowered before this count would start
        return {"start": start, "base_F": base, "usable": 0, "threshold": np.nan, "loyo": np.nan, "loro": np.nan, "lat_r": np.nan}
    d, cums = rf.add_weather(d0, base, start)
    if len(d) < len(d0):  # an onset before the count starts cannot be fitted with this start
        return {"start": start, "base_F": base, "usable": len(d), "threshold": np.nan, "loyo": np.nan, "loro": np.nan, "lat_r": np.nan}
    loyo = rf.score(d, cums, "single", "season")
    out = {"start": start, "base_F": base, "usable": len(d), "threshold": round(float(d.dd_at_onset.mean()), 1),
           "loyo": round(rf.rmse(loyo), 2), "lat_r": round(float(np.corrcoef(d.lat, d.dd_at_onset)[0, 1]), 2),
           "bias": round(float(loyo.mean()), 2)}
    out["loro"] = round(rf.rmse(rf.score(d, cums, "single", "region")), 2) if loro else np.nan
    return out


def fit_species(spec) -> dict:
    key, common, sci, inat_id, npn_id, window_end = spec
    d0 = inat_onsets(inat_id, window_end)
    row = {"key": key, "common_name": common, "scientific_name": sci, "inaturalist_taxon_id": inat_id,
           "npn_species_id": npn_id, "window_end": window_end, "site_years": len(d0),
           "sites": d0.site.nunique() if len(d0) else 0, "seasons": d0.season.nunique() if len(d0) else 0}
    if len(d0) < 15 or row["seasons"] < 3:
        row["verdict"] = "too little data"
        print(f"{common}: {len(d0)} site-years, too little data")
        return row
    d0.to_csv(OUT / f"{key}_onsets.csv", index=False)
    row["calendar_rmse"] = round(rf.rmse(rf.local_calendar(d0)), 2)
    scan = pd.DataFrame([evaluate(d0, s, b, loro=False) for s in STARTS for b in BASES])
    best = scan.dropna(subset=["loyo"]).sort_values(["loyo", "lat_r"], key=lambda c: c.abs() if c.name == "lat_r" else c).iloc[0]
    final = evaluate(d0, best.start, float(best.base_F), loro=True)
    near = scan[scan.loyo <= best.loyo + 0.5]
    scan.to_csv(OUT / f"{key}_scan.csv", index=False)
    row.update({"start": final["start"], "base_F": final["base_F"], "threshold": final["threshold"],
                "loyo_rmse": final["loyo"], "loro_rmse": final["loro"], "lat_r": final["lat_r"], "bias": final["bias"],
                "near_starts": ",".join(sorted(near.start.unique())), "near_bases": f"{near.base_F.min():.0f}-{near.base_F.max():.0f}",
                "median_onset": (pd.Timestamp("2025-01-01") + pd.Timedelta(days=int(d0.onset.dt.day_of_year.median()) - 1)).strftime("%d %b")})
    if npn_id:
        n0 = npn_onsets(npn_id)
        if len(n0) >= 10 and n0.season.nunique() >= 3:
            ev = evaluate(n0, final["start"], final["base_F"], loro=False)
            row.update({"npn_site_years": len(n0), "npn_loyo_rmse": ev["loyo"], "npn_threshold": ev["threshold"],
                        "npn_calendar_rmse": round(rf.rmse(rf.local_calendar(n0)), 2)})
        else:
            row["npn_site_years"] = len(n0)
    ok = (row["site_years"] >= MIN_SITE_YEARS and row["seasons"] >= MIN_SEASONS
          and row["loyo_rmse"] < row["calendar_rmse"] and row["loro_rmse"] <= row["loyo_rmse"] + LORO_SLACK)
    row["verdict"] = "accepted" if ok else "rejected"
    if ok:
        sk = rf.forecast_skill(d0, final["start"], sds=(0, 3, 4, 5, 6, 7), base=final["base_F"])
        cov = {sd: float(sk[f"in_{sd}"].mean()) for sd in (0, 3, 4, 5, 6, 7)}
        sd = min(cov, key=lambda s: abs(cov[s] - 0.8) + (0.01 if cov[s] < 0.8 else 0))
        row.update({"forecast_n": len(sk), "forecast_rmse": round(rf.rmse(sk.err), 2), "model_sd_days": sd,
                    "coverage_at_sd": round(cov[sd], 2)})
    print(f"{common}: {row['site_years']} site-years; best from {row['start']} base {row['base_F']:.0f} F, "
          f"{row['threshold']:.0f} F-days; LOYO {row['loyo_rmse']} d, LORO {row['loro_rmse']} d vs calendar "
          f"{row['calendar_rmse']} d (lat r {row['lat_r']}) -> {row['verdict']}")
    return row


def main(keys):
    OUT.mkdir(parents=True, exist_ok=True)
    todo = [s for s in SPECIES if not keys or s[0] in keys]
    rows = []
    for spec in todo:
        try:
            rows.append(fit_species(spec))
        except Exception as e:  # one species' failure should not stop the batch
            print(f"{spec[1]}: failed ({type(e).__name__}: {str(e)[:120]})")
            rows.append({"key": spec[0], "common_name": spec[1], "scientific_name": spec[2], "verdict": f"failed: {e}"[:200]})
    summary = pd.DataFrame(rows)
    file = cp.OUT / "species_fit_summary.csv"
    if keys and file.exists():  # merge with earlier results
        old = pd.read_csv(file)
        summary = pd.concat([old[~old.key.isin(summary.key)], summary], ignore_index=True)
    summary.to_csv(file, index=False)
    cols = ["common_name", "site_years", "seasons", "start", "base_F", "threshold", "loyo_rmse", "loro_rmse",
            "calendar_rmse", "lat_r", "npn_loyo_rmse", "npn_calendar_rmse", "model_sd_days", "verdict"]
    pd.set_option("display.width", 220, "display.max_columns", 30)
    print("\n" + summary[[c for c in cols if c in summary]].to_string(index=False))


if __name__ == "__main__":
    main(set(sys.argv[1:]))
