"""Fit degree-day thresholds for invasive plants from two independent sources.

- iNaturalist: research-grade and needs-ID photos annotated "flowers" or "fruits" within
  50 km of 21 Upper Midwest cities; onset = date of the 5th percentile of the year's
  annotated photos (sites need >= 10 a year).
- USA-NPN Nature's Notebook: marked plants checked repeatedly; onset = each plant's
  first "yes", kept only if a "no" was recorded at most 14 days earlier; median per site.

Both are fitted on their own and together. If two independent sources give similar
thresholds, that is evidence the threshold describes the plant rather than the
quirks of one dataset. Scores are leave-one-YEAR-out: a year is never predicted from
other sites in the same year.

Run:  .venv/bin/python examples/calibrate_plants.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from phenocast.sources import inaturalist, npn, openmeteo
from phenocast.validate import fit_thermal_time, observed_onsets, skill
from validate_inat import wifdn_months, wifdn_scores

HERE = Path(__file__).parent
OUT = HERE / "output"
CACHE = OUT / "cache"
START, END = "2017-01-01", "2026-12-10"
RADIUS_KM = 50
# drop early strays: records more than this many days ahead of the rest (as in west_fit.py)
STRAY_GAP_DAYS = 21
GRADES = "research,needs_id"
STATES = ["WI", "MN", "IL", "MI", "IA", "IN", "OH"]
BASES = range(20, 53, 2)
REPORT_BASE = 32  # for comparing thresholds across sources at a common base

CITIES = {
    "Madison WI": (43.07, -89.40), "Milwaukee WI": (43.04, -87.91), "Green Bay WI": (44.51, -88.01),
    "La Crosse WI": (43.80, -91.24), "Eau Claire WI": (44.81, -91.50), "Wausau WI": (44.96, -89.63),
    "Minneapolis MN": (44.98, -93.27), "Rochester MN": (44.02, -92.46), "Duluth MN": (46.79, -92.10),
    "Chicago IL": (41.88, -87.63), "Rockford IL": (42.27, -89.09), "Peoria IL": (40.69, -89.59),
    "Des Moines IA": (41.59, -93.62), "Iowa City IA": (41.66, -91.53),
    "Ann Arbor MI": (42.28, -83.74), "Grand Rapids MI": (42.96, -85.67), "Lansing MI": (42.73, -84.56),
    "Indianapolis IN": (39.77, -86.16), "Fort Wayne IN": (41.08, -85.14),
    "Columbus OH": (39.96, -83.00), "Cleveland OH": (41.50, -81.69),
}

STAGES = [
    # label, scientific, iNat id (registry), iNat annotation, window end, NPN id, NPN phenophase, WIFDN stage
    ("garlic mustard / flowering", "Alliaria petiolata", 56061, "flowers", "07-15", 308, "Open flowers", "flowers present"),
    ("garlic mustard / fruiting", "Alliaria petiolata", 56061, "fruits", "08-31", 308, "Fruits", "mature fruits or seeds present"),
    ("wild parsnip / flowering", "Pastinaca sativa", 59778, "flowers", "08-31", 1827, "Open flowers", "flowers present"),
    ("Canada thistle / flowering", "Cirsium arvense", 60132, "flowers", "08-31", 156, "Open flowers", "flowers present"),
    ("spotted knapweed / flowering", "Centaurea stoebe", 76214, "flowers", "09-30", 155, "Open flowers", "flowers present"),
    ("purple loosestrife / flowering", "Lythrum salicaria", 61321, "flowers", "09-30", 172, "Open flowers", "flowers present"),
]


def weather(key: str, lat: float, lon: float):
    file = CACHE / f"weather_{key.replace(' ', '_').replace(':', '_')}.csv"
    if not file.exists():
        ds = openmeteo.fetch_history(lat, lon, START, END, units="F")
        ds.to_dataframe()[["tmin", "tmax"]].to_csv(file)
    df = pd.read_csv(file, index_col=0, parse_dates=True)
    return df["tmin"], df["tmax"]


def cell_key(lat: float, lon: float) -> tuple[str, float, float]:
    """Snap a point to a 0.25° cell so nearby NPN sites share one weather download."""
    la, lo = round(lat * 4) / 4, round(lon * 4) / 4
    return f"cell {la:+.2f} {lo:+.2f}", la, lo


def inat_onsets(taxon, annotation, window_end) -> pd.DataFrame:
    rows = []
    for city, (lat, lon) in CITIES.items():
        counts = inaturalist.daily_counts(taxon, lat=lat, lng=lon, radius_km=RADIUS_KM, start=START, end=END,
                                          annotation=annotation, quality_grade=GRADES, cache_dir=CACHE)
        for season, r in observed_onsets(counts, q=0.05, window_end=window_end, min_obs=10, max_gap_days=STRAY_GAP_DAYS).iterrows():
            rows.append({"site": city, "season": int(season), "onset": r.onset, "source": "iNaturalist",
                         "lat": lat, "lon": lon, "wisconsin": city.endswith(" WI")})
    return pd.DataFrame(rows)


def npn_onsets(species_id, phenophase) -> pd.DataFrame:
    records = npn.individual_phenometrics([species_id], START, END, states=STATES, cache_dir=CACHE)
    if records.empty:
        return pd.DataFrame()
    df = npn.site_onsets(records, phenophase, max_prior_no_days=14)
    state = records.drop_duplicates("site_id").set_index("site_id")["state"]
    df["wisconsin"] = df["site_id"].map(state).eq("WI")
    df["source"] = "Nature's Notebook"
    df = df.rename(columns={"latitude": "lat", "longitude": "lon"})
    return df[(df.season >= 2017) & (df.onset <= pd.Timestamp(END))]


def threshold_at(fit, base):
    row = fit.scan.loc[fit.scan.base == base]
    return float(row.threshold.iloc[0]) if len(row) else np.nan


def run_fit(observed: pd.DataFrame, wx: dict):
    if len(observed) < 6 or observed.season.nunique() < 3:
        return None
    sites = {k: wx[k] for k in observed.site.unique()}
    return fit_thermal_time(sites, observed[["site", "season", "onset"]], bases=BASES, units="F",
                            method="simple", holdout="season")


def main():
    CACHE.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 220, "display.max_columns", 30)
    summary, details = [], []
    for label, scientific, inat_id, annotation, window_end, npn_id, phenophase, wifdn_stage in STAGES:
        obs_i = inat_onsets(inat_id, annotation, window_end)
        obs_n = npn_onsets(npn_id, phenophase)
        wx = {}
        for city in obs_i.site.unique() if len(obs_i) else []:
            wx[city] = weather(city, *CITIES[city])
        if len(obs_n):
            keys = [cell_key(r.lat, r.lon) for r in obs_n.itertuples()]
            obs_n = obs_n.assign(site=[k[0] for k in keys])
            for key, la, lo in set(keys):
                wx[key] = weather(key, la, lo)
            # several NPN sites can share a cell: keep the median onset per cell-year
            obs_n = (obs_n.groupby(["site", "season"], as_index=False)
                     .agg(onset=("onset", "median"), wisconsin=("wisconsin", "max"), source=("source", "first")))
        both = pd.concat([obs_i, obs_n], ignore_index=True)

        print(f"\n{label}: iNaturalist {len(obs_i)} site-years, Nature's Notebook {len(obs_n)} site-years")
        for name, data in [("iNaturalist", obs_i), ("Nature's Notebook", obs_n), ("combined", both)]:
            fit = run_fit(data, wx) if len(data) else None
            if fit is None:
                print(f"  {name:18s} too few site-years / seasons to fit")
                continue
            bases = fit.plausible_bases()
            cal = fit.skill.baseline_rmse_days
            row = {
                "stage": label, "data": name, "site_years": len(data), "seasons": data.season.nunique(),
                "best_base_F": fit.base, "plausible_bases_F": f"{min(bases)}–{max(bases)}",
                "threshold_at_best": round(fit.threshold), f"threshold_at_{REPORT_BASE}F": round(threshold_at(fit, REPORT_BASE)),
                "loyo_rmse_days": round(fit.loo_rmse_days, 1), "calendar_loyo_rmse_days": round(cal, 1),
                "beats_calendar": fit.loo_rmse_days < cal, "r": round(fit.skill.r, 2),
            }
            if name == "combined":
                t = fit.table.assign(source=data.source.values)
                by_src = t.groupby("source")["error_days"].mean()
                row["source_offset_days"] = round(by_src.get("Nature's Notebook", np.nan) - by_src.get("iNaturalist", np.nan), 1)
                wi = data.assign(predicted=fit.table.predicted.values)[data.wisconsin.astype(bool).values]
                if len(wi):
                    row.update({k: round(v, 2) for k, v in wifdn_scores(wi, wifdn_months("Plants", scientific, wifdn_stage)).items()})
                    row["phenocast_rmse_wi"] = round(float(np.sqrt(((wi.predicted - wi.onset).dt.days ** 2).mean())), 1)
                details.append(t.assign(stage=label))
            summary.append(row)
            print(f"  {name:18s} n={len(data):3d}  base {fit.base} ({min(bases)}–{max(bases)})  "
                  f"threshold@{REPORT_BASE}F {threshold_at(fit, REPORT_BASE):6.0f}  "
                  f"LOYO RMSE {fit.loo_rmse_days:4.1f} d vs calendar {cal:4.1f} d")

    out = pd.DataFrame(summary)
    out.to_csv(OUT / "calibration_plants_summary.csv", index=False)
    if details:
        pd.concat(details).to_csv(OUT / "calibration_plants_detail.csv", index=False)
    print("\n" + out.to_string(index=False))
    print("\nObservations: iNaturalist; USA National Phenology Network, Nature's Notebook (accessed 2026-12-19). "
          "Weather: Open-Meteo.com (CC BY 4.0). Benchmark: WIFDN calendar (local cache, not redistributed).")


if __name__ == "__main__":
    main()
