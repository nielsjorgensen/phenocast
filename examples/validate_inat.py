"""Validate published insect thresholds against iNaturalist.

Apply USA-NPN thresholds at several sites and compare the model's date each year with
the observed onset of that life stage on iNaturalist. (Plant thresholds are fitted in
calibrate_plants.py, which reuses the WIFDN helpers defined here.)

Every result is scored against two static benchmarks:
- calendar: the average onset day of the *other* site-years (leave-one-out). This is
  the best any fixed calendar date could do on these data.
- WIFDN: the Wisconsin First Detector Network's Invasive Species Calendar, read as
  "the stage starts mid-way through (the 15th of) the first month it is listed as dominant"
  (Wisconsin sites only; statewide by design). Also reported: how often the observed
  onset falls in a month the calendar lists for that stage.

WIFDN data are fetched from Tableau Public into a local cache for benchmarking only
and are not redistributed.

Run:  .venv/bin/python examples/validate_inat.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

import phenocast as pc
from phenocast.sources import inaturalist, openmeteo
from phenocast.validate import observed_onsets, skill

HERE = Path(__file__).parent
OUT = HERE / "output"
CACHE = OUT / "cache"
YEARS = (2017, 2026)
RADIUS_KM = 40
MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]

SITES = {
    # name: (lat, lon, in Wisconsin?)
    "Philadelphia PA": (39.95, -75.17, False),
    "Allentown PA": (40.60, -75.49, False),
    "Harrisburg PA": (40.27, -76.88, False),
    "New York NY": (40.73, -73.99, False),
    "Columbus OH": (39.96, -83.00, False),
    "Detroit MI": (42.33, -83.05, False),
    "Chicago IL": (41.88, -87.63, False),
    "Minneapolis MN": (44.98, -93.27, False),
    "Boston MA": (42.36, -71.06, False),
    "Madison WI": (43.07, -89.40, True),
    "Milwaukee WI": (43.04, -87.91, True),
    "Green Bay WI": (44.51, -88.01, True),
    "La Crosse WI": (43.80, -91.24, True),
}

INSECTS = [
    # catalogue species, stage, iNat taxon, iNat annotation, window end, sites, WIFDN stage
    ("spotted_lanternfly", "egg_hatch", 324726, "nymph", "08-15",
     ["Philadelphia PA", "Allentown PA", "Harrisburg PA", "New York NY"], "juvenile"),
    ("japanese_beetle", "adult_emergence", 67760, "adult", "09-30",
     ["Philadelphia PA", "Columbus OH", "Chicago IL", "Boston MA", "Madison WI", "Milwaukee WI"], None),
    ("spongy_moth", "caterpillar_emergence", 47802, "larva", "07-31",
     ["Boston MA", "Detroit MI", "Madison WI", "Milwaukee WI", "Green Bay WI"], "juvenile"),
    ("emerald_ash_borer", "adult_emergence", 70057, "adult", "08-31",
     ["Detroit MI", "Columbus OH", "Chicago IL", "Minneapolis MN", "Madison WI", "Milwaukee WI"], "adult"),
]
WIFDN_INSECT_NAMES = {
    "spotted_lanternfly": "Lycorma delicatula",
    "spongy_moth": "Lymantria dispar",
    "emerald_ash_borer": "Agrilus planipennis",
}


Q = 0.05
MIN_OBS = 10
MIN_OBS_OVERRIDE = {"emerald_ash_borer": 5}  # adults are rarely photographed


# ----------------------------------------------------------------------- data access


def weather(site: str) -> tuple[pd.Series, pd.Series]:
    file = CACHE / f"weather_{site.replace(' ', '_')}.csv"
    if not file.exists():
        lat, lon, _ = SITES[site]
        ds = openmeteo.fetch_history(lat, lon, f"{YEARS[0]}-01-01", "2026-12-10", units="F")
        ds.to_dataframe()[["tmin", "tmax"]].to_csv(file)
    df = pd.read_csv(file, index_col=0, parse_dates=True)
    return df["tmin"], df["tmax"]


def onsets(site: str, taxon: int, annotation: str, window_end: str, min_obs: int = 10) -> pd.DataFrame:
    lat, lon, _ = SITES[site]
    counts = inaturalist.daily_counts(
        taxon, lat=lat, lng=lon, radius_km=RADIUS_KM, start=f"{YEARS[0]}-01-01",
        end=f"{YEARS[1]}-12-10", annotation=annotation, cache_dir=CACHE,
    )
    return observed_onsets(counts, q=Q, window_end=window_end, min_obs=min_obs)


def wifdn_table(kind: str) -> pd.DataFrame:
    file = CACHE / f"wifdn_{kind}.csv"
    if not file.exists():
        url = f"https://public.tableau.com/views/InvasiveSpeciesCalendar/{kind}.csv?:showVizHome=no"
        pd.read_csv(url).to_csv(file, index=False)
    df = pd.read_csv(file)
    df.columns = [c.strip() for c in df.columns]
    return df.rename(columns={"Common": "Common Name", "Detect": "Detectability", "Mo": "Month",
                              "Scientific": "Scientific Name", "Life": "Phenophase"})


def wifdn_months(kind: str, scientific: str, stage: str) -> list[int]:
    df = wifdn_table(kind)
    rows = df[df["Scientific Name"] == scientific]
    if rows["Common Name"].nunique() > 1:  # e.g. "garlic mustard-flowering year" vs "-rosette"
        rows = rows[rows["Common Name"].str.contains("flowering year")]
    return sorted(MONTHS.index(m) + 1 for m in rows.loc[rows["Phenophase"] == stage, "Month"])


def wifdn_scores(obs: pd.DataFrame, months: list[int]) -> dict:
    """Point error of 'the 15th of the first listed month' and month containment."""
    if not months or obs.empty:
        return {"wifdn_rmse_days": np.nan, "wifdn_bias_days": np.nan, "wifdn_in_months": np.nan}
    first = months[0]
    pred = obs["onset"].map(lambda d: pd.Timestamp(d.year, first, 15))
    err = (pred - obs["onset"]).dt.days
    return {
        "wifdn_rmse_days": float(np.sqrt((err**2).mean())),
        "wifdn_bias_days": float(err.mean()),
        "wifdn_in_months": float(obs["onset"].dt.month.isin(months).mean()),
    }


# ------------------------------------------------------------------------- part 1


def validate_insects() -> tuple[pd.DataFrame, pd.DataFrame]:
    detail, summary = [], []
    for species, stage, taxon, annotation, window_end, sites, wifdn_stage in INSECTS:
        event = pc.catalog.get(species, stage)
        rows = []
        for site in sites:
            obs = onsets(site, taxon, annotation, window_end, MIN_OBS_OVERRIDE.get(species, MIN_OBS))
            if obs.empty:
                continue
            tmin, tmax = weather(site)
            dd = pd.Series(event.degree_days(tmin.to_numpy(), tmax.to_numpy(), units="F"), index=tmin.index)
            model = pc.event_dates(dd, event.threshold, event.start)
            for season, r in obs.iterrows():
                rows.append({"event": event.key, "site": site, "season": season, "onset": r.onset,
                             "n_obs": r.n_obs, "predicted": model.get(season, pd.NaT),
                             "wisconsin": SITES[site][2]})
        df = pd.DataFrame(rows)
        if df.empty:
            print(f"{event.key}: no site-years with enough observations")
            continue
        df["error_days"] = (df["predicted"] - df["onset"]).dt.days
        detail.append(df)
        s = skill(df["predicted"].reset_index(drop=True), df["onset"].reset_index(drop=True),
                  groups=df["season"].reset_index(drop=True)).as_dict()
        row = {"event": event.key, "sites": df.site.nunique(), **s}
        wi = df[df.wisconsin]
        if wifdn_stage and len(wi):
            row.update({"wi_site_years": len(wi)})
            row.update(wifdn_scores(wi, wifdn_months("Invertebrates", WIFDN_INSECT_NAMES[species], wifdn_stage)))
            if len(wi) >= 3:
                row["phenocast_rmse_wi"] = float(np.sqrt((wi["error_days"] ** 2).mean()))
        summary.append(row)
    return pd.concat(detail) if detail else pd.DataFrame(), pd.DataFrame(summary)


def main():
    CACHE.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 200, "display.max_columns", 30)

    print("Published insect thresholds vs iNaturalist onsets (q = 5%)\n")
    insect_detail, insect_summary = validate_insects()
    print(insect_summary.round(2).to_string(index=False))

    insect_detail.to_csv(OUT / "validation_insects_detail.csv", index=False)
    insect_summary.to_csv(OUT / "validation_insects_summary.csv", index=False)
    print(f"\nSaved tables to {OUT}")
    print("Observations: iNaturalist (research grade). Weather: Open-Meteo.com (CC BY 4.0). "
          "Benchmark: WIFDN Wisconsin Invasive Species Calendar (local cache, not redistributed).")


if __name__ == "__main__":
    main()
