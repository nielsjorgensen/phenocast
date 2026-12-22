"""Does one garlic mustard first-flowering threshold hold across its range?

Sites: ~60 metro areas from Tennessee to Quebec, plus a few western outposts, grouped into
regions. Onsets from two independent sources:
- iNaturalist: 5th percentile of the year's photos annotated "flowers" (research + needs-ID)
  within 50 km, up to 15 July; >= 10 photos a year.
- USA-NPN Nature's Notebook (US only): first "yes" for Open flowers with a "no" at most 14
  days before; median plant per 0.25 degree cell.
Weather: Daymet V4 (1 km, North America) 2017-2025 at each site; simple degree-days, base
32 F, from 1 January.

Models for the threshold (cumulative degree-days at onset):
- single:   one number everywhere
- latitude: a + b * (latitude - 42)
- regional: one number per region (cannot transfer to a new region)

Scoring:
- leave-one-year-out (LOYO): refit without any site in the year predicted;
- leave-one-region-out (LORO): refit without the whole region predicted (transfer test);
- benchmark: the same site's mean onset day in its other years (a local calendar).

Run:  cd examples && ../.venv/bin/python range_fit.py
"""

from __future__ import annotations

import numpy as np
import pandas as pd

import calibrate_plants as cp
import phenocast as pc
from phenocast.sources import daymet, inaturalist, npn
from phenocast.validate import observed_onsets

YEARS = (2017, 2025)
BASE = 32.0
RADIUS_KM = 50
# drop early strays: records more than this many days ahead of the rest (as in west_fit.py)
STRAY_GAP_DAYS = 21

# name: (lat, lon, region)
SITES = {
    # Upper Midwest
    "Madison WI": (43.07, -89.40, "Upper Midwest"), "Milwaukee WI": (43.04, -87.91, "Upper Midwest"),
    "Minneapolis MN": (44.98, -93.27, "Upper Midwest"), "Chicago IL": (41.88, -87.63, "Upper Midwest"),
    "Ann Arbor MI": (42.28, -83.74, "Upper Midwest"), "Grand Rapids MI": (42.96, -85.67, "Upper Midwest"),
    "Green Bay WI": (44.51, -88.01, "Upper Midwest"), "Duluth MN": (46.79, -92.10, "Upper Midwest"),
    "Traverse City MI": (44.76, -85.62, "Upper Midwest"), "Marquette MI": (46.54, -87.40, "Upper Midwest"),
    # Ohio Valley
    "Columbus OH": (39.96, -83.00, "Ohio Valley"), "Cincinnati OH": (39.10, -84.51, "Ohio Valley"),
    "Indianapolis IN": (39.77, -86.16, "Ohio Valley"), "Louisville KY": (38.25, -85.76, "Ohio Valley"),
    "Lexington KY": (38.04, -84.50, "Ohio Valley"), "Cleveland OH": (41.50, -81.69, "Ohio Valley"),
    "Pittsburgh PA": (40.44, -79.99, "Ohio Valley"), "Bloomington IN": (39.17, -86.53, "Ohio Valley"),
    "Evansville IN": (37.97, -87.57, "Ohio Valley"),
    # Southeast and Appalachia
    "Nashville TN": (36.16, -86.78, "Southeast"), "Knoxville TN": (35.96, -83.92, "Southeast"),
    "Asheville NC": (35.60, -82.55, "Southeast"), "Roanoke VA": (37.27, -79.94, "Southeast"),
    "Charlottesville VA": (38.03, -78.48, "Southeast"), "Richmond VA": (37.54, -77.44, "Southeast"),
    "Washington DC": (38.90, -77.04, "Southeast"), "Charleston WV": (38.35, -81.63, "Southeast"),
    "Chattanooga TN": (35.05, -85.31, "Southeast"),
    # Northeast
    "Philadelphia PA": (39.95, -75.17, "Northeast"), "New York NY": (40.73, -73.99, "Northeast"),
    "Albany NY": (42.65, -73.75, "Northeast"), "Syracuse NY": (43.05, -76.15, "Northeast"),
    "Rochester NY": (43.16, -77.61, "Northeast"), "Buffalo NY": (42.89, -78.88, "Northeast"),
    "Boston MA": (42.36, -71.06, "Northeast"), "Hartford CT": (41.76, -72.67, "Northeast"),
    "Burlington VT": (44.48, -73.21, "Northeast"), "Portland ME": (43.66, -70.26, "Northeast"),
    "State College PA": (40.79, -77.86, "Northeast"), "Harrisburg PA": (40.27, -76.88, "Northeast"),
    # Plains
    "St. Louis MO": (38.63, -90.20, "Plains"), "Kansas City MO": (39.10, -94.58, "Plains"),
    "Omaha NE": (41.26, -95.94, "Plains"), "Des Moines IA": (41.59, -93.62, "Plains"),
    "Iowa City IA": (41.66, -91.53, "Plains"), "Columbia MO": (38.95, -92.33, "Plains"),
    "Sioux Falls SD": (43.55, -96.73, "Plains"), "Lincoln NE": (40.81, -96.70, "Plains"),
    # Canada
    "Toronto ON": (43.65, -79.38, "Canada"), "Ottawa ON": (45.42, -75.70, "Canada"),
    "Montreal QC": (45.50, -73.57, "Canada"), "London ON": (42.98, -81.25, "Canada"),
    "Kingston ON": (44.23, -76.49, "Canada"), "Quebec City QC": (46.81, -71.21, "Canada"),
    # West
    "Boulder CO": (40.01, -105.27, "West"), "Salt Lake City UT": (40.76, -111.89, "West"),
    "Portland OR": (45.52, -122.68, "West"), "Seattle WA": (47.61, -122.33, "West"),
    "Spokane WA": (47.66, -117.43, "West"),
}
STATE_REGION = {
    "WI": "Upper Midwest", "MN": "Upper Midwest", "MI": "Upper Midwest",
    "IL": "Upper Midwest", "OH": "Ohio Valley", "IN": "Ohio Valley", "KY": "Ohio Valley", "WV": "Southeast",
    "TN": "Southeast", "NC": "Southeast", "VA": "Southeast", "DC": "Southeast", "MD": "Southeast",
    "PA": "Northeast", "NY": "Northeast", "NJ": "Northeast", "CT": "Northeast", "MA": "Northeast",
    "VT": "Northeast", "NH": "Northeast", "ME": "Northeast", "RI": "Northeast", "DE": "Northeast",
    "MO": "Plains", "IA": "Plains", "KS": "Plains", "NE": "Plains", "SD": "Plains",
    "CO": "West", "UT": "West", "OR": "West", "WA": "West", "ID": "West", "MT": "West",
}


_NUDGES = [(0, 0)] + [(dy * k, dx * k) for k in (0.05, 0.1, 0.2) for dy, dx in
                      ((0, -1), (0, 1), (1, 0), (-1, 0), (1, -1), (-1, -1), (1, 1), (-1, 1))]


def daymet_near(lat, lon, years=YEARS):
    """Daymet at a point, or at the nearest land cell when the point falls on water."""
    for dy, dx in _NUDGES:
        try:
            return daymet.fetch_point(lat + dy, lon + dx, *years, units="F", cache_dir=cp.CACHE)
        except (RuntimeError, ValueError):
            continue
    raise RuntimeError(f"no Daymet cell near {lat}, {lon}")


def cum_dd(lat, lon, base: float = BASE, start: str = "01-01") -> pd.Series:
    ds = daymet_near(lat, lon)
    tmin, tmax = ds.tmin.to_series(), ds.tmax.to_series()
    dd = pd.Series(pc.degree_days(tmin.to_numpy(), tmax.to_numpy(), base=base, method="simple"), index=tmin.index)
    if start != "01-01":  # nothing accumulates before the start date
        month, day = (int(x) for x in start.split("-"))
        dd[(dd.index.month < month) | ((dd.index.month == month) & (dd.index.day < day))] = 0.0
    return pc.accumulate(dd)


def gather() -> pd.DataFrame:
    rows = []
    print("iNaturalist onsets ...")
    for name, (lat, lon, region) in SITES.items():
        counts = inaturalist.daily_counts(56061, lat=lat, lng=lon, radius_km=RADIUS_KM, start=f"{YEARS[0]}-01-01",
                                          end="2026-12-10", annotation="flowers", quality_grade="research,needs_id",
                                          cache_dir=cp.CACHE)
        for season, r in observed_onsets(counts, q=0.05, window_end="07-15", min_obs=10, max_gap_days=STRAY_GAP_DAYS).iterrows():
            if YEARS[0] <= season <= YEARS[1]:
                rows.append({"source": "iNaturalist", "site": name, "lat": lat, "lon": lon, "region": region,
                             "season": int(season), "onset": r.onset})
    print("Nature's Notebook onsets ...")
    records = npn.individual_phenometrics([308], f"{YEARS[0]}-01-01", f"{YEARS[1]}-12-31", cache_dir=cp.CACHE)
    # spring onsets only: drop later re-flowering picked up when the spring record was unusable
    spring = records[records["first_yes"].dt.month <= 7]
    on = npn.site_onsets(spring, "Open flowers", max_prior_no_days=14)
    state = records.drop_duplicates("site_id").set_index("site_id")["state"]
    for r in on.itertuples():
        key, la, lo = cp.cell_key(r.latitude, r.longitude)
        region = STATE_REGION.get(state.get(r.site_id))
        if region and YEARS[0] <= r.season <= YEARS[1]:
            rows.append({"source": "Nature's Notebook", "site": key, "lat": la, "lon": lo, "region": region,
                         "season": int(r.season), "onset": r.onset})
    df = pd.DataFrame(rows)
    df = (df.groupby(["source", "site", "season"], as_index=False)
          .agg(lat=("lat", "first"), lon=("lon", "first"), region=("region", "first"), onset=("onset", "median")))
    df["onset"] = pd.to_datetime(df["onset"]).dt.normalize()
    return df


def add_weather(df: pd.DataFrame, base: float = BASE, start: str = "01-01") -> tuple[pd.DataFrame, dict]:
    cums = {}
    for site, g in df.groupby("site"):
        cums[site] = cum_dd(g.lat.iloc[0], g.lon.iloc[0], base, start)
    df = df.assign(dd_at_onset=[cums[r.site].get(r.onset, np.nan) for r in df.itertuples()])
    return df.dropna(subset=["dd_at_onset"]).reset_index(drop=True), cums


def predict(cum: pd.Series, season: int, threshold: float):
    c = cum[cum.index.year == season]
    hit = c.index[(c >= threshold).to_numpy()]
    return hit[0] if len(hit) else pd.NaT


def threshold_fn(train: pd.DataFrame, model: str):
    if model == "single":
        t = train.dd_at_onset.mean()
        return lambda row: t
    if model == "latitude":
        b, a = np.polyfit(train.lat - 42.0, train.dd_at_onset, 1)
        return lambda row: a + b * (row.lat - 42.0)
    if model == "regional":
        means = train.groupby("region").dd_at_onset.mean()
        overall = train.dd_at_onset.mean()
        return lambda row: means.get(row.region, overall)
    raise ValueError(model)


def score(df, cums, model: str, holdout: str) -> pd.Series:
    """Prediction error (days) for every row, with the row's holdout group left out of the fit."""
    errs = pd.Series(np.nan, index=df.index)
    for key, test in df.groupby(holdout):
        fn = threshold_fn(df[df[holdout] != key], model)
        for i, row in test.iterrows():
            p = predict(cums[row.site], row.season, fn(row))
            errs[i] = (p - row.onset).days if pd.notna(p) else np.nan
    return errs


def local_calendar(df) -> pd.Series:
    """Each onset predicted by the same site's mean day of year in its other years."""
    doy = df.onset.dt.day_of_year
    out = pd.Series(np.nan, index=df.index)
    for site, g in df.groupby("site"):
        if len(g) < 2:
            continue
        for i in g.index:
            out[i] = doy[i] - g.drop(i).onset.dt.day_of_year.mean()
    return -out  # predicted - observed


def rmse(e) -> float:
    e = pd.Series(e).dropna()
    return float(np.sqrt((e ** 2).mean())) if len(e) else float("nan")


def scan(onsets: pd.DataFrame, source: str):
    """Which base temperature and start date make one threshold work everywhere?"""
    d0 = onsets[onsets.source == source].drop(columns=["dd_at_onset"], errors="ignore").reset_index(drop=True)
    rows = []
    for start in ("01-01", "02-01", "03-01"):
        for base in (32, 35, 38, 41, 44, 47, 50):
            d, cums = add_weather(d0, base, start)
            b, _ = np.polyfit(d.lat - 42.0, d.dd_at_onset, 1)
            rows.append({"start": start, "base_F": base, "threshold": round(d.dd_at_onset.mean()),
                         "cv": round(d.dd_at_onset.std() / d.dd_at_onset.mean(), 3),
                         "lat_slope_pct_per_deg": round(100 * b / d.dd_at_onset.mean(), 1),
                         "lat_r": round(np.corrcoef(d.lat, d.dd_at_onset)[0, 1], 2),
                         "single_LOYO": round(rmse(score(d, cums, "single", "season")), 2),
                         "single_LORO": round(rmse(score(d, cums, "single", "region")), 2)})
    return pd.DataFrame(rows)


def main():
    pd.set_option("display.width", 200, "display.max_columns", 30)
    df, cums = add_weather(gather())
    df.to_csv(cp.OUT / "range_fit_onsets.csv", index=False)
    print(f"\n{len(df)} site-years: " + ", ".join(f"{k} {v}" for k, v in df.source.value_counts().items()))
    print(df.groupby(["region", "source"]).size().unstack(fill_value=0).to_string())

    for source, d in df.groupby("source"):
        d = d.reset_index(drop=True)
        print(f"\n=== {source}: {len(d)} site-years at {d.site.nunique()} sites ===")
        b, a = np.polyfit(d.lat - 42.0, d.dd_at_onset, 1)
        r = np.corrcoef(d.lat, d.dd_at_onset)[0, 1]
        print(f"degree-days at onset: mean {d.dd_at_onset.mean():.0f}, sd {d.dd_at_onset.std():.0f}; "
              f"slope with latitude {b:+.0f} per degree (r = {r:+.2f})")
        print(d.groupby("region").dd_at_onset.agg(["count", "mean", "std"]).round(0).to_string())

        cal = local_calendar(d)
        rows = []
        for model in ("single", "latitude", "regional"):
            loyo = score(d, cums, model, "season")
            row = {"model": model, "LOYO RMSE": rmse(loyo), "LOYO bias": float(loyo.mean())}
            if model != "regional":
                loro = score(d, cums, model, "region")
                row["LORO RMSE"] = rmse(loro)
                row["LORO worst region"] = max(
                    ((reg, rmse(loro[d.region == reg])) for reg in d.region.unique()), key=lambda t: t[1])
            rows.append(row)
            d[f"err_{model}_loyo"] = loyo
        print(f"local calendar (same site, other years): RMSE {rmse(cal):.1f} d over {cal.notna().sum()} site-years")
        out = pd.DataFrame(rows)
        print(out.round(1).to_string(index=False))
        print("\nLOYO RMSE by region (single vs latitude vs local calendar):")
        by = pd.DataFrame({
            "n": d.groupby("region").size(),
            "single": d.groupby("region").err_single_loyo.apply(rmse),
            "latitude": d.groupby("region").err_latitude_loyo.apply(rmse),
            "single bias": d.groupby("region").err_single_loyo.mean(),
            "calendar": cal.groupby(d.region).apply(rmse),
        })
        print(by.round(1).to_string())
        d.to_csv(cp.OUT / f"range_fit_{source.split()[0].lower().replace(chr(39), '')}.csv", index=False)


if __name__ == "__main__":
    import sys

    if len(sys.argv) > 1 and sys.argv[1] == "scan":
        onsets = pd.read_csv(cp.OUT / "range_fit_onsets.csv", parse_dates=["onset"])
        for source in ("iNaturalist",):
            sc = scan(onsets[onsets.region != "West"], source)  # West: 2 site-years, different climate
            print(f"\n{source}, excluding West: base and start-date scan (single threshold)")
            print(sc.to_string(index=False))
            sc.to_csv(cp.OUT / "range_fit_scan.csv", index=False)
    else:
        main()


def forecast_skill(onsets: pd.DataFrame, start: str = "03-01", sds=(0, 2, 3, 4, 5, 6),
                   base: float = BASE, as_ofs=("03-15", "04-01", "04-15")) -> pd.DataFrame:
    """Forecast each onset from each date in ``as_ofs`` of its year (Daymet throughout).

    The threshold is refitted without the year being forecast; the rest of the season comes
    from Daymet 2001-2024 (the other years). Returns one row per forecast with coverage of
    the 10-90 % range for each added model error.
    """
    d0 = onsets.drop(columns=["dd_at_onset"], errors="ignore").reset_index(drop=True)
    d, _ = add_weather(d0, base, start)
    rows = []
    for site, g in d.groupby("site"):
        lat, lon = g.lat.iloc[0], g.lon.iloc[0]
        ds = daymet_near(lat, lon, (2001, 2025))
        tmin, tmax = ds.tmin.to_series(), ds.tmax.to_series()
        dd = pd.Series(pc.degree_days(tmin.to_numpy(), tmax.to_numpy(), base=base, method="simple"), index=tmin.index)
        for r in g.itertuples():
            threshold = d.loc[d.season != r.season, "dd_at_onset"].mean()
            history = dd[dd.index.year != r.season]
            for as_of in as_ofs:
                cutoff = pd.Timestamp(f"{r.season}-{as_of}")
                if r.onset <= cutoff:
                    continue
                cur = dd[(dd.index >= pc.season_start(r.season, start)) & (dd.index <= cutoff)]
                proj = pc.project_event(cur, history, threshold, start, season=r.season)
                row = {"site": site, "region": r.region, "season": r.season, "as_of": as_of, "onset": r.onset,
                       "median": proj.median, "lead": (r.onset - cutoff).days}
                for sd in sds:
                    w = proj.with_model_error(sd)
                    row[f"in_{sd}"] = w.quantile(0.1) <= r.onset <= w.quantile(0.9)
                    row[f"width_{sd}"] = (w.quantile(0.9) - w.quantile(0.1)).days
                rows.append(row)
    out = pd.DataFrame(rows)
    out["err"] = (out["median"] - out["onset"]).dt.days
    return out
