"""Typical first-flowering dates, with wide ranges, for species too imprecise to forecast.

species_fit.py accepts a species for forecasting only if its threshold beats each site's own
usual date, which needs years of observations at that place. Most counties have none, so for a
reference the fair comparison is a rule that also transfers: date by latitude. A species
qualifies here ("broad" dates) if it is not in the catalogue, has at least 20 site-years over 5
seasons, and in leave-one-region-out tests its threshold misses by at most 15 days and by no
more than half a day above the latitude rule. Its county dates then carry the model's full
error: each past year's date is a normal distribution with that error as standard deviation, and
the range is the 10th-90th percentile of the mixture. They are typical dates, not a forecast.

Run:  cd examples && ../.venv/bin/python broad_dates.py            # which species qualify
      RUN_DATE=YYYY-MM-DD ../.venv/bin/python broad_dates.py export <2024_Gaz_counties_national.txt> <lcd_000b21a_e.zip> [key ...]
The second writes registry bundles (run tags "broad-<key>" and, for Ontario and Quebec,
"broad-<key>-canada"). These thresholds are deliberately not in phenocast's catalogue.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

import calibrate_plants as cp
import phenocast as pc
import range_fit as rf

MIN_SITE_YEARS, MIN_SEASONS, MAX_LORO, SLACK = 20, 5, 15.0, 0.5
STAGE = "flowering_onset_broad"
# Species whose photo labels failed the onset check are not considered, with these exceptions, made by hand.
# They must still pass the rule above, and carry the caveat.
EXCEPTIONS = {
    "musk_thistle": "Exception made by hand on 2026-12-23: its photo labels failed the onset check. First-flowering dates from the "
                    "classifier ran 7.2 d late against people's tags in 2017-2025 (6 site-years) and 10.8 d early in 2026 "
                    "(5 cities), against a limit of 3 d",
}
# Species that met the rule when added, but whose later evidence is weaker. Like the exceptions, the registry marks them low confidence.
CAVEATS = {
    "common_tansy": "On 112 site-years from labelled photos (2026-12-23) these dates miss by 11.6 d, about as stated, but a straight line of "
                    "date on latitude misses by 10.1 d, so the advantage over latitude seen on the 25 site-years fitted here does not hold up",
}
# Fits from labelled photos (species_fit.py --labels) rather than tags alone: the folder under output/label_flowers.
LABELLED = {"musk_thistle": "scale", "flowering_rush": "batch4", "vipers_bugloss": "batch6", "hoary_alyssum": "batch6", "water_forgetmenot": "batch7"}
NOTES = {
    "flowering_rush": "The photo classifier was trained on 381 photos labelled by eye by an AI model (Claude) and 228 tagged by people",
    "vipers_bugloss": "Not offered as a forecast by choice: on unseen years it only ties with each site's usual date (7.13 d vs 7.17 d). The photo "
                      "classifier was trained on 397 photos labelled by eye by an AI model (Claude) and 555 tagged by people",
    "water_forgetmenot": "The photo classifier was trained on 200 photos labelled by eye by an AI model (Claude) as well as people's tags; the same reader "
                         "checked its first-flowering dates",
    "ground_ivy": "From people's tags only, no classifier",
}


def onsets(key: str) -> pd.DataFrame:
    name = f"{key}_labelled" if key in LABELLED else key
    d = pd.read_csv(cp.OUT / "species_fit" / f"{name}_onsets.csv", parse_dates=["onset"])
    return d.drop(columns=["dd_at_onset"], errors="ignore").reset_index(drop=True)


def latitude_rule(d: pd.DataFrame) -> float:
    """Leave-one-region-out RMSE of a straight line of onset day on latitude."""
    y, err = d.onset.dt.day_of_year, []
    for region in d.region.unique():
        out = d.region == region
        slope, at0 = np.polyfit(d.lat[~out], y[~out], 1)
        err += list(at0 + slope * d.lat[out] - y[out])
    return float(np.sqrt(np.mean(np.square(err))))


def mixture_quantiles(days, sd: float, qs=(0.1, 0.5, 0.9)) -> list[int]:
    """Days of year by which each share of the years' dates, each uncertain by sd, has passed."""
    from math import erf, sqrt

    grid = np.arange(1, 367)
    p = np.mean([[0.5 * (1 + erf((g - d + 0.5) / sd / sqrt(2))) for g in grid] for d in days], axis=0)
    return [int(grid[min(np.searchsorted(p, q), 365)]) for q in qs]


def coverage(d: pd.DataFrame, s, sd: float) -> float:
    """Share of observed onsets inside their site's broad range (2001-2024 weather, other years)."""
    hit = []
    for _, g in d.groupby("site"):
        ds = rf.daymet_near(g.lat.iloc[0], g.lon.iloc[0], (2001, 2025))
        tmin, tmax = ds.tmin.to_series(), ds.tmax.to_series()
        dd = pd.Series(pc.degree_days(tmin.to_numpy(), tmax.to_numpy(), base=s.base_F, method="simple"), index=tmin.index)
        days = pc.event_dates(dd, s.threshold, s.start).dropna().map(lambda x: x.day_of_year)
        for r in g.itertuples():
            lo, _, hi = mixture_quantiles(days[days.index != r.season], sd)
            hit.append(lo <= r.onset.day_of_year <= hi)
    return float(np.mean(hit))


def fits() -> pd.DataFrame:
    """Fit summaries by species: from people's tags, or from labelled photos where LABELLED says so."""
    s = pd.read_csv(cp.OUT / "species_fit_summary.csv").set_index("key")
    labelled = pd.read_csv(cp.OUT / "species_fit_labelled_summary.csv").set_index("key")
    extra = labelled.loc[[f"{k}_labelled" for k in LABELLED]].rename(index=lambda k: k.removesuffix("_labelled"))
    return pd.concat([s.drop(index=[k for k in LABELLED if k in s.index]), extra])


def candidates() -> pd.DataFrame:
    s = fits()
    accepted = {e.species for e in pc.catalog.events() if e.stage == "flowering_onset_range"}
    rows = []
    for key, r in s.iterrows():
        if key in accepted or key.endswith("_leafout") or not r.site_years >= MIN_SITE_YEARS or not r.seasons >= MIN_SEASONS:
            continue
        d = onsets(key)
        lat = latitude_rule(d)
        ok = r.loro_rmse <= MAX_LORO and r.loro_rmse <= lat + SLACK
        rows.append({"key": key, "common_name": r.common_name, "scientific_name": r.scientific_name, "inat_id": int(r.inaturalist_taxon_id),
                     "site_years": len(d), "seasons": d.season.nunique(), "start": r.start, "base_F": float(r.base_F),
                     "threshold": float(r.threshold), "loyo": r.loyo_rmse, "loro": r.loro_rmse, "latitude_rule": round(lat, 1),
                     "calendar": r.calendar_rmse, "lat0": d.lat.min(), "lat1": d.lat.max(), "qualifies": ok,
                     "coverage": round(coverage(d, r, r.loro_rmse), 2) if ok else np.nan})
    return pd.DataFrame(rows)


def export(gazetteer: Path, boundaries: Path, keys: list[str] | None = None):
    import export_canada_county_dates as ca
    import export_species_bundles as us
    from phenocast.sources import daymet

    table = pd.read_csv(cp.OUT / "broad_dates_species.csv")
    summary = fits()
    areas = {"": (us.us_points(), us.shared_weather(None), "census_gazetteer", gazetteer, "county's Census interior point"),
             "-canada": (ca.canada_points(), ca.shared_weather(None), "statcan_divisions", boundaries,
                         "census division's representative point")}
    weather = {}  # January-August temperatures, read once from the shared files the bundles cite
    for suffix, (_, wx, *_) in areas.items():
        weather |= {g: d.set_index("date")[["tmin_f", "tmax_f"]] for g, d in
                    pd.read_csv(wx, dtype={"geoid": str, "tmin_f": "float32", "tmax_f": "float32"}, parse_dates=["date"]).groupby("geoid")}
    for s in table[table.qualifies & (table.key.isin(keys) if keys else True)].itertuples():
        e = SimpleNamespace(stage=STAGE, threshold=s.threshold, base=s.base_F, method="simple", start=s.start)
        tag = f"broad-{s.key}{us.TAG_SUFFIX}"
        rule = (f"typical dates, not a forecast: held back from forecasting; at least {MIN_SITE_YEARS} site-years over {MIN_SEASONS} "
                f"seasons, leave-one-region-out error {s.loro} d (at most {MAX_LORO:g}, and within {SLACK} d of a date-by-latitude "
                f"rule's {s.latitude_rule} d); {s.coverage:.0%} of observed onsets fall in their site's range")
        caveat = EXCEPTIONS.get(s.key) or CAVEATS.get(s.key)
        us.LABELS = s.key in LABELLED
        if us.LABELS:
            us.spf.LABELS_DIR = cp.OUT / "label_flowers" / LABELLED[s.key] / "labelled"
        us.threshold_bundle(s.key, summary.loc[s.key], e=e, tag=tag, acceptance=rule, caveat=caveat, note=NOTES.get(s.key))
        for suffix, (pts, wx, kind, points_file, where) in areas.items():
            rows = []
            for c in pts[pts.lat.between(s.lat0, s.lat1)].itertuples():
                t = weather[c.geoid]
                t = t[t.index.strftime("%m-%d") >= s.start]
                dd = pd.Series(pc.degree_days(t.tmin_f.to_numpy(), t.tmax_f.to_numpy(), base=s.base_F, method="simple"), index=t.index)
                over = dd.groupby(dd.index.year).cumsum() >= s.threshold
                first = over[over].groupby(over[over].index.year).apply(lambda x: x.index[0].day_of_year)
                if len(first) < 20:  # not reached by the end of August in most years: no reliable date
                    continue
                p10, p50, p90 = mixture_quantiles(first, s.loro)
                rows.append({"stage": STAGE, "threshold": s.threshold, "state": c.state, "geoid": c.geoid, "name": c.name,
                             "lat": c.lat, "lon": c.lon, "n_years": len(first), "doy_p10": p10, "doy_p50": p50, "doy_p90": p90,
                             "doy_min": int(first.min()), "year_min": int(first.idxmin()), "doy_max": int(first.max()),
                             "year_max": int(first.idxmax())})
            bundle = {
                **({"caveat": caveat} if caveat else {}),
                "format": "phenocast-county-dates/1", "generated": us.RUN_DATE, "run_tag": tag + suffix,
                "phenocast_version": pc.__version__, "scientific_name": s.scientific_name, "inaturalist_taxon_id": s.inat_id,
                "period": [2001, 2024],
                "method": {
                    "weather": f"Daymet V4 R1 single-pixel daily tmin/tmax at each {where}, January-August 2001-2024",
                    "dates": f"first day each year that cumulative simple degree-days (base {s.base_F:g} F, from {s.start}) reach {s.threshold:g}",
                    "summary": f"10th, 50th and 90th percentiles across years after adding the model's error (sd {s.loro} d) to every "
                               "year's date, so the range is where the first flowers fall about 8 years in 10; doy_min and doy_max "
                               "are the weather-only extremes",
                    "counties": f"points in the forecast domain within the fitted latitudes ({s.lat0:.1f}-{s.lat1:.1f} N)",
                    "acceptance": rule, "daymet_citation": daymet.CITATION,
                },
                "thresholds": {STAGE: {"stage": STAGE, "threshold": s.threshold, "units": "F", "base": s.base_F}},
                "inputs": [
                    {"kind": "daymet", "label": "January-August 2001-2024 (shared)", "file": str(wx.resolve()), "sha256": us.sha256(wx),
                     "url": daymet.API_URL, "params": {"vars": "tmax,tmin", "start": "2001-01-01", "end": "2025-12-31"}},
                    {"kind": kind, "label": points_file.name, "file": str(points_file.resolve()), "sha256": us.sha256(points_file)}],
                "counties": rows,
            }
            (cp.OUT / f"county_bundle_{tag}{suffix}_{us.RUN_DATE}.json").write_text(json.dumps(bundle, indent=1))
            print(f"{tag}{suffix}: {len(rows)} counties", flush=True)


if __name__ == "__main__":
    if sys.argv[1:2] == ["export"] and len(sys.argv) >= 4:
        export(Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4:])
    else:
        out = candidates()
        out.to_csv(cp.OUT / "broad_dates_species.csv", index=False)
        pd.set_option("display.width", 220, "display.max_columns", 30)
        print(out.drop(columns=["scientific_name", "inat_id"]).to_string(index=False))
