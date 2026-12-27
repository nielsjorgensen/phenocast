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
"broad-<key>-canada"). These thresholds are deliberately not in phenocast's catalogue. Species fitted in the West are in west_dates.py.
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
    "moneywort": "Exception made by hand on 2026-12-24: its photo labels failed the check of first-flowering dates against dates read by eye "
                 "(6 site-years, RMSE 15.5 d against a limit of 5 d), because of one photo without flowers that the model never used; without it "
                 "the check gives 0.6 d. On spring 2026 it did no better than the usual date (3.9 d vs 3.8 d at ten cities, one more left out for a bad record)",
}
# Species that met the rule when added, but whose later evidence is weaker. Like the exceptions, the registry marks them low confidence.
CAVEATS = {
    "common_tansy": "On 112 site-years from labelled photos (2026-12-23) these dates miss by 11.6 d, about as stated, but a straight line of "
                    "date on latitude misses by 10.1 d, so the advantage over latitude seen on the 25 site-years fitted here does not hold up",
    "alligatorweed": "Only a little better than a date-by-latitude line (13.0 d vs 14.4 d), and uneven: with a region left out of the fit it misses by about "
                     "10 d on the Gulf coast but 18 d in the southern Atlantic states and 17 d in Texas and Oklahoma, on 8 and 6 site-years",
}
# Fits from labelled photos (species_fit.py --labels) rather than tags alone: the folder under output/label_flowers.
LABELLED = {"musk_thistle": "scale", "flowering_rush": "batch4", "vipers_bugloss": "batch6", "hoary_alyssum": "batch6", "water_forgetmenot": "batch7",
            "moneywort": "batch7", "chinaberry": "texas", "alligatorweed": "texas", "goutweed": "batch7", "chinese_wisteria": "batch7",
            "garden_valerian": "batch8"}
# Range error (days) where the error in unseen regions gives ranges that hold under 80 % of past dates with each region left out (range_check.py; rule 8 of
# docs/RANGE_PROTOCOL.md, applied from 2026-12-26 to the species added since).
RANGE_ERROR = {"garden_valerian": 5.5, "chinese_wisteria": 7.5}
NOTES = {
    "flowering_rush": "The photo classifier was trained on 381 photos labelled by eye by an AI model (Claude) and 228 tagged by people",
    "vipers_bugloss": "Not offered as a forecast by choice: on unseen years it only ties with each site's usual date (7.13 d vs 7.17 d). The photo "
                      "classifier was trained on 397 photos labelled by eye by an AI model (Claude) and 555 tagged by people",
    "water_forgetmenot": "The photo classifier was trained on 200 photos labelled by eye by an AI model (Claude) as well as people's tags; the same reader "
                         "checked its first-flowering dates",
    "ground_ivy": "From people's tags only, no classifier",
    "moneywort": "First-flowering dates from the classifier were checked by eye by an AI model (Claude)",
    "chinaberry": "Mostly a Texas model: 26 of the 32 site-years are in Texas, the other six in Georgia and the Carolinas. Only 4 cities could be tested on "
                  "spring 2026 (10 needed), so it is not confirmed as a forecast. Its ranges held 72 % of past first-flowering dates, short of the 80 % they aim for. First-flowering dates from the classifier were checked by eye by an AI model (Claude)",
    "alligatorweed": "A southern model: 45 of the 49 site-years are south of 35 N. Not accurate enough for a forecast, so not tested on spring 2026. "
                     "First-flowering dates from the classifier were checked by eye by an AI model (Claude)",
    "goutweed": "Better than each site's usual date on past years (4.5 d vs 5.7 d), but not offered as a forecast: on spring 2026 (15 cities) it missed by 8.4 d against "
                "9.2 d and only 60 % of dates fell in its forecast range, where 70 % was needed. To be tested again in spring 2027. First-flowering dates from the "
                "classifier were checked by eye by an AI model (Claude)",
    "chinese_wisteria": "Better than each site's usual date on past years (6.4 d vs 8.2 d), but not offered as a forecast: on spring 2026 only 8 cities could be tested (10 needed) "
                        "and 38 % of dates fell in its forecast range, where 70 % was needed. To be tested again in spring 2027",
    "garden_valerian": "Better than each site's usual date on past years (4.7 d vs 7.1 d) and on spring 2026 (5.0 d vs 7.3 d in 10 cities), but not offered as a forecast: "
                       "only 60 % of the 2026 dates fell in its forecast range, where 70 % was needed. To be tested again in spring 2027",
}
# Fitted mostly outside the forecast domain, so these bring their own counties, no further west than they were tested (half a degree or less past the
# westernmost site: San Antonio, 98.5 W, and Austin, 97.7 W).
WEST_EDGE = {"chinaberry": -99.0, "alligatorweed": -98.0}
# Counties left without a date because their weather has not been downloaded: six in northern Oklahoma, three in southern Texas.
NO_WEATHER = {"alligatorweed": {"40047", "40053", "40071", "40073", "40083", "40103", "48123", "48175", "48255"}}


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
        sd = max(float(r.loro_rmse), RANGE_ERROR.get(key, 0.0))
        rows.append({"key": key, "common_name": r.common_name, "scientific_name": r.scientific_name, "inat_id": int(r.inaturalist_taxon_id),
                     "site_years": len(d), "seasons": d.season.nunique(), "start": r.start, "base_F": float(r.base_F),
                     "threshold": float(r.threshold), "loyo": r.loyo_rmse, "loro": r.loro_rmse, "latitude_rule": round(lat, 1),
                     "calendar": r.calendar_rmse, "lat0": d.lat.min(), "lat1": d.lat.max(), "qualifies": ok,
                     "range_error": sd, "coverage": round(coverage(d, r, sd), 2) if ok else np.nan})
    return pd.DataFrame(rows)


def county_rows(s, pts: pd.DataFrame, weather: dict, stage: str = STAGE) -> list[dict]:
    """Typical dates at each point: the day the threshold is reached each year, plus the model's error."""
    rows = []
    for c in pts.itertuples():
        t = weather[c.geoid]
        t = t[t.index.strftime("%m-%d") >= s.start]
        dd = pd.Series(pc.degree_days(t.tmin_f.to_numpy(), t.tmax_f.to_numpy(), base=s.base_F, method="simple"), index=t.index)
        over = dd.groupby(dd.index.year).cumsum() >= s.threshold
        first = over[over].groupby(over[over].index.year).apply(lambda x: x.index[0].day_of_year)
        if len(first) < 20:  # not reached by the end of the weather file's season in most years: no reliable date
            continue
        p10, p50, p90 = mixture_quantiles(first, getattr(s, "range_error", s.loro))
        rows.append({"stage": stage, "threshold": s.threshold, "state": c.state, "geoid": c.geoid, "name": c.name,
                     "lat": c.lat, "lon": c.lon, "n_years": len(first), "doy_p10": p10, "doy_p50": p50, "doy_p90": p90,
                     "doy_min": int(first.min()), "year_min": int(first.idxmin()), "doy_max": int(first.max()),
                     "year_max": int(first.idxmax())})
    return rows


def read_weather(file: Path) -> dict:
    return {g: d.set_index("date")[["tmin_f", "tmax_f"]] for g, d in
            pd.read_csv(file, dtype={"geoid": str, "tmin_f": "float32", "tmax_f": "float32"}, parse_dates=["date"]).groupby("geoid")}


def write_county_bundle(s, rows: list[dict], *, tag: str, rule: str, caveat: str | None, stage: str, wx: Path, months: str, where: str,
                        domain: str, kind: str, points_file: Path, extra: dict | None = None) -> Path:
    import export_species_bundles as us
    from phenocast.sources import daymet

    bundle = {
        **({"caveat": caveat} if caveat else {}), **(extra or {}),
        "format": "phenocast-county-dates/1", "generated": us.RUN_DATE, "run_tag": tag,
        "phenocast_version": pc.__version__, "scientific_name": s.scientific_name, "inaturalist_taxon_id": s.inat_id,
        "period": [2001, 2024],
        "method": {
            "weather": f"Daymet V4 R1 single-pixel daily tmin/tmax at each {where}, {months} 2001-2024",
            "dates": f"first day each year that cumulative simple degree-days (base {s.base_F:g} F, from {s.start}) reach {s.threshold:g}",
            "summary": f"10th, 50th and 90th percentiles across years after adding the model's error (sd {getattr(s, 'range_error', s.loro)} d) to every "
                       "year's date, so the range is where the first flowers fall about 8 years in 10; doy_min and doy_max "
                       "are the weather-only extremes",
            "counties": domain, "acceptance": rule, "daymet_citation": daymet.CITATION,
        },
        "thresholds": {stage: {"stage": stage, "threshold": s.threshold, "units": "F", "base": s.base_F}},
        "inputs": [
            {"kind": "daymet", "label": f"{months} 2001-2024 (shared)", "file": str(wx.resolve()), "sha256": us.sha256(wx),
             "url": daymet.API_URL, "params": {"vars": "tmax,tmin", "start": "2001-01-01", "end": "2025-12-31"}},
            {"kind": kind, "label": points_file.name, "file": str(points_file.resolve()), "sha256": us.sha256(points_file)}],
        "counties": rows,
    }
    out = cp.OUT / f"county_bundle_{tag}_{us.RUN_DATE}.json"
    out.write_text(json.dumps(bundle, indent=1))
    return out


def fetch_weather(pts: pd.DataFrame, file: Path, last_month: int) -> Path:
    """Daymet at every point, January to last_month of 2001-2024, in one file (finished points are cached)."""
    import gzip
    from concurrent.futures import ThreadPoolExecutor

    import export_species_bundles as us

    if file.exists() and set(pd.read_csv(file, usecols=["geoid"], dtype=str).geoid) == set(pts.geoid):
        return file

    def one(c) -> bytes:
        d = us.raw_daymet(c).to_dataframe()
        d = d[(d.index.month <= last_month) & (d.index.year <= 2024)]
        return "".join(f"{c.geoid},{t:%Y-%m-%d},{a:.2f},{b:.2f}\n" for t, a, b in zip(d.index, d.tmin, d.tmax)).encode()

    with ThreadPoolExecutor(4) as ex:
        parts = list(ex.map(one, pts.sort_values("geoid").itertuples()))
    with open(file, "wb") as fh, gzip.GzipFile(fileobj=fh, mode="wb", compresslevel=9, mtime=0) as gz:
        gz.write(b"geoid,date,tmin_f,tmax_f\n" + b"".join(parts))
    return file


def southern_points(key: str, gazetteer: Path, lat0: float, lat1: float) -> pd.DataFrame:
    from county_dates import load_counties

    c = load_counties(gazetteer)
    return c[c.lat.between(lat0, lat1) & (c.lon >= WEST_EDGE[key]) & ~c.geoid.isin(NO_WEATHER.get(key, set()))].reset_index(drop=True)


def export(gazetteer: Path, boundaries: Path, keys: list[str] | None = None):
    import export_canada_county_dates as ca
    import export_species_bundles as us

    table = pd.read_csv(cp.OUT / "broad_dates_species.csv")
    summary = fits()
    interior = "county's Census interior point"
    areas = {"": (us.us_points(), us.shared_weather(None), "census_gazetteer", gazetteer, interior),
             "-canada": (ca.canada_points(), ca.shared_weather(None), "statcan_divisions", boundaries,
                         "census division's representative point")}
    weather = {}  # January-August temperatures, read once from the shared files the bundles cite
    for suffix, (_, wx, *_) in areas.items():
        weather |= read_weather(wx)
    for s in table[table.qualifies & (table.key.isin(keys) if keys else True)].itertuples():
        e = SimpleNamespace(stage=STAGE, threshold=s.threshold, base=s.base_F, method="simple", start=s.start)
        tag = f"broad-{s.key}{us.TAG_SUFFIX}"
        rule = (f"typical dates, not a forecast: held back from forecasting; at least {MIN_SITE_YEARS} site-years over {MIN_SEASONS} "
                f"seasons, leave-one-region-out error {s.loro} d (at most {MAX_LORO:g}, and within {SLACK} d of a date-by-latitude "
                f"rule's {s.latitude_rule} d); "
                + (f"ranges carry {s.range_error} d so that they hold 80 % of past dates in regions left out of the fit; " if s.range_error > s.loro else "") +
                f"{s.coverage:.0%} of observed onsets fall in their site's range")
        caveat = EXCEPTIONS.get(s.key) or CAVEATS.get(s.key)
        us.LABELS = s.key in LABELLED
        if us.LABELS:
            us.spf.LABELS_DIR = cp.OUT / "label_flowers" / LABELLED[s.key] / "labelled"
        us.threshold_bundle(s.key, summary.loc[s.key], e=e, tag=tag, acceptance=rule, caveat=caveat, note=NOTES.get(s.key))
        mine, wx_of, domain = areas, weather, f"points in the forecast domain within the fitted latitudes ({s.lat0:.1f}-{s.lat1:.1f} N)"
        if s.key in WEST_EDGE:
            pts = southern_points(s.key, gazetteer, s.lat0, s.lat1)
            wx = fetch_weather(pts, cp.OUT / f"{s.key}_daymet_jan-aug_2001-2024.csv.gz", 8)
            mine, wx_of = {"": (pts, wx, "census_gazetteer", gazetteer, interior)}, read_weather(wx)
            domain = f"counties east of {-WEST_EDGE[s.key]:g} W within the fitted latitudes ({s.lat0:.1f}-{s.lat1:.1f} N)"
            if s.key in NO_WEATHER:
                domain += f", except {len(NO_WEATHER[s.key])} whose weather has not been downloaded"
        for suffix, (pts, wx, kind, points_file, where) in mine.items():
            rows = county_rows(s, pts[pts.lat.between(s.lat0, s.lat1)], wx_of)
            if not rows:
                print(f"{tag}{suffix}: no counties within the fitted latitudes, no file", flush=True)
                continue
            write_county_bundle(s, rows, tag=tag + suffix, rule=rule, caveat=caveat, stage=STAGE, wx=wx, months="January-August", where=where,
                                domain=domain, kind=kind, points_file=points_file)
            print(f"{tag}{suffix}: {len(rows)} counties", flush=True)


if __name__ == "__main__":
    if sys.argv[1:2] == ["export"] and len(sys.argv) >= 4:
        export(Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4:])
    else:
        out = candidates()
        out.to_csv(cp.OUT / "broad_dates_species.csv", index=False)
        pd.set_option("display.width", 220, "display.max_columns", 30)
        print(out.drop(columns=["scientific_name", "inat_id"]).to_string(index=False))
