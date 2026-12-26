"""Export range-wide thresholds and US county dates for the species calibrated by species_fit.py.

For each species key (default: every calibrated flowering_onset_range entry except garlic
mustard, which export_range_bundles.py covers), writes
- registry_bundle_species-<key>_<date>.json  (phenocast-threshold-bundle/1), and
- county_bundle_species-<key>_<date>.json    (phenocast-county-dates/1),
both tagged run_tag "species-<key>" plus $TAG_SUFFIX, if set (they load after the garlic mustard "range" run). All county bundles cite one shared Daymet input
(January-August 2001-2024 at every US county interior point in the forecast domain).

Run:  cd examples && ../.venv/bin/python export_species_bundles.py <2024_Gaz_counties_national.txt> [key ...]
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import adopt_fits as af
import calibrate_plants as cp
import phenocast as pc
import range_fit as rf
import season_forecast as sf
import species_fit as spf
from phenocast.sources import daymet, inaturalist

RUN_DATE = os.environ.get("RUN_DATE", "2026-12-19")  # date stamped on the bundles
SHARED_WX = cp.OUT / "county_daymet_jan-aug_2001-2024.csv.gz"
SPECS = {s[0]: s for s in spf.SPECIES + spf.BATCH2 + spf.BATCH3 + spf.BATCH4 + spf.BATCH5 + spf.BATCH6 + spf.BATCH7 + spf.BATCH8} | af.SPECS
TAG_SUFFIX = os.environ.get("TAG_SUFFIX", "")  # e.g. "-refit": a re-fit gets new registry files, so the old claims stay as history
# Carried by both bundles of a species; the registry then marks its claims low confidence.
CAVEATS = {
    "plumeless_thistle": "Barely better than each site's own usual date (9.5 d vs 9.7 d), and on spring 2026 forecasts ran 4.6 d late on average",
    "perennial_sowthistle": "In regions left out of the fit it misses by 9.3 d, slightly worse than a date-by-latitude line (8.5 d)",
    "meadow_hawkweed": "On spring 2026 barely better than the usual date (6.1 d vs 6.3 d), and in regions left out of the fit no better than a "
                       "date-by-latitude line (6.3 d each)",
}
BY_EYE = ("The photo classifier was trained on photos labelled by eye by an AI model (Claude) as well as people's tags; the same reader "
          "checked its first-flowering dates")
NOTES = {
    "leafy_spurge_virgata": "Fitted on photos iNaturalist files under Euphorbia virgata, its name for most North American leafy spurge. " + BY_EYE,
    "plumeless_thistle": BY_EYE,
    "cypress_spurge": "First-flowering dates from the classifier were checked by eye by an AI model (Claude)",
    "everlasting_pea": BY_EYE + ". Confirmed on spring 2026 (36 cities, 7.2 d vs 8.4 d for the usual date)",
    "false_indigo": "Native to much of eastern and central North America. First-flowering dates from the classifier were checked by eye by an AI model "
                    "(Claude). Confirmed on spring 2026 (16 cities, 6.8 d vs 11.7 d for the usual date)",
    "meadow_hawkweed": "iNaturalist files it under Pilosella caespitosa. First-flowering dates from the classifier were checked by eye by an AI model (Claude)",
    "black_locust": "Native to the Appalachians and Ozarks. Confirmed on spring 2026 (21 cities, 4.7 d vs 14.4 d for the usual date)",
    "star_of_bethlehem": "Only 3 site-years lie south of 35 N, where it ran about nine days early. Confirmed on spring 2026 (11 cities, 5.1 d vs 9.3 d "
                         "for the usual date)",
    "bouncing_bet": "A small gain over the usual date. Confirmed on spring 2026 (57 cities, 7.7 d vs 8.7 d for the usual date)",
    "moth_mullein": "Confirmed on spring 2026 (44 cities, 5.7 d vs 8.4 d for the usual date)",
}
REGISTRY_NAMES = {"leafy_spurge_virgata": "Euphorbia esula", "meadow_hawkweed": "Hieracium caespitosum"}  # the name in the registry and on state lists, where iNaturalist's differs
CHECKS = Path(__file__).parent / "data"  # labels by eye: eye_check/<key>.csv and <key>_hand_labels.csv
NETWORKS = {"base": "range-wide sites", "dense": "dense network: range-wide sites plus smaller cities",
            "south": "dense network plus southern cities", "texas": "dense network plus southern cities and the larger cities of Texas and Oklahoma"}
LABELS = False  # set by --labels: fits from photos labelled by examples/label_flowers


def sha256(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def us_points() -> pd.DataFrame:
    pts = sf.county_points()
    return pts[~pts.geoid.str.startswith("CA")].reset_index(drop=True)


def raw_daymet(c):
    for dy, dx in sf._NUDGES:
        try:
            return daymet.fetch_point(c.lat + dy, c.lon + dx, *sf.HISTORY, units="F", cache_dir=cp.CACHE)
        except (RuntimeError, ValueError):
            continue
    raise RuntimeError(f"no Daymet cell near {c.name}")


def shared_weather(pts) -> Path:
    if not SHARED_WX.exists():
        with open(SHARED_WX, "wb") as fh, gzip.GzipFile(fileobj=fh, mode="wb", compresslevel=9, mtime=0) as gz:
            gz.write(b"geoid,date,tmin_f,tmax_f\n")
            for c in pts.itertuples():
                df = raw_daymet(c).to_dataframe()
                df = df[(df.index.month <= 8) & (df.index.year <= 2024)]
                gz.write("".join(f"{c.geoid},{t:%Y-%m-%d},{r.tmin:.2f},{r.tmax:.2f}\n" for t, r in df.iterrows()).encode())
    return SHARED_WX


def onsets_file(key: str) -> Path:
    return cp.OUT / "species_fit" / (f"{key}_labelled_onsets.csv" if LABELS else f"{key}_onsets.csv")


def threshold_bundle(key: str, summary: pd.Series, e=None, tag: str | None = None, acceptance: str | None = None,
                     caveat: str | None = None, note: str | None = None) -> Path:
    """e, tag, acceptance, caveat and note: for a threshold that is not in the catalogue (broad_dates.py)."""
    e = e or pc.catalog.get(key, "flowering_onset_range")
    tag = tag or f"species-{key}{TAG_SUFFIX}"
    _, common, sci, inat_id, _, window = SPECS[key]
    on = pd.read_csv(onsets_file(key), parse_dates=["onset"])
    inputs = []
    if LABELS:
        lab = spf.LABELS_DIR / f"{key}.csv"
        files = [(f"photos labelled in flower ({common}): people's tags and classifier labels", lab)]
        hand, eye = CHECKS / f"{key}_hand_labels.csv", CHECKS / "eye_check" / f"{key}.csv"
        if hand.exists():
            files.append((f"photos labelled by eye for training ({common})", hand))
        if not (hand.exists() and eye.exists()):  # the shared summary describes classifiers trained on tags
            files.append(("per-species classifier summary (out-of-region precision and recall)", lab.parent.parent / "classifier_summary.csv"))
        files.append((f"photos labelled by eye to check first-flowering dates ({common})", eye) if eye.exists() else
                     ("classifier-only vs tags-only onset agreement", lab.parent.parent / "onset_agreement.csv"))
        for label, f in files:
            inputs.append({"kind": "derived", "label": label, "file": str(f.resolve()), "sha256": sha256(f),
                           "note": "built by examples/label_flowers from iNaturalist observations and photos"})
    elif key in af.FROM_TAGS:  # one table of tagged photos for all sites, not a request per site
        f = af.sf.OUT / "tags" / f"{af.SOUTH[key]}.csv"
        inputs.append({"kind": "derived", "label": f"photos people annotated as in flower ({common})", "file": str(f.resolve()), "sha256": sha256(f),
                       "note": "people's annotations from the iNaturalist API, fetched by examples/south_fit.py; no classifier"})
    for site, g in on.groupby("site"):
        lat, lon = g.lat.iloc[0], g.lon.iloc[0]
        if LABELS or key in af.FROM_TAGS:
            ds = rf.daymet_near(lat, lon)
            inputs.append({"kind": "daymet", "label": site, "file": str(Path(ds.attrs["cache_file"]).resolve()),
                           "sha256": sha256(ds.attrs["cache_file"]), "url": ds.attrs["request_url"],
                           "params": ds.attrs["request_params"], "note": "Daymet single-pixel CSV response as served"})
            continue
        counts = inaturalist.daily_counts(inat_id, lat=lat, lng=lon, radius_km=rf.RADIUS_KM, start=f"{rf.YEARS[0]}-01-01",
                                          end="2026-12-10", annotation=spf.SETTINGS[key]["annotation"],
                                          quality_grade="research,needs_id", cache_dir=cp.CACHE)
        inputs.append({"kind": "inaturalist", "label": f"{site} ({common})", "file": str(Path(counts.attrs["cache_file"]).resolve()),
                       "sha256": sha256(counts.attrs["cache_file"]), "url": counts.attrs["request_url"],
                       "params": counts.attrs["request_params"]})
        ds = rf.daymet_near(lat, lon)
        inputs.append({"kind": "daymet", "label": site, "file": str(Path(ds.attrs["cache_file"]).resolve()),
                       "sha256": sha256(ds.attrs["cache_file"]), "url": ds.attrs["request_url"],
                       "params": ds.attrs["request_params"], "note": "Daymet single-pixel CSV response as served"})
    lo, hi = (float(x) for x in str(summary.near_bases).split("-"))
    entry = {
        "scientific_name": sci, "inaturalist_taxon_id": int(inat_id), "stage": e.stage, "data_source": "iNaturalist",
        "threshold": float(e.threshold), "units": "F", "base": float(e.base), "upper": None, "method": e.method,
        "season_start": e.start, "region_states": sorted({s.split()[-1] for s in on.site}),
        "lat_range": [round(float(on.lat.min()), 2), round(float(on.lat.max()), 2)],
        "n_site_years": int(len(on)), "n_seasons": int(on.season.nunique()),
        "seasons": [int(on.season.min()), int(on.season.max())],
        "loyo_rmse_days": float(summary.loyo_rmse), "baseline_rmse_days": float(summary.calendar_rmse),
        "r": None, "bias_days": float(summary.bias), "plausible_base_range": [lo, hi],
        "loro_rmse_days": float(summary.loro_rmse), "inputs": inputs,
    }
    if key in REGISTRY_NAMES:
        entry["registry_name"] = REGISTRY_NAMES[key]
    if caveat:
        entry["caveat"] = caveat
    if note:
        entry["note"] = note
    bundle = {
        "format": "phenocast-threshold-bundle/1", "generated": RUN_DATE, "run_tag": tag,
        "phenocast_version": pc.__version__,
        "method": {
            "degree_days": f"simple average, base {e.base:g} F, accumulated from {e.start}",
            "weather": "Daymet V4 R1 single-pixel daily tmin/tmax at each site, 2017-2025",
            "onset": (f"5th percentile of the year's iNaturalist photos labelled in flower (research + needs-ID) within "
                      f"50 km, up to {window}: people's 'flowers' annotations where present, elsewhere a per-species "
                      f"classifier (OpenCLIP ViT-B/32 embeddings, logistic regression; each region labelled by a model "
                      f"trained without that region's tags; openly licensed photos only); sites need >= 10 photos a year"
                      if LABELS else
                      f"5th percentile of the year's iNaturalist photos annotated '{spf.SETTINGS[key]['annotation']}' "
                      f"(research + needs-ID) within 50 km, up to {window}; sites need >= 10 photos a year; an onset in "
                      f"the first week of January is treated as censored and dropped"),
            "sites": f"{len(spf.sites(spf.SETTINGS[key]['network']))} eastern sites ({NETWORKS[spf.SETTINGS[key]['network']]})",
            "threshold": "mean cumulative degree-days on the observed onset dates",
            "scoring": "leave-one-year-out and leave-one-region-out; baseline = the same site's mean onset day in its other years",
            "start_and_base": "chosen from a scan of starts (1 Jan, 1 Feb, 1 Mar, 1 Apr) and bases (32-50 F); examples/species_fit.py",
            "acceptance": acceptance or ">= 30 site-years over >= 5 seasons; LOYO below the local calendar; LORO within 1.5 d of LOYO",
        },
        "thresholds": [entry],
    }
    out = cp.OUT / f"registry_bundle_{tag}_{RUN_DATE}.json"
    out.write_text(json.dumps(bundle, indent=1, default=str))
    return out


def county_extras(key: str) -> dict:
    """Optional county-bundle fields: a caveat, and the registry's name where iNaturalist's differs."""
    out = {"caveat": CAVEATS[key]} if key in CAVEATS else {}
    return {**out, "registry_name": REGISTRY_NAMES[key]} if key in REGISTRY_NAMES else out


def county_bundle(key: str, gazetteer: Path, pts: pd.DataFrame, wx: Path) -> Path:
    e = pc.catalog.get(key, "flowering_onset_range")
    _, common, sci, inat_id, _, _ = SPECS[key]
    on = pd.read_csv(onsets_file(key))
    lat0, lat1 = on.lat.min(), on.lat.max()
    rows = []
    for c in pts[pts.lat.between(lat0, lat1)].itertuples():
        ds = raw_daymet(c)
        tmin, tmax = ds.tmin.to_series(), ds.tmax.to_series()
        dd = pd.Series(pc.degree_days(tmin.to_numpy(), tmax.to_numpy(), base=e.base, method=e.method), index=tmin.index)
        dates = pc.event_dates(dd, e.threshold, e.start)
        dates = dates[(dates.index >= 2001) & (dates.index <= 2024)]
        doy = dates.dropna().map(lambda x: x.day_of_year)
        if doy.empty:
            continue
        rows.append({"stage": e.stage, "threshold": float(e.threshold), "state": c.state, "geoid": c.geoid, "name": c.name,
                     "lat": c.lat, "lon": c.lon, "n_years": int(doy.size), "doy_p10": float(np.percentile(doy, 10)),
                     "doy_p50": float(np.percentile(doy, 50)), "doy_p90": float(np.percentile(doy, 90)),
                     "doy_min": int(doy.min()), "year_min": int(doy.idxmin()), "doy_max": int(doy.max()),
                     "year_max": int(doy.idxmax())})
    bundle = {
        **county_extras(key),
        "format": "phenocast-county-dates/1", "generated": RUN_DATE, "run_tag": f"species-{key}{TAG_SUFFIX}",
        "phenocast_version": pc.__version__, "scientific_name": sci, "inaturalist_taxon_id": int(inat_id),
        "period": [2001, 2024],
        "method": {
            "weather": "Daymet V4 R1 single-pixel daily tmin/tmax at each county's Census interior point "
                       "(a nearby land cell where the point falls on water), January-August 2001-2024",
            "dates": f"first day each year that cumulative simple degree-days (base {e.base:g} F, from {e.start}) "
                     f"reach {e.threshold:g}",
            "summary": "10th, 50th and 90th percentiles of day of year across years (numpy linear interpolation)",
            "counties": f"US counties in the forecast domain whose interior point lies within the fitted latitudes "
                        f"({lat0:.1f}-{lat1:.1f} N)",
            "daymet_citation": daymet.CITATION,
        },
        "thresholds": {e.stage: {"stage": e.stage, "threshold": float(e.threshold), "units": "F", "base": float(e.base)}},
        "inputs": [
            {"kind": "daymet", "label": "county interior points, January-August 2001-2024 (shared)",
             "file": str(wx.resolve()), "sha256": sha256(wx), "url": daymet.API_URL,
             "params": {"vars": "tmax,tmin", "start": "2001-01-01", "end": "2025-12-31",
                        "points": "Census 2024 county interior points (INTPTLAT, INTPTLONG)"}},
            {"kind": "census_gazetteer", "label": gazetteer.name, "file": str(gazetteer.resolve()), "sha256": sha256(gazetteer)},
        ],
        "counties": rows,
    }
    out = cp.OUT / f"county_bundle_species-{key}{TAG_SUFFIX}_{RUN_DATE}.json"
    out.write_text(json.dumps(bundle, indent=1))
    return out


def main(gazetteer: Path, keys: list[str]):
    summary = pd.read_csv(cp.OUT / ("species_fit_labelled_summary.csv" if LABELS else "species_fit_summary.csv")).set_index("key")
    if not keys:
        keys = [e.species for e in pc.catalog.events()
                if e.stage == "flowering_onset_range" and e.species != "garlic_mustard"]
    pts = us_points()
    wx = shared_weather(pts)
    print(f"shared Daymet input: {wx.stat().st_size / 1e6:.1f} MB")
    for key in keys:
        t = threshold_bundle(key, summary.loc[f"{key}_labelled" if LABELS else key],
                             caveat=CAVEATS.get(key), note=NOTES.get(key))
        c = county_bundle(key, gazetteer, pts, wx)
        n = len(json.loads(c.read_text())["counties"])
        print(f"{key}: {t.name}, {c.name} ({n} counties)")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    args = sys.argv[2:]
    LABELS = "--labels" in args
    main(Path(sys.argv[1]), [a for a in args if a != "--labels"])
