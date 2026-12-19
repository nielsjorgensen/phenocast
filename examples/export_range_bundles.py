"""Export the range-wide garlic mustard threshold and its US county dates for the registry.

Writes two bundles (the formats gen_phenology.py and gen_phenology_county.py read), both
tagged run_tag "range" so they sit beside the earlier Upper Midwest run:

- examples/output/registry_bundle_range_<date>.json  (phenocast-threshold-bundle/1)
  the 1 March threshold with its fit statistics; inputs are the iNaturalist responses and
  Daymet series for the 31 fitting sites.
- examples/output/county_bundle_range_<date>.json    (phenocast-county-dates/1)
  10/50/90 % day of year on which the threshold was reached over 2001-2024, per US county
  in the forecast domain (the registry has no Canadian jurisdictions); input is the Daymet
  March-July series for those counties.

Run:  cd examples && ../.venv/bin/python export_range_bundles.py <2024_Gaz_counties_national.txt>
"""

from __future__ import annotations

import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import calibrate_plants as cp
import phenocast as pc
import range_fit as rf
import season_forecast as sf
from phenocast.sources import daymet, inaturalist

RUN_DATE = "2026-12-19"
TAG = "range"
EVENT = pc.catalog.get("garlic_mustard", "flowering_onset_range")


def sha256(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def threshold_bundle() -> Path:
    onsets = pd.read_csv(cp.OUT / "range_fit_onsets.csv", parse_dates=["onset"])
    d0 = onsets[(onsets.source == "iNaturalist") & (onsets.region != "West")].reset_index(drop=True)
    d, cums = rf.add_weather(d0.drop(columns=["dd_at_onset"], errors="ignore"), rf.BASE, EVENT.start)
    loyo = rf.score(d, cums, "single", "season")
    loro = rf.score(d, cums, "single", "region")
    pred_doy = d.onset.dt.day_of_year + loyo
    scan = pd.read_csv(cp.OUT / "range_fit_scan.csv")
    scan = scan[scan.start == EVENT.start]
    best = scan.single_LOYO.min()
    plausible = scan.loc[scan.single_LOYO <= best + 0.5, "base_F"]

    inputs = []
    for site, g in d.groupby("site"):
        lat, lon = g.lat.iloc[0], g.lon.iloc[0]
        counts = inaturalist.daily_counts(56061, lat=lat, lng=lon, radius_km=rf.RADIUS_KM, start=f"{rf.YEARS[0]}-01-01",
                                          end="2026-12-10", annotation="flowers", quality_grade="research,needs_id",
                                          cache_dir=cp.CACHE)
        inputs.append({"kind": "inaturalist", "label": site, "file": str(Path(counts.attrs["cache_file"]).resolve()),
                       "sha256": sha256(counts.attrs["cache_file"]), "url": counts.attrs["request_url"],
                       "params": counts.attrs["request_params"]})
        ds = daymet.fetch_point(lat, lon, *rf.YEARS, units="F", cache_dir=cp.CACHE)
        inputs.append({"kind": "daymet", "label": site, "file": str(Path(ds.attrs["cache_file"]).resolve()),
                       "sha256": sha256(ds.attrs["cache_file"]), "url": ds.attrs["request_url"],
                       "params": ds.attrs["request_params"], "note": "Daymet single-pixel CSV response as served"})
    regions = sorted(d.region.unique())
    entry = {
        "scientific_name": "Alliaria petiolata", "inaturalist_taxon_id": 56061,
        "stage": EVENT.stage, "data_source": "iNaturalist",
        "threshold": float(EVENT.threshold), "units": "F", "base": float(EVENT.base), "upper": None,
        "method": EVENT.method, "season_start": EVENT.start,
        "region_states": sorted({s.split()[-1] for s in d.site}),
        "lat_range": [round(float(d.lat.min()), 2), round(float(d.lat.max()), 2)],
        "n_site_years": int(len(d)), "n_seasons": int(d.season.nunique()),
        "seasons": [int(d.season.min()), int(d.season.max())],
        "loyo_rmse_days": round(rf.rmse(loyo), 2),
        "baseline_rmse_days": round(rf.rmse(rf.local_calendar(d0)), 2),
        "r": round(float(np.corrcoef(pred_doy.dropna(), d.onset.dt.day_of_year[pred_doy.notna()])[0, 1]), 3),
        "bias_days": round(float(loyo.mean()), 2),
        "plausible_base_range": [float(plausible.min()), float(plausible.max())],
        "loro_rmse_days": round(rf.rmse(loro), 2),
        "regions": regions,
        "inputs": inputs,
    }
    bundle = {
        "format": "phenocast-threshold-bundle/1", "generated": RUN_DATE, "run_tag": TAG,
        "phenocast_version": pc.__version__,
        "method": {
            "degree_days": "simple average, base 32 F, accumulated from 1 March",
            "weather": "Daymet V4 R1 single-pixel daily tmin/tmax at each site, 2017-2025",
            "onset": "5th percentile of the year's iNaturalist photos annotated 'flowers' (research + needs-ID) "
                     "within 50 km, up to 15 July; sites need >= 10 photos a year",
            "threshold": "mean cumulative degree-days on the observed onset dates (catalogue value)",
            "scoring": "leave-one-year-out; leave-one-region-out over " + ", ".join(regions)
                       + "; baseline = the same site's mean onset day in its other years",
            "start_and_base": "1 March and 32 F chosen from a scan of starts (1 Jan, 1 Feb, 1 Mar) and bases (32-50 F)",
            "confirmation": "Nature's Notebook (46 site-years): 1 March start cuts error from 9.7 to 7.1 days",
        },
        "thresholds": [entry],
    }
    out = cp.OUT / f"registry_bundle_{TAG}_{RUN_DATE}.json"
    out.write_text(json.dumps(bundle, indent=1, default=str))
    print(f"threshold bundle: {entry['threshold']} F-days, LOYO {entry['loyo_rmse_days']} d, LORO {entry['loro_rmse_days']} d, "
          f"{len(inputs)} input files -> {out}")
    return out


def _raw_daymet(c):
    """The cached Daymet series behind sf._daymet_dd (same nearby-cell fallback)."""
    for dy, dx in sf._NUDGES:
        try:
            return daymet.fetch_point(c.lat + dy, c.lon + dx, *sf.HISTORY, units="F", cache_dir=cp.CACHE)
        except (RuntimeError, ValueError):
            continue
    raise RuntimeError(f"no Daymet cell near {c.name}")


def county_bundle(gazetteer: Path) -> Path:
    pts = sf.county_points()
    pts = pts[~pts.geoid.str.startswith("CA")]  # the registry has no Canadian jurisdictions
    rows = []
    wx_file = cp.OUT / f"county_daymet_{TAG}_mar-jul_2001-2024.csv.gz"
    with gzip.open(wx_file, "wt", newline="") as fh:
        fh.write("geoid,date,tmin_f,tmax_f\n")
        for c in pts.itertuples():
            dd = sf._daymet_dd(c)
            dates = pc.event_dates(dd, EVENT.threshold, EVENT.start)
            dates = dates[(dates.index >= 2001) & (dates.index <= 2024)]
            doy = dates.dropna().map(lambda x: x.day_of_year)
            rows.append({"stage": EVENT.stage, "threshold": float(EVENT.threshold), "state": c.state, "geoid": c.geoid,
                         "name": c.name, "lat": c.lat, "lon": c.lon, "n_years": int(doy.size),
                         "doy_p10": float(np.percentile(doy, 10)), "doy_p50": float(np.percentile(doy, 50)),
                         "doy_p90": float(np.percentile(doy, 90)), "doy_min": int(doy.min()), "year_min": int(doy.idxmin()),
                         "doy_max": int(doy.max()), "year_max": int(doy.idxmax())})
            s = _raw_daymet(c).to_dataframe()
            s = s[(s.index.month >= 3) & (s.index.month <= 7) & (s.index.year <= 2024)]
            for t, r in s.iterrows():
                fh.write(f"{c.geoid},{t:%Y-%m-%d},{r.tmin:.2f},{r.tmax:.2f}\n")
    bundle = {
        "format": "phenocast-county-dates/1", "generated": RUN_DATE, "run_tag": TAG,
        "phenocast_version": pc.__version__, "scientific_name": "Alliaria petiolata", "inaturalist_taxon_id": 56061,
        "period": [2001, 2024],
        "method": {
            "weather": "Daymet V4 R1 single-pixel daily tmin/tmax at each county's Census interior point "
                       "(a nearby land cell where the point falls on water), March-July 2001-2024",
            "dates": "first day each year that cumulative simple degree-days (base 32 F, from 1 March) reach 647",
            "summary": "10th, 50th and 90th percentiles of day of year across years (numpy linear interpolation)",
            "counties": "US counties whose interior point lies within about 35-47 N and east of 97 W",
            "daymet_citation": daymet.CITATION,
        },
        "thresholds": {EVENT.stage: {"stage": EVENT.stage, "threshold": float(EVENT.threshold), "units": "F",
                                     "base": float(EVENT.base)}},
        "inputs": [
            {"kind": "daymet", "label": f"county interior points, March-July 2001-2024 ({TAG})",
             "file": str(wx_file.resolve()), "sha256": sha256(wx_file), "url": daymet.API_URL,
             "params": {"vars": "tmax,tmin", "start": "2001-01-01", "end": "2025-12-31",
                        "points": "Census 2024 county interior points (INTPTLAT, INTPTLONG)"}},
            {"kind": "census_gazetteer", "label": gazetteer.name, "file": str(gazetteer.resolve()), "sha256": sha256(gazetteer)},
        ],
        "counties": rows,
    }
    out = cp.OUT / f"county_bundle_{TAG}_{RUN_DATE}.json"
    out.write_text(json.dumps(bundle, indent=1))
    print(f"county bundle: {len(rows)} US counties, Daymet input {wx_file.stat().st_size / 1e6:.1f} MB -> {out}")
    return out


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    threshold_bundle()
    county_bundle(Path(sys.argv[1]))
