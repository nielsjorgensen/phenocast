"""Export county dates for Ontario and Quebec census divisions, for every range-wide threshold.

The US county bundles (export_range_bundles.py, export_species_bundles.py) cover US counties
only. This script writes the same phenocast-county-dates/1 bundle for the Ontario and Quebec
census divisions in the forecast domain (examples/data/counties_garlic_mustard.csv, built by
build_counties.py from Statistics Canada's 2021 census division file), with the same
method: Daymet at one point per division (the polygon's representative point), the first
day each year a threshold is reached, and percentiles across 2001-2024. As with the US
counties, a species only gets divisions whose point lies inside the latitudes it was fitted
on; garlic mustard's range-wide threshold covers the whole domain.

For each threshold, writes county_bundle_<tag>-canada_<date>.json (tag "range" for garlic
mustard, "species-<key>" for the others). All of them cite one shared Daymet input
(January-August 2001-2024 at the division points) and the Statistics Canada zip.

Run:  cd examples && ../.venv/bin/python export_canada_county_dates.py <lcd_000b21a_e.zip> [key ...]
"""

from __future__ import annotations

import gzip
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import calibrate_plants as cp
import phenocast as pc
import season_forecast as sf
from export_species_bundles import raw_daymet, sha256
from phenocast.sources import daymet

RUN_DATE = os.environ.get("RUN_DATE", "2026-12-20")
SHARED_WX = cp.OUT / "canada_daymet_jan-aug_2001-2024.csv.gz"
GARLIC_MUSTARD = ("Alliaria petiolata", 56061)  # covered by export_range_bundles.py, not species_fit.py


def canada_points() -> pd.DataFrame:
    pts = sf.county_points()
    return pts[pts.geoid.str.startswith("CA")].reset_index(drop=True)


def shared_weather(pts) -> Path:
    if not SHARED_WX.exists():
        with open(SHARED_WX, "wb") as fh, gzip.GzipFile(fileobj=fh, mode="wb", compresslevel=9, mtime=0) as gz:
            gz.write(b"geoid,date,tmin_f,tmax_f\n")
            for c in pts.itertuples():
                df = raw_daymet(c).to_dataframe()
                df = df[(df.index.month <= 8) & (df.index.year <= 2024)]
                gz.write("".join(f"{c.geoid},{t:%Y-%m-%d},{r.tmin:.2f},{r.tmax:.2f}\n" for t, r in df.iterrows()).encode())
    return SHARED_WX


def fitted_latitudes(e) -> tuple[float, float] | None:
    """The latitudes the threshold was fitted on, as the US county bundles use them (None: whole domain)."""
    if e.species == "garlic_mustard":
        return None
    labelled = "labelled" in (e.source or "")
    on = pd.read_csv(cp.OUT / "species_fit" / (f"{e.species}_labelled_onsets.csv" if labelled else f"{e.species}_onsets.csv"))
    return float(on.lat.min()), float(on.lat.max())


def bundle(e, pts: pd.DataFrame, wx: Path, boundaries: Path) -> Path:
    import species_fit as spf
    specs = {s[0]: s for s in spf.SPECIES + spf.BATCH2 + spf.BATCH3}
    sci, inat_id = GARLIC_MUSTARD if e.species == "garlic_mustard" else specs[e.species][2:4]
    span = fitted_latitudes(e)
    use = pts if span is None else pts[pts.lat.between(*span)]
    rows = []
    for c in use.itertuples():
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
    tag = ("range" if e.species == "garlic_mustard" else f"species-{e.species}{os.environ.get('TAG_SUFFIX', '')}") + "-canada"
    start = pd.Timestamp(f"2001-{e.start}").strftime("%-d %B")
    out = {
        "format": "phenocast-county-dates/1", "generated": RUN_DATE, "run_tag": tag,
        "phenocast_version": pc.__version__, "scientific_name": sci, "inaturalist_taxon_id": int(inat_id),
        "period": [2001, 2024],
        "method": {
            "weather": "Daymet V4 R1 single-pixel daily tmin/tmax at each census division's representative point "
                       "(a nearby land cell where the point falls on water), January-August 2001-2024",
            "dates": f"first day each year that cumulative simple degree-days (base {e.base:g} F, from {start}) "
                     f"reach {e.threshold:g}",
            "summary": "10th, 50th and 90th percentiles of day of year across years (numpy linear interpolation)",
            "counties": "Ontario and Quebec census divisions in the forecast domain (point within about 35-47 N)"
                        + ("" if span is None else f" and within the fitted latitudes ({span[0]:.1f}-{span[1]:.1f} N)"),
            "daymet_citation": daymet.CITATION,
        },
        "thresholds": {e.stage: {"stage": e.stage, "threshold": float(e.threshold), "units": "F", "base": float(e.base)}},
        "inputs": [
            {"kind": "daymet", "label": "census division points, January-August 2001-2024 (shared)",
             "file": str(wx.resolve()), "sha256": sha256(wx), "url": daymet.API_URL,
             "params": {"vars": "tmax,tmin", "start": "2001-01-01", "end": "2025-12-31",
                        "points": "representative point of each 2021 census division polygon (examples/build_counties.py)"}},
            {"kind": "statcan_divisions", "label": boundaries.name, "file": str(boundaries.resolve()),
             "sha256": sha256(boundaries)},
        ],
        "counties": rows,
    }
    path = cp.OUT / f"county_bundle_{tag}_{RUN_DATE}.json"
    path.write_text(json.dumps(out, indent=1))
    return path


def main(boundaries: Path, keys: list[str]):
    events = [e for e in pc.catalog.events() if e.stage == "flowering_onset_range" and (not keys or e.species in keys)]
    pts = canada_points()
    wx = shared_weather(pts)
    print(f"{len(pts)} census divisions; shared Daymet input {wx.stat().st_size / 1e6:.1f} MB")
    for e in events:
        path = bundle(e, pts, wx, boundaries)
        print(f"{e.species}: {path.name} ({len(json.loads(path.read_text())['counties'])} divisions)")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(Path(sys.argv[1]), sys.argv[2:])
