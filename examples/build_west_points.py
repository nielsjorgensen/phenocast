"""Forecast points for a western species: places where it has been seen flowering.

County centres suit the East; in the West they can sit thousands of feet above where people and
weeds are. Points here are built like west_fit.py's sites, from the species' own flowering sightings
(2017-2025) but closer together: within RADIUS_KM of a dense spot and BAND_M of its elevation, at
least MIN_SEEN sightings. Only regions, latitudes and elevations the threshold was tested in are kept.

Writes examples/data/counties_<species>_west.csv (every tested region, for the draft) and
counties_<species>.csv (the regions published), the forecast's place list: state, geoid, name, lat, lon,
recorded, first_year, plus elev_ft and seen; and examples/data/map_shapes_west.json.

Run:  cd examples && ../.venv/bin/python build_west_points.py <cb_2024_us_county_500k.shp> <lcd_000b21a_e.shp>
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd
import pyproj
import shapefile
from shapely.geometry import Point, shape
from shapely.ops import transform
from shapely.strtree import STRtree

import west_fit as wf
from forecast_species import ST_JOHNS_WORT, ST_JOHNS_WORT_WEST, DATA
from west_data import OUT
from west_page import PROJ, WIDTH, outlines

RADIUS_KM, BAND_M, MIN_SEEN = 20.0, 150.0, 8
REGIONS = ("California", "Inland Northwest", "Northwest coast")  # the Rockies had 12 site-years and ran late
PUBLIC = ("Northwest coast",)  # the only region that clearly held up on spring 2026
# Steep, high places where Open-Meteo runs 28-40 % cooler than Daymet (ratio under 0.75): on spring 2026 the
# one that could be checked was forecast 20 days early in June.
UNRELIABLE = ("P042", "P058", "P107")
STATES = {"06": "CA", "41": "OR", "53": "WA", "16": "ID", "32": "NV", "30": "MT"}


def counties(us: Path, ca: Path):
    """(geometry, name, state) of western counties and British Columbia census divisions."""
    out = []
    r = shapefile.Reader(str(us))
    for i, rec in enumerate(r.iterRecords()):
        if rec["STATEFP"] in STATES:
            out.append((shape(r.shape(i).__geo_interface__), rec["NAMELSAD"], rec["STUSPS"]))
    r = shapefile.Reader(str(ca), encoding="latin-1")
    ll = pyproj.Transformer.from_crs(pyproj.CRS.from_wkt(Path(ca).with_suffix(".prj").read_text()), "EPSG:4326", always_xy=True).transform
    for i, rec in enumerate(r.iterRecords()):
        if rec["PRUID"] in ("59", "48"):
            out.append((transform(ll, shape(r.shape(i).__geo_interface__).simplify(300)), f"{rec['CDNAME']} (Regional district)", {"59": "BC", "48": "AB"}[rec["PRUID"]]))
    return out


def main(us: Path, ca: Path):
    key = ST_JOHNS_WORT.key
    fitted = pd.read_csv(OUT / f"{key}_labelled_onsets.csv")
    fitted = fitted[fitted.region.isin(REGIONS)]
    d = wf.observations(True)
    d = d[(d.key == key) & d.use].reset_index(drop=True)
    wf.RADIUS_KM, wf.BAND_M, wf.MIN_POOL = RADIUS_KM, BAND_M, MIN_SEEN
    pts, _ = wf.build_sites(d)
    n = len(pts)
    pts = pts[pts.region.isin(REGIONS) & pts.lat.between(fitted.lat.min() - 0.5, fitted.lat.max() + 0.5) & (pts.elev <= fitted.elev.max() + BAND_M)]
    print(f"{n} clusters, {len(pts)} inside the tested area ({fitted.lat.min():.1f}-{fitted.lat.max():.1f} N, up to {fitted.elev.max()} m)")
    pts = wf.on_land(pts)
    polys = counties(us, ca)
    tree = STRtree([p[0] for p in polys])
    rows = []
    for i, p in enumerate(pts.sort_values(["lat", "lon"]).itertuples()):
        _, name, st = polys[int(tree.nearest(Point(p.lon, p.lat)))]
        rows.append({"state": st, "geoid": f"P{i:03d}", "name": name, "lat": p.lat, "lon": p.lon, "recorded": 1, "first_year": pd.NA,
                     "elev_ft": int(round(p.elev * 3.281, -1)), "seen": p.pool})
    out = pd.DataFrame(rows)
    out.to_csv(ST_JOHNS_WORT_WEST.counties_file, index=False)
    public = out[[wf.region(a, b) in PUBLIC and g not in UNRELIABLE for g, a, b in zip(out.geoid, out.lat, out.lon)]]  # same ids in both lists
    public.to_csv(ST_JOHNS_WORT.counties_file, index=False)
    print(f"{len(public)} of them published")
    geo = outlines(us, ca)
    xy = {r.geoid: [round((x - geo["x0"]) * geo["k"], 1), round((geo["y1"] - y) * geo["k"], 1)]
          for r in out.itertuples() for x, y in [PROJ.transform(r.lon, r.lat)]}
    (DATA / "map_shapes_west.json").write_text(json.dumps(
        {"viewBox": f"-4 -4 {WIDTH + 8:.0f} {geo['h'] + 8:.0f}", "states": geo["paths"], "labels": geo["labels"], "points": {key: xy}}, separators=(",", ":")))
    print(f"{len(out)} points; by state {out.state.value_counts().to_dict()}; {out.name.nunique()} counties; elevation {out.elev_ft.min()}-{out.elev_ft.max()} ft; "
          f"holding {out.seen.sum()} of {len(d)} sightings")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(Path(sys.argv[1]), Path(sys.argv[2]))
