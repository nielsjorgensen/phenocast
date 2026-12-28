"""Build simplified county and state outlines for the forecast page (run once).

Reads the Census cartographic boundary file (cb_2024_us_county_500k.shp, public domain),
keeps every county whose interior lies inside BBOX (a margin around the forecast domain, so
the edge of the forecast shows), projects to an Albers equal-area conic centred on the
region, simplifies, scales to an SVG view box, and writes
examples/data/map_shapes.json:

    {"viewBox": "0 0 W H",
     "counties": {geoid: {"d": path, "name": ..., "state": ..., "in_range": bool}},
     "states":   {abbr: path},
     "labels":   {abbr: [x, y]}}

Needs the optional tools `pyshp` and `shapely` (only for this script).

With a Statistics Canada census division file (lcd_000b21a_e.shp), Ontario and Quebec
divisions inside BBOX are drawn too (see canada_divisions.py).

Run:  cd examples && ../.venv/bin/python build_map_shapes.py <cb_2024_us_county_500k.shp> [lcd_000b21a_e.shp] [--south | --us]
With --south the map runs down to the Gulf and Florida and goes to map_shapes_south.json; with --us it covers the lower 48 states and
goes to map_shapes_us.json, for the local species explorer.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import shapefile  # pyshp
from shapely.geometry import MultiPolygon, Polygon, shape
from shapely.ops import transform, unary_union

BBOX = {"lat": (33.8, 48.0), "lon": (-98.5, -66.5)}  # interior points inside this are drawn
WIDTH = 960.0
SIMPLIFY_M = 1600.0  # metres, in projected space
MIN_LABEL_COUNTIES = 8  # label a state only if this many of its counties have forecasts
MIN_LABEL_AREA_KM2 = 30000  # and only if it is big enough for a label to fit
HERE = Path(__file__).parent

# Albers equal-area conic (sphere), standard parallels 37 and 45 N, centred at 83 W.
R = 6371000.0
US = "--us" in sys.argv  # the lower 48 states: a wider box, and the projection usual for the whole country
PARALLELS = (29.5, 45.5, 37.5, -96.0) if US else (37.0, 45.0, 38.0, -83.0)
PHI1, PHI2, PHI0, LAM0 = map(math.radians, PARALLELS)
N = (math.sin(PHI1) + math.sin(PHI2)) / 2
C = math.cos(PHI1) ** 2 + 2 * N * math.sin(PHI1)
RHO0 = R * math.sqrt(C - 2 * N * math.sin(PHI0)) / N


def albers(lon, lat, z=None):
    lon = [lon] if isinstance(lon, float) else lon
    lat = [lat] if isinstance(lat, float) else lat
    xs, ys = [], []
    for lo, la in zip(lon, lat):
        rho = R * math.sqrt(C - 2 * N * math.sin(math.radians(la))) / N
        theta = N * (math.radians(lo) - LAM0)
        xs.append(rho * math.sin(theta))
        ys.append(RHO0 - rho * math.cos(theta))
    return xs, ys


DIGITS = 2 if US else 1
MIN_PART_KM2 = 8.0  # islands and holes smaller than this are invisible at map scale


def path_d(geom, fx, fy) -> str:
    polys = geom.geoms if isinstance(geom, MultiPolygon) else [geom]
    polys = [p for p in polys if p.area / 1e6 >= MIN_PART_KM2] or [max(polys, key=lambda p: p.area)]
    parts = []
    for poly in polys:
        holes = [r for r in poly.interiors if Polygon(r).area / 1e6 >= MIN_PART_KM2]
        for ring in [poly.exterior, *holes]:
            pts = [(fx(x), fy(y)) for x, y in ring.coords[:-1]]
            if len(pts) < 3:
                continue
            parts.append("M" + "L".join(f"{x:.{DIGITS}f},{y:.{DIGITS}f}" for x, y in pts) + "Z")
    return "".join(parts)


def main(shp: Path, canada_shp: Path | None = None, south: bool = False):
    if south:
        BBOX["lat"] = (24.0, BBOX["lat"][1])
    if US:
        BBOX.update(lat=(24.0, 49.6), lon=(-125.0, -66.5))
    in_range = set(
        line.split(",")[1] for line in (HERE / "data" / "counties_garlic_mustard.csv").read_text().splitlines()[1:]
    )
    reader = shapefile.Reader(str(shp))
    fields = [f[0] for f in reader.fields[1:]]
    counties = {}
    for rec, shp_ in zip(reader.iterRecords(), reader.iterShapes()):
        r = dict(zip(fields, rec))
        g = shape(shp_.__geo_interface__)
        pt = g.representative_point()
        if not (BBOX["lat"][0] <= pt.y <= BBOX["lat"][1] and BBOX["lon"][0] <= pt.x <= BBOX["lon"][1]):
            continue
        counties[r["GEOID"]] = (r["NAMELSAD"], r["STUSPS"], transform(albers, g))
    if canada_shp is not None:
        from canada_divisions import load

        for geoid, name, prov, g in load(canada_shp):
            pt = g.representative_point()
            if BBOX["lat"][0] <= pt.y <= BBOX["lat"][1] and BBOX["lon"][0] <= pt.x <= BBOX["lon"][1]:
                counties[geoid] = (name, prov, transform(albers, g))

    b = [g.bounds for _, _, g in counties.values()]
    minx, miny, maxx, maxy = min(x[0] for x in b), min(x[1] for x in b), max(x[2] for x in b), max(x[3] for x in b)
    if US:  # drawn zoomed in, so neighbours must keep sharing their borders, and states must follow their counties'
        from shapely import coverage_simplify

        ids = list(counties)
        counties = {i: (*counties[i][:2], g) for i, g in zip(ids, coverage_simplify([counties[i][2] for i in ids], 1100.0))}
    k = WIDTH / (maxx - minx)
    height = (maxy - miny) * k
    fx = lambda x: (x - minx) * k  # noqa: E731
    fy = lambda y: (maxy - y) * k  # noqa: E731

    out = {"viewBox": f"0 0 {WIDTH:.0f} {height:.0f}", "counties": {}, "states": {}, "labels": {},
           "source": "U.S. Census Bureau, 2024 cartographic boundary file, counties 1:500,000 (public domain); "
                     "Statistics Canada, 2021 census division boundary file (Open Government Licence - Canada)",
           "projection": f"Albers equal-area conic, standard parallels {PARALLELS[0]:g}N and {PARALLELS[1]:g}N, central meridian {-PARALLELS[3]:g}W",
           "scale": {"k": k, "minx": minx, "maxy": maxy, "parallels": PARALLELS}}  # map units from projected metres: (x - minx) k, (maxy - y) k
    for geoid, (name, st, geom) in sorted(counties.items()):
        g = geom if US else geom.simplify(SIMPLIFY_M, preserve_topology=True)
        out["counties"][geoid] = {"d": path_d(g, fx, fy), "name": name, "state": st, "in_range": geoid in in_range}
    for st in sorted({s for _, s, _ in counties.values()}):
        members = [geom for _, s, geom in counties.values() if s == st]
        g = unary_union(members).buffer(0)
        g = g if US else g.simplify(SIMPLIFY_M * 1.5, preserve_topology=True)
        out["states"][st] = path_d(g, fx, fy)
        n_in = sum(1 for gid, (_, s, _) in counties.items() if s == st and (south or US or gid in in_range))
        if n_in < MIN_LABEL_COUNTIES or g.area / 1e6 < MIN_LABEL_AREA_KM2:
            continue
        # label at the largest piece's representative point (Michigan's lower peninsula, not the UP)
        biggest = max(g.geoms, key=lambda p: p.area) if isinstance(g, MultiPolygon) else g
        pt = biggest.representative_point()
        out["labels"][st] = [round(fx(pt.x), 1), round(fy(pt.y), 1)]

    dest = HERE / "data" / ("map_shapes_us.json" if US else "map_shapes_south.json" if south else "map_shapes.json")
    dest.write_text(json.dumps(out, separators=(",", ":")))
    n_in = sum(c["in_range"] for c in out["counties"].values())
    print(f"{len(out['counties'])} counties ({n_in} in range), {len(out['states'])} states, "
          f"viewBox {out['viewBox']}, {dest.stat().st_size / 1024:.0f} KB -> {dest}")


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if a not in ("--south", "--us")]
    if len(args) not in (1, 2):
        sys.exit(__doc__)
    main(Path(args[0]), Path(args[1]) if len(args) == 2 else None, "--south" in sys.argv)
