"""Build simplified county and state outlines for the forecast page (run once).

Reads the Census cartographic boundary file (cb_2024_us_county_500k.shp, public domain),
keeps the six states the garlic mustard threshold was fitted in, projects to an Albers
equal-area conic centred on the region, simplifies, scales to an SVG view box, and writes
examples/data/map_shapes.json:

    {"viewBox": "0 0 W H",
     "counties": {geoid: {"d": path, "name": ..., "state": ..., "in_range": bool}},
     "states":   {abbr: path},
     "labels":   {abbr: [x, y]}}

Needs the optional tools `pyshp` and `shapely` (only for this script).

Run:  cd examples && ../.venv/bin/python build_map_shapes.py <path to cb_2024_us_county_500k.shp>
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import shapefile  # pyshp
from shapely.geometry import MultiPolygon, Polygon, shape
from shapely.ops import transform, unary_union

STATES = {"17": "IL", "18": "IN", "26": "MI", "27": "MN", "39": "OH", "55": "WI"}
WIDTH = 960.0
SIMPLIFY_M = 900.0  # metres, in projected space
HERE = Path(__file__).parent

# Albers equal-area conic (sphere), standard parallels 40 and 46 N, centred at 88 W.
R = 6371000.0
PHI1, PHI2, PHI0, LAM0 = map(math.radians, (40.0, 46.0, 38.0, -88.0))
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


def path_d(geom, fx, fy) -> str:
    polys = geom.geoms if isinstance(geom, MultiPolygon) else [geom]
    parts = []
    for poly in polys:
        for ring in [poly.exterior, *poly.interiors]:
            pts = [(fx(x), fy(y)) for x, y in ring.coords[:-1]]
            if len(pts) < 3:
                continue
            parts.append("M" + "L".join(f"{x:.1f},{y:.1f}" for x, y in pts) + "Z")
    return "".join(parts)


def main(shp: Path):
    in_range = set(
        line.split(",")[1] for line in (HERE / "data" / "counties_garlic_mustard.csv").read_text().splitlines()[1:]
    )
    reader = shapefile.Reader(str(shp))
    fields = [f[0] for f in reader.fields[1:]]
    counties = {}
    for rec, shp_ in zip(reader.iterRecords(), reader.iterShapes()):
        r = dict(zip(fields, rec))
        if r["STATEFP"] not in STATES:
            continue
        geom = transform(albers, shape(shp_.__geo_interface__))
        counties[r["GEOID"]] = (r["NAMELSAD"], STATES[r["STATEFP"]], geom)

    allgeom = unary_union([g for _, _, g in counties.values()])
    minx, miny, maxx, maxy = allgeom.bounds
    k = WIDTH / (maxx - minx)
    height = (maxy - miny) * k
    fx = lambda x: (x - minx) * k  # noqa: E731
    fy = lambda y: (maxy - y) * k  # noqa: E731

    out = {"viewBox": f"0 0 {WIDTH:.0f} {height:.0f}", "counties": {}, "states": {}, "labels": {},
           "source": "U.S. Census Bureau, 2024 cartographic boundary file, counties 1:500,000 (public domain)",
           "projection": "Albers equal-area conic, standard parallels 40N and 46N, central meridian 88W"}
    for geoid, (name, st, geom) in sorted(counties.items()):
        g = geom.simplify(SIMPLIFY_M, preserve_topology=True)
        out["counties"][geoid] = {"d": path_d(g, fx, fy), "name": name, "state": st, "in_range": geoid in in_range}
    for st in sorted(set(STATES.values())):
        g = unary_union([geom for _, s, geom in counties.values() if s == st]).buffer(0)
        g = g.simplify(SIMPLIFY_M * 1.5, preserve_topology=True)
        out["states"][st] = path_d(g, fx, fy)
        # label at the largest piece's representative point (Michigan's lower peninsula, not the UP)
        biggest = max(g.geoms, key=lambda p: p.area) if isinstance(g, MultiPolygon) else g
        pt = biggest.representative_point()
        out["labels"][st] = [round(fx(pt.x), 1), round(fy(pt.y), 1)]

    dest = HERE / "data" / "map_shapes.json"
    dest.write_text(json.dumps(out, separators=(",", ":")))
    n_in = sum(c["in_range"] for c in out["counties"].values())
    print(f"{len(out['counties'])} counties ({n_in} in range), {len(out['states'])} states, "
          f"viewBox {out['viewBox']}, {dest.stat().st_size / 1024:.0f} KB -> {dest}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(Path(sys.argv[1]))
