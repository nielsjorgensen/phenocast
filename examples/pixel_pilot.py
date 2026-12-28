"""Dates by 4 km pixel instead of by county: a pilot in the southern Appalachians (rules in docs/PIXEL_PILOT_PROTOCOL.md).

Weather is gridMET (Abatzoglou 2013, public domain), January-August 2001-2024, one NetCDF per variable and year in output/gridmet, from the
University of Idaho's subset service (thredds.northwestknowledge.net, north=37.3 south=34.8 west=-84.5 east=-81.5).

Run:  cd examples && ../.venv-label/bin/python pixel_pilot.py convert                  # NetCDF to output/gridmet/pilot.npz (needs scipy)
      cd examples && ../.venv/bin/python pixel_pilot.py <cb_2024_us_county_500k.shp>   # dates, spread within counties, photo test
      cd examples && ../.venv/bin/python pixel_pilot.py page <the same file>           # local map, output/explorer/pixels.html
      ... with --newengland for the repeat there (files in output/gridmet/newengland), and pixel_pilot.py together for both areas
      ... with --area central or --area north for the areas between them, dates only; pixel_pilot.py fetch downloads an area's weather,
      and pixel_pilot.py dates <shp> works out an area's dates again after species are added, without repeating the photo test
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).parent
BASE = HERE / "output" / "gridmet"
BOXES = {"south": (34.8, 37.3, -84.5, -81.5), "newengland": (42.5, 45.0, -73.5, -70.5), "central": (37.3, 41.0, -82.5, -77.0), "north": (41.0, 45.0, -79.0, -73.5)}  # S, N, W, E


def folders() -> dict[str, Path]:
    return {a: BASE if a == "south" else BASE / a for a in BOXES}


AREA = "south"
if "--newengland" in sys.argv:  # the repeat
    sys.argv.remove("--newengland")
    AREA = "newengland"
if "--area" in sys.argv:
    i = sys.argv.index("--area")
    AREA = sys.argv[i + 1]
    del sys.argv[i:i + 2]
FOLDER = folders()[AREA]
YEARS = range(2001, 2025)
# model key: folder of its classified photos
PHOTOS = {"black_locust": "batch7", "false_indigo": "batch7", "meadow_hawkweed": "batch7", "water_forgetmenot": "batch7", "bouncing_bet": "south",
          "moth_mullein": "south", "everlasting_pea": "south", "yellow_flag_iris": "scale"}
BEFORE, AFTER, BLOCK, RESAMPLES = 45, 20, 0.1, 1000


def fetch():
    """Weather of one area, a file per variable and year; finished files are kept, so it can be stopped and run again."""
    import time
    import urllib.request

    south, north, west, east = BOXES[AREA]
    FOLDER.mkdir(parents=True, exist_ok=True)
    total = 0
    for y in YEARS:
        for short, var in (("tmmn", "daily_minimum_temperature"), ("tmmx", "daily_maximum_temperature")):
            path = FOLDER / f"{short}_{y}.nc"
            if not path.exists():
                url = (f"http://thredds.northwestknowledge.net:8080/thredds/ncss/grid/agg_met_{short}_1979_CurrentYear_CONUS.nc?var={var}&north={north}&south={south}&west={west}&east={east}"
                       f"&horizStride=1&time_start={y}-01-01T00:00:00Z&time_end={y}-08-31T00:00:00Z&timeStride=1&accept=netcdf")
                for attempt in range(4):
                    try:
                        with urllib.request.urlopen(url, timeout=120) as r:
                            body = r.read()
                        if body[:3] != b"CDF":
                            raise ValueError("not a NetCDF file")
                        break
                    except (OSError, ValueError) as e:
                        print(f"  {path.name}: {type(e).__name__}, again", flush=True)
                        time.sleep(10 * (attempt + 1))
                else:
                    raise SystemExit(f"{path.name} failed four times; run again later")
                part = path.with_suffix(".part")
                part.write_bytes(body)
                part.rename(path)
                time.sleep(1)
            total += path.stat().st_size
        print(y, f"{total / 1e6:.0f} MB", flush=True)


def convert():
    from scipy.io import netcdf_file

    out = {}
    for name, var in (("tmin", "daily_minimum_temperature"), ("tmax", "daily_maximum_temperature")):
        for y in YEARS:
            with netcdf_file(FOLDER / f"{'tmmn' if name == 'tmin' else 'tmmx'}_{y}.nc", "r", mmap=False) as f:
                v = f.variables[var]
                raw = v.data.astype(">u2" if v.data.dtype.itemsize == 2 else v.data.dtype).astype("float64")
                kelvin = np.where(raw == 32767, np.nan, raw * float(getattr(v, "scale_factor", 1)) + float(getattr(v, "add_offset", 0)))
                days = pd.Timestamp("1900-01-01") + pd.to_timedelta(f.variables["day"].data.astype(float), unit="D")
                assert days[0] == pd.Timestamp(y, 1, 1) and days[-1] == pd.Timestamp(y, 8, 31) and len(days) == len(pd.date_range(days[0], days[-1])), y
                out[f"{name}_{y}"] = ((kelvin - 273.15) * 9 / 5 + 32).astype("float32")
                lat, lon = f.variables["lat"].data.astype(float), f.variables["lon"].data.astype(float)
    np.savez(FOLDER / "pilot.npz", lat=lat, lon=lon, **out)
    a = np.stack([out[f"tmin_{y}"][:120] for y in YEARS])
    print("cells", len(lat), "x", len(lon), "missing share", float(np.isnan(a).mean()), "tmin F", np.nanmin(a), np.nanmax(a))


def dates(weather, model) -> np.ndarray:
    """Day of year the threshold is reached: years x lat x lon (NaN if not by 31 August)."""
    import phenocast as pc

    out = []
    for y in YEARS:
        lo, hi = weather[f"tmin_{y}"], weather[f"tmax_{y}"]
        first = pd.Timestamp(f"{y}-{model.start}").day_of_year
        dd = pc.degree_days(lo[first - 1:], hi[first - 1:], base=model.base, method="simple")
        reached = np.cumsum(dd, axis=0) >= model.threshold
        out.append(np.where(reached.any(axis=0), reached.argmax(axis=0) + first, np.nan))
    return np.stack(out)


def models() -> pd.DataFrame:
    """Every eastern model: weather models and typical dates."""
    from species_explorer import observed_vs_predicted, species_list

    return pd.DataFrame([{"error": observed_vs_predicted(s)[2], "key": s["event"].species, "name": s["event"].common_name, "base": float(s["event"].base), "start": s["event"].start,
                          "threshold": float(s["event"].threshold), "broad": s["broad"], "lo": s["onsets"].lat.min(), "hi": s["onsets"].lat.max(),
                          "daymet": {c["geoid"]: c["doy_p50"] for c in s["counties"]}} for s in species_list()]).set_index("key")


def counties(shapefile_path: str, lat, lon):
    """County of every pixel centre, the county polygons that touch the area, and each county's pixel nearest its Census interior point."""
    import shapefile
    from shapely.geometry import Point, box, shape
    from shapely.strtree import STRtree

    area, recs = box(lon.min(), lat.min(), lon.max(), lat.max()), []
    for r in shapefile.Reader(shapefile_path).iterShapeRecords():
        x0, y0, x1, y1 = r.shape.bbox
        if x1 > lon.min() and x0 < lon.max() and y1 > lat.min() and y0 < lat.max():
            recs.append((r.record["GEOID"], f"{r.record['NAME']}, {r.record['STUSPS']}", shape(r.shape.__geo_interface__)))
    tree = STRtree([p for *_, p in recs])

    def where(x, y):
        hit = [i for i in tree.query(Point(x, y)) if recs[i][2].covers(Point(x, y))]
        return recs[hit[0]][0] if hit else None

    grid = np.array([[where(x, y) for x in lon] for y in lat], dtype=object)
    return recs, grid, where, area


def centres(recs, lat, lon) -> dict[str, tuple[int, int]]:
    from county_dates import load_counties

    gaz = load_counties(HERE.parents[1] / "invasive-plant-registry" / "snapshots" / "census" / "2024_Gaz_counties_national.txt").set_index("geoid")
    out, half = {}, abs(lat[1] - lat[0]) / 2
    for g, *_ in recs:
        la, lo = gaz.lat[g], gaz.lon[g]
        if lat.min() - half <= la <= lat.max() + half and lon.min() - half <= lo <= lon.max() + half:
            out[g] = (int(abs(lat - la).argmin()), int(abs(lon - lo).argmin()))
    return out


def logistic(X, y, w, steps=30):
    b = np.zeros(X.shape[1])
    ridge = 1e-6 * np.eye(X.shape[1])
    for _ in range(steps):
        p = 1 / (1 + np.exp(-np.clip(X @ b, -30, 30)))
        step = np.linalg.solve(X.T @ (X * (w * p * (1 - p))[:, None]) + ridge, X.T @ (w * (y - p)) - ridge @ b)
        b += step
        if abs(step).max() < 1e-8:
            break
    return b


def ratio(d: pd.DataFrame, w=None) -> float:
    levels = pd.get_dummies(d.key).to_numpy(float)
    b = logistic(np.column_stack([d.since, d.offset, levels]), d.label.to_numpy(float), np.ones(len(d)) if w is None else w)
    return -b[1] / b[0]


def photo_table(m, D, grid_of, centre, lat, lon) -> pd.DataFrame:
    rows, half = [], abs(lat[1] - lat[0]) / 2
    for key, folder in PHOTOS.items():
        d = pd.read_csv(HERE / "output" / "label_flowers" / folder / "labelled" / f"{key}.csv", parse_dates=["observed_on"]).drop_duplicates("id")
        d = d[d.lat.between(lat.min() - half, lat.max() + half) & d.lng.between(lon.min() - half, lon.max() + half) & d.observed_on.dt.year.between(2017, 2024) & d.label.isin([0, 1])]
        for r in d.itertuples():
            g = grid_of(r.lng, r.lat)
            if g not in centre:
                continue
            Y = D[key][r.observed_on.year - YEARS[0]]
            i, j = int(abs(lat - r.lat).argmin()), int(abs(lon - r.lng).argmin())
            rows.append((key, r.id, g, r.lat, r.lng, int(r.label), r.observed_on.day_of_year, Y[i, j], Y[centre[g]]))
    t = pd.DataFrame(rows, columns=["key", "id", "geoid", "lat", "lng", "label", "day", "pixel", "county"]).dropna()
    t["since"], t["offset"] = t.day - t.county, t.pixel - t.county
    t["block"] = (t.lat // BLOCK).astype(int).astype(str) + "_" + (t.lng // BLOCK).astype(int).astype(str)
    return t


def main(shp: str, photos: bool = True):
    W = np.load(FOLDER / "pilot.npz")
    weather = {k: W[k] for k in W.files}
    lat, lon, m = weather["lat"], weather["lon"], models()
    recs, grid, where, _ = counties(shp, lat, lon)
    centre = centres(recs, lat, lon)
    D = {k: dates(weather, r) for k, r in m.iterrows()}
    rows = []
    for k, r in m.iterrows():
        med = np.nanmedian(np.where(np.isnan(D[k]).mean(axis=0) > 1 / 6, np.nan, D[k]), axis=0)  # as for counties: reached in 20 of 24 years
        full = [g for g in centre if (grid == g).sum() >= 20]
        spread = pd.Series({g: np.nanpercentile(med[grid == g], 90) - np.nanpercentile(med[grid == g], 10) for g in full if np.isfinite(med[grid == g]).all()})
        gm = pd.Series({g: med[c] - r.daymet[g] for g, c in centre.items() if g in r.daymet})
        rows.append({"key": k, "broad": r.broad, "dates_from": np.nanmin(med), "to": np.nanmax(med), "spread_median": spread.median(), "spread_max": spread.max(), "counties": len(spread),
                     "model_error": r.error, "wide_counties": int((spread > r.error).sum()), "gridmet_minus_daymet": gm.mean(), "rmse_vs_daymet": float(np.sqrt((gm**2).mean()))})
    s = pd.DataFrame(rows)
    s.to_csv(FOLDER / "pilot_summary.csv", index=False)
    pd.set_option("display.width", 220, "display.max_columns", 20)
    print(s.round(1).to_string(index=False))
    np.savez_compressed(FOLDER / "pilot_dates.npz", lat=lat, lon=lon, county=np.where(grid == None, "", grid).astype("U5"), **{k: v.astype("float32") for k, v in D.items()})  # noqa: E711

    if not photos or AREA not in AREAS:  # no third area for the photo test, and the first two are not tested again
        print("\ndates only: no photo test")
        return
    t = photo_table(m, D, where, centre, lat, lon)
    t.to_csv(FOLDER / "pilot_photos.csv", index=False)
    u = t[t.since.between(-BEFORE, AFTER)].reset_index(drop=True)
    print(f"\nphotos in the area {len(t)}, in the window {len(u)}, in flower {u.label.mean():.0%}, pixel and county 5+ days apart {(u.offset.abs() >= 5).sum()}, blocks {u.block.nunique()}")
    r, rng = ratio(u), np.random.default_rng(1)
    code, blocks = pd.factorize(u.block)
    boot = [ratio(u, np.bincount(rng.integers(0, len(blocks), len(blocks)), minlength=len(blocks))[code].astype(float)) for _ in range(RESAMPLES)]
    lo, hi = np.percentile(boot, [2.5, 97.5])
    enough = len(u) >= 300 and (u.offset.abs() >= 5).sum() >= 30
    print(f"r = {r:.2f} (95 % {lo:.2f} to {hi:.2f}): " + ("inconclusive, too few photos" if not enough else "PASS" if 0.5 <= r <= 1.5 and lo > 0 else "FAIL"))
    for k, g in u.groupby("key"):
        print(f"  {k}: {len(g)} photos, {(g.offset.abs() >= 5).sum()} apart, r {ratio(g):.2f}")
    top = u.key.value_counts().index[0]
    print(f"  without {top}: r {ratio(u[u.key != top].reset_index(drop=True)):.2f}")


def together():
    """Both areas in one regression, a level for each species in each area. Reported only; it decides nothing."""
    base = HERE / "output" / "gridmet"
    t = pd.concat([pd.read_csv(f / "pilot_photos.csv").assign(area=a) for a, f in (("south", base), ("new england", base / "newengland"))])
    u = t[t.since.between(-BEFORE, AFTER)].reset_index(drop=True)
    u["key"] = u.area + " " + u.key
    rng = np.random.default_rng(1)
    code, blocks = pd.factorize(u.block)
    boot = [ratio(u, np.bincount(rng.integers(0, len(blocks), len(blocks)), minlength=len(blocks))[code].astype(float)) for _ in range(RESAMPLES)]
    print(f"both areas: {len(u)} photos, {(u.offset.abs() >= 5).sum()} apart, r = {ratio(u):.2f} (95 % {np.percentile(boot, 2.5):.2f} to {np.percentile(boot, 97.5):.2f})")


AREAS = {"newengland": ("New England hills", True, "r = 0.99, 95 % range 0.47 to 1.64, 961 photos",
                        [("Burlington", 44.48, -73.21), ("Rutland", 43.61, -72.97), ("Hanover", 43.70, -72.29), ("Concord", 43.21, -71.54), ("Berlin", 44.47, -71.18)]),
         "south": ("Southern Appalachians", False, "r = 1.54, 95 % range 0.81 to 2.41, 849 photos",
                   [("Asheville", 35.60, -82.55), ("Knoxville", 35.96, -83.92), ("Johnson City", 36.31, -82.35), ("London KY", 37.13, -84.08)])}


UNTESTED = {"north": ("Northern Appalachians", None, "", [("Albany", 42.65, -73.75), ("Syracuse", 43.05, -76.15), ("Scranton", 41.41, -75.66), ("Williamsport", 41.24, -77.00), ("Lake Placid", 44.28, -73.98)]),
            "central": ("Central Appalachians", None, "", [("Pittsburgh", 40.44, -79.99), ("Morgantown", 39.63, -79.96), ("Charleston WV", 38.35, -81.63), ("Roanoke", 37.27, -79.94), ("Harrisonburg", 38.45, -78.87)])}


def area_data(folder: Path, shp: str, m: pd.DataFrame) -> dict:
    """One area for the map page: outlines, which county each pixel is in, and every species' middle date per pixel (one byte each, 0 = none)."""
    import base64

    from shapely.geometry import box
    from shapely.ops import unary_union

    W, s = np.load(folder / "pilot_dates.npz"), pd.read_csv(folder / "pilot_summary.csv").set_index("key")
    lat, lon, grid = W["lat"], W["lon"], W["county"]
    step, cell = abs(lat[1] - lat[0]), 10.0
    cw = cell * np.cos(np.radians(lat.mean()))
    west, north = lon.min() - step / 2, lat.max() + step / 2
    frame = box(west, lat.min() - step / 2, lon.max() + step / 2, north)
    recs = [(g, n, p.intersection(frame)) for g, n, p in counties(shp, lat, lon)[0]]
    recs = [r for r in recs if not r[2].is_empty]
    centre, codes = centres(recs, lat, lon), [g for g, *_ in recs]

    def path(poly):
        parts = [q for q in getattr(poly, "geoms", [poly]) if q.geom_type == "Polygon"]
        return "".join("M" + "L".join(f"{(x - west) / step * cw:.1f},{(north - y) / step * cell:.1f}" for x, y, *_ in q.simplify(0.004).exterior.coords) + "Z" for q in parts)

    states = {}
    for _, n, p in recs:
        states.setdefault(n[-2:], []).append(p.buffer(1e-5))
    species = {}
    for key, r in m.iterrows():
        med = np.nanmedian(np.where(np.isnan(W[key]).mean(axis=0) > 1 / 6, np.nan, W[key]), axis=0)
        med[grid == ""] = np.nan  # Canada and open water
        species[key] = {"spread": round(float(s.spread_median[key]), 1), "tested": bool(r.lo <= lat.min() and r.hi >= lat.max()),
                        "px": base64.b64encode(np.nan_to_num(np.round(med), nan=0).astype("uint8").ravel().tobytes()).decode()}
    return {"nx": len(lon), "ny": len(lat), "w": round(cw * len(lon), 1), "h": cell * len(lat), "names": [n for _, n, _ in recs], "shapes": [path(p) for *_, p in recs],
            "states": [path(unary_union(p)) for p in states.values()], "of": [codes.index(g) if g in codes else -1 for g in grid.ravel()],
            "centre": [centre[g][0] * len(lon) + centre[g][1] if g in centre else -1 for g in codes], "species": species}


def page(shp: str):
    """Local map page, both areas: dates by pixel, by county, and the difference."""
    import json

    from species_explorer import DARK, LIGHT

    m, areas = models().sort_values("name"), {}
    for k, (name, passed, score, cities) in (AREAS | UNTESTED).items():
        folder = folders()[k]
        if not (folder / "pilot_dates.npz").exists():
            continue
        a = area_data(folder, shp, m)
        W = np.load(folder / "pilot_dates.npz")
        half = abs(W["lat"][1] - W["lat"][0]) / 2
        x = lambda v: round((v - W["lon"].min() + half) / (2 * half) * a["w"] / a["nx"], 1)  # noqa: E731
        y = lambda v: round((W["lat"].max() + half - v) / (2 * half) * a["h"] / a["ny"], 1)  # noqa: E731
        areas[k] = a | {"name": name, "passed": passed, "score": score, "cities": [(n, x(lo), y(la)) for n, la, lo in cities]}
    err = pd.read_csv(folders()["south"] / "pilot_summary.csv").set_index("key").model_error
    data = {"areas": areas, "species": {k: {"name": r["name"], "broad": bool(r.broad), "err": round(float(err[k]), 1)} for k, r in m.iterrows()}}
    html = (HERE / "data" / "pixel_template.html").read_text()
    for a, b in {"/*DATA*/": json.dumps(data, separators=(",", ":")), "/*LIGHT*/": json.dumps(LIGHT), "/*DARK*/": json.dumps(DARK)}.items():
        assert html.count(a) == 1, a
        html = html.replace(a, b)
    out = HERE / "output" / "explorer" / "pixels.html"
    out.write_text(html)
    print(len(m), "species,", len(areas), "areas ->", out.name, round(len(html) / 1e6, 1), "MB")


if __name__ == "__main__":
    fetch() if sys.argv[1:] == ["fetch"] else convert() if sys.argv[1:] == ["convert"] else together() if sys.argv[1:] == ["together"] else page(sys.argv[2]) if sys.argv[1] == "page" else main(sys.argv[2], photos=False) if sys.argv[1] == "dates" else main(sys.argv[1])
