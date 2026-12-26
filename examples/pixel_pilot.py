"""Dates by 4 km pixel instead of by county: a pilot in the southern Appalachians (rules in docs/PIXEL_PILOT_PROTOCOL.md).

Weather is gridMET (Abatzoglou 2013, public domain), January-August 2001-2024, one NetCDF per variable and year in output/gridmet, from the
University of Idaho's subset service (thredds.northwestknowledge.net, north=37.3 south=34.8 west=-84.5 east=-81.5).

Run:  cd examples && ../.venv-label/bin/python pixel_pilot.py convert                  # NetCDF to output/gridmet/pilot.npz (needs scipy)
      cd examples && ../.venv/bin/python pixel_pilot.py <cb_2024_us_county_500k.shp>   # dates, spread within counties, photo test
      cd examples && ../.venv/bin/python pixel_pilot.py page <the same file>           # local map, output/explorer/pixels.html
      ... with --newengland for the repeat there (files in output/gridmet/newengland), and pixel_pilot.py together for both areas
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).parent
FOLDER = HERE / "output" / "gridmet"
if "--newengland" in sys.argv:  # the repeat: 42.5-45.0 N, 70.5-73.5 W
    sys.argv.remove("--newengland")
    FOLDER = FOLDER / "newengland"
YEARS = range(2001, 2025)
# model key: folder of its classified photos
PHOTOS = {"black_locust": "batch7", "false_indigo": "batch7", "meadow_hawkweed": "batch7", "water_forgetmenot": "batch7", "bouncing_bet": "south",
          "moth_mullein": "south", "everlasting_pea": "south", "yellow_flag_iris": "scale"}
BEFORE, AFTER, BLOCK, RESAMPLES = 45, 20, 0.1, 1000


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


def main(shp: str):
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


def page(shp: str):
    """Side-by-side map, county dates and pixel dates from the same weather."""
    import json

    from species_explorer import DARK, LIGHT

    W, s, m = np.load(FOLDER / "pilot_dates.npz"), pd.read_csv(FOLDER / "pilot_summary.csv").set_index("key"), models()
    lat, lon, grid = W["lat"], W["lon"], W["county"]
    recs, *_ = counties(shp, lat, lon)
    centre, codes = centres(recs, lat, lon), [g for g, *_ in recs]
    k, step, cell = np.cos(np.radians(lat.mean())), abs(lat[1] - lat[0]), 10.0
    cw, w, h = cell * k, cell * k * len(lon), cell * len(lat)
    def xy(x, y):
        return (x - lon.min() + step / 2) / step * cw, (lat.max() + step / 2 - y) / step * cell
    shapes = []
    for _, _, poly in recs:
        parts = poly.geoms if hasattr(poly, "geoms") else [poly]
        shapes.append("".join("M" + "L".join("%.1f,%.1f" % xy(*q[:2]) for q in part.simplify(0.004).exterior.coords) + "Z" for part in parts))
    dates_ = {}
    for key, r in m.sort_values("name").iterrows():
        med = np.nanmedian(np.where(np.isnan(W[key]).mean(axis=0) > 1 / 6, np.nan, W[key]), axis=0)
        dates_[key] = {"name": r["name"], "broad": bool(r.broad), "err": round(float(s.model_error[key]), 1), "spread": round(float(s.spread_median[key]), 1), "tested": bool(r.lo <= lat.min() and r.hi >= lat.max()),
                       "px": [None if np.isnan(v) else round(float(v)) for v in med.ravel()], "ct": [None if g not in centre or np.isnan(med[centre[g]]) else round(float(med[centre[g]])) for g in codes]}
    data = {"nx": len(lon), "ny": len(lat), "cw": cw, "ch": cell, "names": [n for _, n, _ in recs], "shapes": shapes, "of": [codes.index(g) if g in codes else -1 for g in grid.ravel()], "species": dates_}
    html = (HERE / "data" / "pixel_template.html").read_text()
    for a, b in {"/*DATA*/": json.dumps(data, separators=(",", ":")), "/*LIGHT*/": json.dumps(LIGHT), "/*DARK*/": json.dumps(DARK), "<!--W-->": f"{w:.0f}", "<!--H-->": f"{h:.0f}"}.items():
        html = html.replace(a, b)
    out = HERE / "output" / "explorer" / "pixels.html"
    out.write_text(html)
    print(len(dates_), "species ->", out.name, round(len(html) / 1e6, 1), "MB")


if __name__ == "__main__":
    convert() if sys.argv[1:] == ["convert"] else together() if sys.argv[1:] == ["together"] else page(sys.argv[2]) if sys.argv[1] == "page" else main(sys.argv[1])
