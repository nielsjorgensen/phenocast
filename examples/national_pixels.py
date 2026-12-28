"""First-flowering dates on every 4 km gridMET pixel of the lower 48 states, for every model (docs/PIXEL_PILOT_PROTOCOL.md, "The whole country").

Weather is gridMET (Abatzoglou 2013, public domain): one file of daily minimum and one of daily maximum temperature per year, about 137 MB each.

Run:  cd examples && ../.venv/bin/python national_pixels.py fetch      # 48 files to output/gridmet/national; stops and resumes safely
      cd examples && ../.venv/bin/python national_pixels.py grid <cb_2024_us_county_500k.shp>   # county of every pixel, and the models as they stand
      cd examples && ../.venv/bin/python national_pixels.py dates      # each year's dates for every model (needs h5py); waits for files still arriving
      cd examples && ../.venv/bin/python national_pixels.py typical    # the middle date over the years, checked against the four areas of pixel_pilot.py
"""

from __future__ import annotations

import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).parent
FOLDER = HERE / "output" / "gridmet" / "national"
YEARS = range(2001, 2025)
URL = "https://www.northwestknowledge.net/metdata/data/{}.nc"


def done(year: int) -> bool:
    return (FOLDER / f"dates_{year}.npz").exists()


def fetch_one(name: str) -> int:
    """Download one file, carrying on from where an earlier try stopped; it gets its name only when complete."""
    path, part = FOLDER / f"{name}.nc", FOLDER / f"{name}.part"
    if path.exists():
        return path.stat().st_size
    for attempt in range(6):
        have = part.stat().st_size if part.exists() else 0
        try:
            with urllib.request.urlopen(urllib.request.Request(URL.format(name), headers={"Range": f"bytes={have}-"} if have else {}), timeout=60) as r:
                total = have + int(r.headers["Content-Length"]) if r.status == 206 else int(r.headers["Content-Length"])
                with open(part, "ab" if r.status == 206 else "wb") as f:
                    while block := r.read(1 << 20):
                        f.write(block)
            if part.stat().st_size == total:
                with open(part, "rb") as f:
                    if f.read(8) != b"\x89HDF\r\n\x1a\n":
                        raise SystemExit(f"{name}: not an HDF5 file")
                part.rename(path)
                return total
        except OSError as e:
            print(f"  {name}: {type(e).__name__}, again from {have / 1e6:.0f} MB", flush=True)
        time.sleep(5 * (attempt + 1))
    raise SystemExit(f"{name}: failed six times; run again later")


def fetch():
    FOLDER.mkdir(parents=True, exist_ok=True)
    names = [f"{v}_{y}" for y in YEARS if not done(y) for v in ("tmmn", "tmmx")]
    start, total = time.time(), 0
    with ThreadPoolExecutor(2) as pool:  # two at a time, to be polite to a university server
        for i, (name, size) in enumerate(zip(names, pool.map(fetch_one, names)), 1):
            total += size
            print(f"{i}/{len(names)} {name} {total / 1e9:.2f} GB, {(time.time() - start) / 60:.0f} min", flush=True)


def grid(shp: str):
    """County of every pixel centre (US only), and every model's threshold, base and start, so that all years use the same ones."""
    import json

    import h5py
    import shapefile
    import shapely

    import pixel_pilot as pp
    from species_explorer import western

    with h5py.File(next(FOLDER.glob("tmm?_*.nc"))) as f:
        lat, lon = f["lat"][:].round(6), f["lon"][:].round(6)
    recs = [(r.record["GEOID"], shapely.geometry.shape(r.shape.__geo_interface__)) for r in shapefile.Reader(shp).iterShapeRecords()]
    x, y = np.meshgrid(lon, lat)
    pixel, which = shapely.STRtree([p for _, p in recs]).query(shapely.points(x.ravel(), y.ravel()), predicate="covered_by")
    county = np.full(x.size, "", dtype="U5")
    county[pixel[::-1]] = np.array([g for g, _ in recs])[which[::-1]]
    np.savez_compressed(FOLDER / "grid.npz", lat=lat, lon=lon, county=county.reshape(x.shape))
    m = pp.models()[["name", "base", "start", "threshold", "error", "broad"]].assign(west=False).reset_index()
    w = western(json.loads((HERE / "data" / "map_shapes_us.json").read_text()))
    w = pd.DataFrame([{"key": f"west-{k}", "name": k, "base": float(v["base"]), "start": v["start"], "threshold": float(v["threshold"]), "error": np.nan, "broad": v["broad"], "west": True} for k, v in w.items()])
    pd.concat([m, w]).to_csv(FOLDER / "models.csv", index=False)
    print((county != "").sum(), "US pixels in", len(set(county)) - 1, "counties;", len(m), "eastern and", len(w), "western models")


def reached(lo: np.ndarray, hi: np.ndarray, models: pd.DataFrame, year: int) -> np.ndarray:
    """Day of year each model's threshold is reached: models x pixels, 0 if not by the last day given. Temperatures in F, days x pixels from 1 January."""
    import phenocast as pc

    out = np.zeros((len(models), lo.shape[1]), "uint8")
    for (base, start), g in models.reset_index(drop=True).groupby(["base", "start"]):
        first = pd.Timestamp(f"{year}-{start}").day_of_year
        total = np.cumsum(pc.degree_days(lo[first - 1:], hi[first - 1:], base=base, method="simple"), axis=0)
        for i, threshold in g.threshold.items():
            over = total >= threshold
            out[i] = np.where(over[-1], over.argmax(axis=0) + first, 0)
    return out


def dates_one(year: int) -> str:
    import h5py

    out = FOLDER / f"dates_{year}.npz"
    if out.exists():
        return f"{year} already there"
    files = [FOLDER / f"{v}_{year}.nc" for v in ("tmmn", "tmmx")]
    while not all(f.exists() for f in files):
        time.sleep(3)
    G, models = np.load(FOLDER / "grid.npz"), pd.read_csv(FOLDER / "models.csv")
    land, last = G["county"] != "", pd.Timestamp(f"{year}-08-31").day_of_year
    parts = []
    with h5py.File(files[0]) as a, h5py.File(files[1]) as b:
        for f in (a, b):
            assert np.allclose(f["lat"][:], G["lat"], atol=1e-5) and np.allclose(f["lon"][:], G["lon"], atol=1e-5) and f["day"][0] == (pd.Timestamp(year, 1, 1) - pd.Timestamp("1900-01-01")).days
        for r in range(0, land.shape[0], 98):  # the files' own blocks of rows
            here, t = land[r:r + 98], []
            if not here.any():
                continue
            for f in (a, b):
                v = f["air_temperature"]
                raw = v[:last, r:r + 98][:, here]
                gone = raw == 32767  # a few island pixels have no weather on any day, so no date
                assert (gone.any(axis=0) == gone.all(axis=0)).all() and gone.all(axis=0).sum() < 20, f"weather missing on some days, {year}"
                t.append(np.where(gone, np.nan, (raw.astype("float64") * v.attrs["scale_factor"][0] + v.attrs["add_offset"][0] - 273.15) * 9 / 5 + 32).astype("float32"))
            parts.append(reached(*t, models, year))
    np.savez_compressed(out, dates=np.concatenate(parts, axis=1))
    return f"{year} done, {out.stat().st_size / 1e6:.0f} MB"


def dates():
    from multiprocessing import Pool

    start = time.time()
    with Pool(3) as pool:  # about 0.5 GB of memory each
        for line in pool.imap(dates_one, [y for y in YEARS], chunksize=1):
            print(line, f"{(time.time() - start) / 60:.1f} min", flush=True)


def typical():
    """The middle date over the years for every model, checked against the four areas before it is saved."""
    import county_spread as cs
    import pixel_pilot as pp

    G, models = np.load(FOLDER / "grid.npz"), pd.read_csv(FOLDER / "models.csv")
    land = G["county"] != ""
    D = np.stack([np.load(FOLDER / f"dates_{y}.npz")["dates"] for y in YEARS])  # years x models x pixels
    out = {}
    for i, key in enumerate(models.key):
        out[key] = cs.usual(np.where(D[:, i] == 0, np.nan, D[:, i]).astype("float32")).astype("float32")
    where = np.full(land.shape, -1)
    where[land] = np.arange(land.sum())
    for area, folder in pp.folders().items():
        W = np.load(folder / "pilot_dates.npz")
        rows, cols = ([int(abs(G[a] - v).argmin()) for v in W[a]] for a in ("lat", "lon"))
        at = where[np.ix_(rows, cols)]
        ok, worst, most = at >= 0, 0.0, 0.0
        for key in set(W.files) - {"lat", "lon", "county"}:
            a, b = np.nan_to_num(out[key][at[ok]], nan=-99), np.nan_to_num(cs.usual(W[key])[ok], nan=-99)
            worst, most = max(worst, float(np.abs(a - b).max())), max(most, float((a != b).mean()))
        print(f"{area}: largest difference {worst:g} d, at most {most:.2%} of pixels differ in any species")
        if worst > 1 or most > 0.01:
            raise SystemExit("stopped: the national dates do not match the area's")
    np.savez_compressed(FOLDER / "typical.npz", **out)
    print(pd.DataFrame({"key": models.key, "pixels with a date": [int(np.isfinite(v).sum()) for v in out.values()]}).describe().round(0).to_string())


def export(status: dict[str, set[str]], order: list[str]) -> dict:
    """For the explorer's map: the county of every pixel, and per species its dates in the counties given (deflated, base64). ``order`` numbers the counties."""
    import base64
    import zlib

    pack = lambda a: base64.b64encode(zlib.compress(a.tobytes(), 9)).decode()  # noqa: E731
    G, T = np.load(FOLDER / "grid.npz"), np.load(FOLDER / "typical.npz")
    number, county = {g: i + 1 for i, g in enumerate(order)}, G["county"]
    index = np.array([number.get(g, 0) for g in county.ravel()], "<u2").reshape(county.shape)
    land, out = county[county != ""], {}
    for key, counties in status.items():
        v = np.where(np.isin(land, list(counties)), np.nan_to_num(np.round(T[key])), 0).astype("uint8")
        out[key] = pack(np.diff(v, prepend=np.uint8(0)))  # differences between neighbours pack smaller
    return {"ny": county.shape[0], "nx": county.shape[1], "lat0": float(G["lat"][0]), "lon0": float(G["lon"][0]), "county": pack(index), "species": out}


if __name__ == "__main__":
    a = sys.argv[1:]
    fetch() if a == ["fetch"] else grid(a[1]) if a[:1] == ["grid"] and len(a) == 2 else dates() if a == ["dates"] else typical() if a == ["typical"] else sys.exit(__doc__)
