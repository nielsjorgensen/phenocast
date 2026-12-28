"""How far first-flowering dates vary inside a county, from 4 km pixels (docs/PIXEL_PILOT_PROTOCOL.md, "What is built from it").

Reads the pixel dates pixel_pilot.py left for each area. Used by species_explorer.py; run it alone for a summary.
Run:  cd examples && ../.venv/bin/python county_spread.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

MIN_PIXELS, MAX_MISSED = 20, 1 / 6  # as for county dates: reached in 20 of 24 years
CHECK = {"newengland": "passed", "south": "unconfirmed"}  # against photos; any other area: "unchecked"


def offsets(typical: np.ndarray, county: np.ndarray, centre: dict[str, tuple[int, int]], error: float) -> dict[str, tuple[int, int]]:
    """Days from the county's date to its early and late tenths, where they are further apart than the model's error.

    ``typical`` is each pixel's usual date (nan: none), ``county`` the county of each pixel, ``centre`` the pixel that stands for the county.
    """
    out, order = {}, np.argsort(county, axis=None, kind="stable")
    ids, start = np.unique(county.ravel()[order], return_index=True)
    mine = {g: order[a:b] for g, a, b in zip(ids, start, [*start[1:], county.size])}
    for g, c in centre.items():
        v = typical.ravel()[mine.get(g, [])]
        if len(v) < MIN_PIXELS or not np.isfinite(v).all() or not np.isfinite(typical[c]):
            continue
        lo, hi = np.percentile(v, [10, 90])
        if hi - lo > error:
            out[g] = (round(float(lo - typical[c])), round(float(hi - typical[c])))
    return out


def usual(years: np.ndarray) -> np.ndarray:
    """Middle date over the years, per pixel; nan where the threshold is missed in more than a sixth of them."""
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # pixels outside the country have no dates at all
        return np.nanmedian(np.where(np.isnan(years).mean(axis=0) > MAX_MISSED, np.nan, years), axis=0)


def joined(keys: list[str] | None = None, whole: bool = True) -> dict:
    """Every pixel of the country once national_pixels.py has run ; before that, or without ``whole``, every area's pixels as one row of pixels, so a county cut by the line between two areas is whole; a pixel in two areas counts once.

    ``typical``: species -> usual date (1 x pixels). ``area`` is where each pixel comes from.
    """
    import national_pixels as nat
    import pixel_pilot as pp

    if whole and (nat.FOLDER / "typical.npz").exists():
        G, T, m = np.load(nat.FOLDER / "grid.npz"), np.load(nat.FOLDER / "typical.npz"), pd.read_csv(nat.FOLDER / "models.csv").set_index("key")
        land = G["county"] != ""
        lat, lon = (x[land].round(4)[None, :] for x in np.meshgrid(G["lat"], G["lon"], indexing="ij"))
        area = np.full(lat.shape, "", dtype="U10")
        for a, (s, n, w, e) in reversed(pp.BOXES.items()):  # the areas with a photo test come first in BOXES, so they win on a shared edge
            area[(lat >= s) & (lat <= n) & (lon >= w) & (lon <= e)] = a
        return {"lat": lat, "lon": lon, "county": G["county"][land][None, :], "area": area, "typical": {k: T[k][None, :] for k in keys or m.index[~m.west]}, "error": m.error.to_dict()}
    parts, error = [], {}
    for area, folder in pp.folders().items():
        if not (folder / "pilot_dates.npz").exists():
            continue
        W, s = np.load(folder / "pilot_dates.npz"), pd.read_csv(folder / "pilot_summary.csv").set_index("key").model_error
        lat, lon = np.meshgrid(W["lat"], W["lon"], indexing="ij")
        error |= s.to_dict()
        parts.append(pd.DataFrame({"lat": lat.ravel().round(4), "lon": lon.ravel().round(4), "county": W["county"].ravel(), "area": area} | {k: usual(W[k]).ravel() for k in keys or s.index}))
    d = pd.concat(parts, ignore_index=True)
    d = d[d.county != ""].drop_duplicates(["lat", "lon"]).reset_index(drop=True)
    return {c: d[c].to_numpy().astype(str if c in ("county", "area") else float)[None, :] for c in ("lat", "lon", "county", "area")} | {
        "typical": {k: d[k].to_numpy()[None, :] for k in d.columns[4:]}, "error": error}


def nearest(P: dict, lat: float, lon: float) -> tuple[int, int] | None:
    """The pixel that holds a place; None if no area does."""
    i = int(np.argmin(np.hypot(P["lat"] - lat, P["lon"] - lon)))
    half = 1 / 48 + 0.001  # half a gridMET cell
    return (0, i) if abs(P["lat"][0, i] - lat) <= half and abs(P["lon"][0, i] - lon) <= half else None


def spread() -> dict[str, dict[str, list]]:
    """Species -> county -> [days to the early tenth, days to the late tenth, check]; the check is that of the area most of the county lies in."""
    from build_counties import MOVED_POINTS
    from county_dates import load_counties
    from pixel_pilot import HERE

    P = joined()
    gaz = load_counties(HERE.parents[1] / "invasive-plant-registry" / "snapshots" / "census" / "2024_Gaz_counties_national.txt").set_index("geoid")
    at = {g: MOVED_POINTS.get(g, (gaz.lat[g], gaz.lon[g])) for g in np.unique(P["county"])}  # the point the county's date is for
    centre = {g: c for g, p in at.items() if (c := nearest(P, *p))}
    area = pd.Series(P["area"][0]).groupby(P["county"][0]).agg(lambda a: a.mode()[0])
    return {k: {g: [*v, CHECK.get(area[g], "unchecked")] for g, v in offsets(t, P["county"], centre, float(P["error"][k])).items()} for k, t in P["typical"].items()}


if __name__ == "__main__":
    s = spread()
    t = pd.DataFrame([(k, g, *v) for k, c in s.items() for g, v in c.items()], columns=["species", "county", "early", "late", "check"])
    print(len(t), "species and counties,", t.county.nunique(), "counties,", t.species.nunique(), "species")
    print(t.assign(days=t.late - t.early).groupby("check")[["early", "late", "days"]].describe(percentiles=[0.5]).T.to_string())
