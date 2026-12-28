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
    out = {}
    for g, c in centre.items():
        v = typical[county == g]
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


def spread() -> dict[str, dict[str, list]]:
    """Species -> county -> [days to the early tenth, days to the late tenth, check], over every area with pixel dates.

    A county cut by the edge of two areas is taken from the one that holds more of its pixels.
    """
    import pixel_pilot as pp

    out, size = {}, {}
    for area, folder in pp.folders().items():
        if not (folder / "pilot_dates.npz").exists():
            continue
        W, error = np.load(folder / "pilot_dates.npz"), pd.read_csv(folder / "pilot_summary.csv").set_index("key").model_error
        county = W["county"]
        ids, n = np.unique(county[county != ""], return_counts=True)
        mine = {g: k for g, k in zip(ids, n) if k > size.get(g, 0)}
        size |= mine
        centre = pp.centres([(g,) for g in mine], W["lat"], W["lon"])
        for key in error.index:
            species = out.setdefault(key, {})
            for g in mine:
                species.pop(g, None)
            species |= {g: [*v, CHECK.get(area, "unchecked")] for g, v in offsets(usual(W[key]), county, centre, float(error[key])).items()}
    return out


if __name__ == "__main__":
    s = spread()
    t = pd.DataFrame([(k, g, *v) for k, c in s.items() for g, v in c.items()], columns=["species", "county", "early", "late", "check"])
    print(len(t), "species and counties,", t.county.nunique(), "counties,", t.species.nunique(), "species")
    print(t.assign(days=t.late - t.early).groupby("check")[["early", "late", "days"]].describe(percentiles=[0.5]).T.to_string())
