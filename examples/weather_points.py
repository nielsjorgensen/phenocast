"""Which counties are dated at a place that does not stand for them? (docs/PIXEL_PILOT_PROTOCOL.md, "Moving a county's weather point")

Compares each county's point in the live forecast with all of the county's 4 km pixels, wherever pixel_pilot.py has dates, and proposes a new point where they differ
by more than 7 days. It changes nothing: accepted points go into build_counties.py by hand.

Run:  cd examples && ../.venv/bin/python weather_points.py        # writes output/weather_points.csv
"""

from __future__ import annotations

import numpy as np
import pandas as pd

import calibrate_plants as cp
import county_spread as cs
from forecast_species import SPECIES

LIMIT_DAYS, CLOSE_DAYS = 7, 0.5
KEYS = [s.key for s in SPECIES if not s.points]


def judge(typical: np.ndarray, mine: np.ndarray, at: tuple[int, int], away: np.ndarray) -> tuple[float, tuple[int, int] | None]:
    """How many days later the present pixel is than the county's median pixel (middle species), and the pixel to move to, if any.

    ``typical`` is species x lat x lon, ``mine`` marks the county's pixels, ``away`` is each pixel's distance from the present point.
    """
    middle = np.median(typical[:, mine], axis=1)
    late = float(np.median(typical[:, at[0], at[1]] - middle))
    if abs(late) <= LIMIT_DAYS:
        return late, None
    miss = np.sqrt(((typical - middle[:, None, None]) ** 2).mean(axis=0))
    miss[~mine] = np.inf
    good = miss <= miss.min() + CLOSE_DAYS
    i = int(np.argmin(np.where(good, away, np.inf)))
    return late, tuple(int(x) for x in np.unravel_index(i, miss.shape))


def main() -> pd.DataFrame:
    import pixel_pilot as pp

    live = pd.concat([pd.read_csv(s.counties_file, dtype={"geoid": str}).assign(key=s.key) for s in SPECIES if not s.points])
    points = live.drop_duplicates("geoid").set_index("geoid")
    keys = live.groupby("geoid").key.agg(list)
    rows = {}
    for area, folder in pp.folders().items():
        if not (folder / "pilot_dates.npz").exists():
            continue
        W = np.load(folder / "pilot_dates.npz")
        lat, lon, county = W["lat"], W["lon"], W["county"]
        typical = {k: cs.usual(W[k]) for k in KEYS}
        half = abs(lat[1] - lat[0]) / 2
        for g in np.unique(county[county != ""]):
            mine, p = county == g, points.loc[g] if g in points.index else None
            if p is None or mine.sum() < cs.MIN_PIXELS or mine.sum() <= rows.get(g, {}).get("pixels", 0):
                continue
            if not (lat.min() - half <= p.lat <= lat.max() + half and lon.min() - half <= p.lon <= lon.max() + half):
                continue
            t = np.stack([typical[k] for k in keys[g]])
            at = (int(abs(lat - p.lat).argmin()), int(abs(lon - p.lon).argmin()))
            if not np.isfinite(t[:, mine]).all() or not np.isfinite(t[:, at[0], at[1]]).all():
                continue
            away = np.hypot(lat[:, None] - p.lat, (lon[None, :] - p.lon) * np.cos(np.radians(p.lat)))
            late, new = judge(t, mine, at, away)
            rows[g] = {"geoid": g, "county": p["name"], "state": p.state, "area": area, "pixels": int(mine.sum()), "species": len(keys[g]), "days_late": round(late, 1), "lat": p.lat, "lon": p.lon,
                       "new_lat": round(float(lat[new[0]]), 4) if new else np.nan, "new_lon": round(float(lon[new[1]]), 4) if new else np.nan, "km": round(float(away[new]) * 111.2, 1) if new else np.nan}
    d = pd.DataFrame(rows.values()).sort_values("days_late", ascending=False)
    d.to_csv(cp.OUT / "weather_points.csv", index=False)
    return d


if __name__ == "__main__":
    d = main()
    print(len(d), "counties checked; root mean square", round(float(np.sqrt((d.days_late ** 2).mean())), 1), "days; more than 5 days off:")
    print(d[d.days_late.abs() > 5].to_string(index=False))
