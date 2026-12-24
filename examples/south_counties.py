"""Counties south of the forecast domain (below 35 N, east of 97 W) and their weather, for estimated dates only.

No fitting site lies this far south, so nothing here is used to fit or forecast: extrapolate.py uses it to estimate
dates where a plant is on record. Writes examples/data/counties_south.csv (from the Census gazetteer, public domain) and
output/south_daymet_jan-aug_2001-2024.csv.gz, in the same form as the domain's shared weather file.

Run:  cd examples && ../.venv/bin/python south_counties.py <2024_Gaz_counties_national.txt>
"""

from __future__ import annotations

import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

import calibrate_plants as cp
import export_species_bundles as us

POINTS = Path(__file__).parent / "data" / "counties_south.csv"
WEATHER = cp.OUT / "south_daymet_jan-aug_2001-2024.csv.gz"


def points(gazetteer: Path | None = None) -> pd.DataFrame:
    if gazetteer:
        g = pd.read_csv(gazetteer, sep="\t", dtype={"GEOID": str}).rename(columns=str.strip)
        g = g.rename(columns={"USPS": "state", "GEOID": "geoid", "NAME": "name", "INTPTLAT": "lat", "INTPTLONG": "lon"})
        g = g[(g.lat < us.us_points().lat.min()) & (g.lat > 24) & (g.lon > -97)]
        g[["state", "geoid", "name", "lat", "lon"]].sort_values("geoid").to_csv(POINTS, index=False)
    return pd.read_csv(POINTS, dtype={"geoid": str})


def one(c) -> pd.DataFrame | str:
    try:
        d = us.raw_daymet(c).to_dataframe()
    except Exception as e:  # reported at the end; run again to retry
        return f"{c.geoid} {c.name}: {type(e).__name__} {str(e)[:80]}"
    d = d[(d.index.month <= 8) & (d.index.year <= 2024)]
    return pd.DataFrame({"geoid": c.geoid, "date": d.index.strftime("%Y-%m-%d"), "tmin_f": d.tmin.round(2).to_numpy(), "tmax_f": d.tmax.round(2).to_numpy()})


def main(gazetteer: Path):
    pts, parts, failed = points(gazetteer), [], []
    print(len(pts), "counties", flush=True)
    with ThreadPoolExecutor(4) as ex:
        for i, r in enumerate(ex.map(one, pts.itertuples()), 1):
            (failed if isinstance(r, str) else parts).append(r)
            if i % 50 == 0:
                print(i, "done", len(failed), "failed", flush=True)
    print("failed:", failed)
    if len(failed) > 0.02 * len(pts):
        raise SystemExit("too many failures: run again, finished counties are cached")
    pd.concat(parts).to_csv(WEATHER, index=False, compression="gzip")
    print(len(parts), "counties ->", WEATHER.name, round(WEATHER.stat().st_size / 1e6), "MB")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
