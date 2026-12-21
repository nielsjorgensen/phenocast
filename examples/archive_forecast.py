"""Keep a record of each day's published forecast, so it can be scored once the season is over.

The site only ever shows today's forecast. This copies the dates that matter into an archive
(the repository's ``forecast-archive`` branch, written by the daily workflow):

- <season>/<species>/<date>.csv.gz   geoid, accumulated degree-days, p10, p25, median, p75, p90;
                                     written only on days when something changed, so the file with
                                     the latest date on or before a day is that day's forecast;
- <season>/runs.csv                  one line per species and day: was it saved, how many places,
                                     and the model and code version behind it.

A day already recorded is never rewritten: the first forecast published that day stands.

Run:  cd examples && ../.venv/bin/python archive_forecast.py <forecast output dir> <archive dir>
"""

from __future__ import annotations

import csv
import gzip
import os
import re
import sys
from pathlib import Path

import pandas as pd

from forecast_species import SPECIES, ForecastSpecies

COLUMNS = ["geoid", "accumulated", "p10", "p25", "median", "p75", "p90"]
RUN_FIELDS = ["date", "species", "saved", "places", "threshold_F", "base_F", "start", "model_sd_days", "commit"]


def table(path: Path) -> tuple[bytes, int, int]:
    """The archived columns as CSV bytes, the season (year of the median dates) and the number of places."""
    d = pd.read_csv(path, dtype={"geoid": str}, usecols=COLUMNS)[COLUMNS].sort_values("geoid")
    d["accumulated"] = d.accumulated.round(1)
    season = int(pd.to_datetime(d["median"]).dt.year.mode().iloc[0])
    return d.to_csv(index=False, lineterminator="\n").encode(), season, len(d)


def record(site: Path, archive: Path, species: tuple[ForecastSpecies, ...] = SPECIES, commit: str = "") -> list[dict]:
    dates = sorted(p.name for p in site.iterdir() if p.is_dir() and re.fullmatch(r"\d{4}-\d\d-\d\d", p.name))
    if not dates:
        raise SystemExit(f"no dated forecast folder in {site}")
    today, rows = dates[-1], []
    for i, sp in enumerate(species):
        body, season, places = table(site / today / f"{'forecast' if i == 0 else sp.slug}.csv")
        runs = archive / str(season) / "runs.csv"
        if runs.exists() and any(r["date"] == today and r["species"] == sp.slug for r in csv.DictReader(runs.open())):
            continue
        folder = archive / str(season) / sp.slug
        folder.mkdir(parents=True, exist_ok=True)
        earlier = sorted(folder.glob("*.csv.gz"))
        changed = not earlier or gzip.decompress(earlier[-1].read_bytes()) != body
        if changed:
            (folder / f"{today}.csv.gz").write_bytes(gzip.compress(body, mtime=0))
        ev = sp.event
        row = dict(zip(RUN_FIELDS, [today, sp.slug, int(changed), places, ev.threshold, ev.base, ev.start, sp.model_sd_days, commit]))
        new = not runs.exists()
        with runs.open("a", newline="") as fh:
            w = csv.DictWriter(fh, RUN_FIELDS, lineterminator="\n")
            if new:
                w.writeheader()
            w.writerow(row)
        rows.append(row)
    return rows


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    done = record(Path(sys.argv[1]), Path(sys.argv[2]), commit=os.environ.get("GITHUB_SHA", "")[:12])
    print(f"{len(done)} species recorded, {sum(r['saved'] for r in done)} with new dates"
          + (f" ({done[0]['date']})" if done else " (today was already recorded)"))
