"""Typical first-flowering dates again for counties whose weather point has moved (build_counties.MOVED_POINTS), for the registry and the explorer.

For every current eastern threshold in the registry with a date in one of the counties: work the stored date out again at the old point, which must give the
stored numbers exactly, then at the new point. Thresholds, years (each run's own) and range errors stay as they are.

Run:  cd examples && ../.venv/bin/python moved_county_dates.py <registry.db> <geoid> ...
Writes output/county_bundle_moved-points_<date>_<geoids>.json (named by county too, so two batches on one day stay apart) and the two points' weather (Daymet, January-August).
"""

from __future__ import annotations

import json
import re
import sqlite3
import sys
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

import broad_dates as bd
import calibrate_plants as cp
import phenocast as pc
from build_counties import MOVED_POINTS
from phenocast.sources import daymet

REASON = {"55071": "lies on the shore of Lake Michigan"}  # for the registry, where it is not high ground
FIELDS = ["n_years", "doy_p10", "doy_p50", "doy_p90", "doy_min", "year_min", "doy_max", "year_max"]


def typical(t: pd.DataFrame, threshold: float, base: float, start: str, error: float | None, last: int) -> dict:
    t = t[t.index.year <= last]
    """The registry's numbers for one point; with an error, ranges widened as typical dates are."""
    t = t[t.index.strftime("%m-%d") >= start]
    dd = pd.Series(pc.degree_days(t.tmin_f.to_numpy(), t.tmax_f.to_numpy(), base=base, method="simple"), index=t.index)
    over = dd.groupby(dd.index.year).cumsum() >= threshold
    first = over[over].groupby(over[over].index.year).apply(lambda x: x.index[0].day_of_year)
    q = [float(np.percentile(first, p)) for p in (10, 50, 90)] if error is None else [float(x) for x in bd.mixture_quantiles(first, error)]
    return dict(zip(FIELDS, [len(first), *q, int(first.min()), int(first.idxmin()), int(first.max()), int(first.idxmax())]))


def weather(lat: float, lon: float) -> pd.DataFrame:
    d = daymet.fetch_point(lat, lon, 2001, 2025, units="F", cache_dir=cp.CACHE).to_dataframe()[["tmin", "tmax"]].round(2)
    d = d[d.index.month <= 8]
    return d.set_axis(["tmin_f", "tmax_f"], axis=1).astype("float32")


def main(registry: Path, geoids: list[str]):
    import export_species_bundles as us

    today = date.today().isoformat()
    tag = "-".join(sorted(geoids))
    db = sqlite3.connect(f"file:{registry.resolve()}?mode=ro", uri=True)
    db.row_factory = sqlite3.Row
    rows, new_wx, off = [], {}, []
    for g in geoids:
        new_wx[g] = weather(*MOVED_POINTS[g])
        for r in db.execute("""SELECT d.*, p.stage, p.threshold, p.base, p.season_start, t.scientific_name, m.outputs_path, j.name AS county FROM phenology_county_date d
                               JOIN claim c ON c.id = d.claim_id AND c.superseded_by IS NULL JOIN phenology_threshold p ON p.id = d.threshold_id JOIN taxon t ON t.id = p.taxon_id
                               JOIN model_run m ON m.id = d.model_run_id JOIN jurisdiction j ON j.id = d.area_id WHERE d.area_id LIKE ? AND p.stage NOT LIKE '%_west' ORDER BY d.threshold_id""", (f"jur:US-%-{g}",)):
            b = json.loads((registry.parent / r["outputs_path"]).read_text())
            was = next(c for c in b["counties"] if c["geoid"] == g and c["stage"] == r["stage"])
            m = re.search(r"\(sd ([\d.]+) d\)", b["method"]["summary"])
            args = (was["threshold"], float(b["thresholds"][r["stage"]]["base"]), r["season_start"], float(m[1]) if m else None, r["period_end"])
            assert r["period_start"] == 2001, r["threshold_id"]
            again = typical(weather(was["lat"], was["lon"]), *args)
            stored = {k: r[k] for k in FIELDS}
            if again != stored:
                off.append((r["threshold_id"], g, stored, again))
            span = re.search(r"\(([\d.]+)-([\d.]+) N\)", b["method"]["counties"])
            assert not span or float(span[1]) - 0.05 <= MOVED_POINTS[g][0] <= float(span[2]) + 0.05, (r["threshold_id"], span)
            rows.append({"threshold_id": r["threshold_id"], "scientific_name": r["scientific_name"], "stage": r["stage"], "area_id": r["area_id"], "geoid": g, "county": r["county"], "old_claim_id": r["claim_id"],
                         "old_run_id": r["model_run_id"], "old_point": [was["lat"], was["lon"]], "point": list(MOVED_POINTS[g]), "period": [2001, r["period_end"]], "was": stored, "now": typical(new_wx[g], *args)})
    print(f"{len(rows)} dates, {len(rows) - len(off)} reproduced exactly at the old point")
    for o in off:
        print("  differs:", o)
    if off:
        raise SystemExit("stopped: the stored dates were not reproduced")
    last = max(r["period"][1] for r in rows)
    new_wx = {g: t[t.index.year <= last] for g, t in new_wx.items()}
    wx = cp.OUT / f"moved_points_daymet_jan-aug_2001-{last}_{today}_{tag}.csv"
    wx.write_text("geoid,date,tmin_f,tmax_f\n" + "".join(f"{g},{t:%Y-%m-%d},{a:.2f},{b:.2f}\n" for g in geoids for t, a, b in zip(new_wx[g].index, new_wx[g].tmin_f, new_wx[g].tmax_f)))
    out = cp.OUT / f"county_bundle_moved-points_{today}_{tag}.json"
    out.write_text(json.dumps({"format": "phenocast-moved-points/1", "generated": today, "tag": tag, "reason": REASON.get(geoids[0], "lies on high ground"), "phenocast_version": pc.__version__, "period": [2001, last], "daymet_citation": daymet.CITATION,
                               "daymet": {"file": str(wx.resolve()), "sha256": us.sha256(wx), "url": daymet.API_URL}, "dates": rows}, indent=1))
    d = pd.DataFrame([{"county": r["county"], "shift": r["now"]["doy_p50"] - r["was"]["doy_p50"], "years": r["now"]["n_years"]} for r in rows])
    print(d.groupby("county").agg(dates=("shift", "size"), least=("shift", "max"), middle=("shift", "median"), most=("shift", "min"), fewest_years=("years", "min")).to_string())
    print(out.name)


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2:]) if len(sys.argv) > 2 else sys.exit(__doc__)
