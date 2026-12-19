"""Typical first-flowering dates of garlic mustard for every county where the thresholds apply.

For each calibrated garlic mustard threshold, take the counties in the states it was fitted
in whose interior point lies inside the fitted latitude span (no extrapolation). At each
point, get Daymet daily Tmin/Tmax for 2001-2025, find the date the threshold is reached in
every year, and summarise: 10th / 50th / 90th percentile day of year, earliest and latest.

Daymet was checked against the Open-Meteo weather the thresholds were fitted on (see
daymet_consistency.py): errors at the fitting sites grow by under a day.

Writes, in examples/output/:
- county_dates_<date>.csv                 one row per threshold x county
- county_daymet_2001-2025.csv.gz          every county's daily Tmin/Tmax (the input)
- county_bundle_<date>.json               the above with hashes, for the registry

Run:  cd examples && ../.venv/bin/python county_dates.py <Census county gazetteer .txt>
"""

from __future__ import annotations

import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import calibrate_plants as cp
import phenocast as pc
from phenocast.sources import daymet

RUN_DATE = "2026-12-19"
YEARS = (2001, 2025)
STAGES = ["flowering_onset_population", "flowering_onset_typical"]


def sha256(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_counties(gazetteer: Path) -> pd.DataFrame:
    df = pd.read_csv(gazetteer, sep="\t", dtype={"GEOID": str})
    df.columns = [c.strip() for c in df.columns]
    return df.rename(columns={"USPS": "state", "GEOID": "geoid", "NAME": "name",
                              "INTPTLAT": "lat", "INTPTLONG": "lon"})[["state", "geoid", "name", "lat", "lon"]]


def main(gazetteer: Path):
    bundle_in = json.loads((cp.OUT / f"registry_bundle_{RUN_DATE}.json").read_text())
    fits = {e["stage"]: e for e in bundle_in["thresholds"] if e["stage"] in STAGES}
    counties = load_counties(gazetteer)

    targets = {}
    for stage in STAGES:
        f = fits[stage]
        lo, hi = f["lat_range"]
        sel = counties[counties.state.isin(f["region_states"]) & counties.lat.between(lo, hi)]
        targets[stage] = sel
        print(f"{stage}: {len(sel)} counties in {','.join(f['region_states'])} between {lo} and {hi} N")
    needed = pd.concat(targets.values()).drop_duplicates("geoid")

    weather = {}
    for i, c in enumerate(needed.itertuples(), 1):
        ds = daymet.fetch_point(c.lat, c.lon, *YEARS, units="F", cache_dir=cp.CACHE)
        weather[c.geoid] = (ds.tmin.to_series(), ds.tmax.to_series())
        if i % 50 == 0:
            print(f"  weather {i}/{len(needed)}")

    rows = []
    for stage in STAGES:
        event = pc.catalog.get("garlic_mustard", stage)
        assert abs(event.threshold - fits[stage]["threshold"]) < 1, "catalogue and bundle disagree"
        for c in targets[stage].itertuples():
            tmin, tmax = weather[c.geoid]
            dd = pd.Series(event.degree_days(tmin.to_numpy(), tmax.to_numpy(), units="F"), index=tmin.index)
            dates = pc.event_dates(dd, event.threshold, event.start)
            doy = dates.dropna().map(lambda d: d.day_of_year)
            rows.append({
                "stage": stage, "threshold": event.threshold, "state": c.state, "geoid": c.geoid, "name": c.name,
                "lat": c.lat, "lon": c.lon, "n_years": int(doy.size),
                "doy_p10": float(np.percentile(doy, 10)), "doy_p50": float(np.percentile(doy, 50)),
                "doy_p90": float(np.percentile(doy, 90)),
                "doy_min": int(doy.min()), "year_min": int(doy.idxmin()),
                "doy_max": int(doy.max()), "year_max": int(doy.idxmax()),
            })
    out = pd.DataFrame(rows)
    label = lambda d: (pd.Timestamp("2025-01-01") + pd.Timedelta(days=round(d) - 1)).strftime("%d %b")  # noqa: E731
    for q in ("p10", "p50", "p90"):
        out[f"date_{q}"] = out[f"doy_{q}"].map(label)
    csv = cp.OUT / f"county_dates_{RUN_DATE}.csv"
    out.to_csv(csv, index=False)

    wx_file = cp.OUT / f"county_daymet_{YEARS[0]}-{YEARS[1]}.csv.gz"
    with gzip.open(wx_file, "wt", newline="") as fh:  # fixed mtime would be nicer; hash recorded below
        fh.write("geoid,date,tmin_f,tmax_f\n")
        for geoid in sorted(weather):
            tmin, tmax = weather[geoid]
            for d, a, b in zip(tmin.index, tmin.to_numpy(), tmax.to_numpy()):
                fh.write(f"{geoid},{d:%Y-%m-%d},{a:.2f},{b:.2f}\n")

    bundle = {
        "format": "phenocast-county-dates/1",
        "generated": RUN_DATE,
        "phenocast_version": pc.__version__,
        "scientific_name": "Alliaria petiolata",
        "inaturalist_taxon_id": 56061,
        "period": list(YEARS),
        "method": {
            "weather": f"Daymet V4 R1 single-pixel daily tmin/tmax at each county's Census interior point, {YEARS[0]}-{YEARS[1]}",
            "dates": "first day each year that cumulative simple degree-days (base 32 F, from 1 January) reach the threshold",
            "summary": "10th, 50th and 90th percentiles of day of year across years (numpy linear interpolation)",
            "counties": "states the threshold was fitted in, interior point inside the fitted latitude span",
            "consistency": "thresholds fitted on Open-Meteo weather; on Daymet at the fitting sites the error grows by "
                           "under a day (population 6.6 -> 7.0 d, typical 6.6 -> 7.3 d; examples/daymet_consistency.py)",
            "daymet_citation": daymet.CITATION,
        },
        "thresholds": {s: {"stage": s, "threshold": fits[s]["threshold"], "units": "F", "base": fits[s]["base"],
                           "region_states": fits[s]["region_states"], "lat_range": fits[s]["lat_range"]} for s in STAGES},
        "inputs": [
            {"kind": "daymet", "label": f"county interior points {YEARS[0]}-{YEARS[1]}", "file": str(wx_file.resolve()),
             "sha256": sha256(wx_file), "url": daymet.API_URL,
             "params": {"vars": "tmax,tmin", "start": f"{YEARS[0]}-01-01", "end": f"{YEARS[1]}-12-31",
                        "points": "Census 2024 county interior points (INTPTLAT, INTPTLONG)"}},
            {"kind": "census_gazetteer", "label": gazetteer.name, "file": str(gazetteer.resolve()), "sha256": sha256(gazetteer)},
        ],
        "counties": out.drop(columns=["date_p10", "date_p50", "date_p90"]).to_dict(orient="records"),
    }
    bundle_file = cp.OUT / f"county_bundle_{RUN_DATE}.json"
    bundle_file.write_text(json.dumps(bundle, indent=1))

    for stage in STAGES:
        s = out[out.stage == stage]
        print(f"\n{stage}: {len(s)} counties; median date from {label(s.doy_p50.min())} "
              f"({s.loc[s.doy_p50.idxmin(), 'name']}, {s.loc[s.doy_p50.idxmin(), 'state']}) to {label(s.doy_p50.max())} "
              f"({s.loc[s.doy_p50.idxmax(), 'name']}, {s.loc[s.doy_p50.idxmax(), 'state']})")
    wi = out[(out.stage == "flowering_onset_population") & (out.state == "WI")].sort_values("doy_p50")
    print("\nWisconsin, earliest plants (sample):")
    print(wi.iloc[np.linspace(0, len(wi) - 1, 6).astype(int)][["name", "date_p10", "date_p50", "date_p90"]].to_string(index=False))
    print(f"\nwrote {csv}, {wx_file} ({wx_file.stat().st_size / 1e6:.1f} MB), {bundle_file}")
    print("Weather: " + daymet.CITATION)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: county_dates.py <2024_Gaz_counties_national.txt>")
    main(Path(sys.argv[1]))
