"""Export calibrated thresholds as a self-describing JSON bundle for other systems.

The bundle holds each threshold with its fit statistics, and every input file (cached
API responses and weather series) with its request and SHA-256, so a consumer such as
the invasive-plant-registry can snapshot the inputs and cite them without importing
phenocast. Currently exports garlic mustard flowering (two data sources).

Run:  cd examples && ../.venv/bin/python export_registry_bundle.py
Writes: examples/output/registry_bundle_<date>.json
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd

import calibrate_plants as cp
import phenocast
from phenocast.sources import inaturalist, npn, openmeteo
from phenocast.validate import fit_thermal_time, observed_onsets

RUN_DATE = "2026-12-19"
REPORT_BASE = 32
TARGETS = [
    # scientific name, iNaturalist taxon, NPN species, iNat annotation, window end, NPN phenophase
    ("Alliaria petiolata", 56061, 308, "flowers", "07-15", "Open flowers"),
]


def sha256(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def weather_input(key, lat, lon):
    file = cp.CACHE / f"weather_{key.replace(' ', '_').replace(':', '_')}.csv"
    cp.weather(key, lat, lon)
    return {
        "kind": "weather", "label": key, "file": str(file.resolve()), "sha256": sha256(file),
        "url": openmeteo.ARCHIVE_URL,
        "params": {"latitude": lat, "longitude": lon, "start_date": cp.START, "end_date": cp.END,
                   "daily": "temperature_2m_max,temperature_2m_min", "temperature_unit": "fahrenheit",
                   "timezone": "auto"},
        "note": "tmin/tmax columns extracted from the API response by phenocast",
    }


def fit_entry(observed, wx, inputs, stage, data_source, region_states, lat_range):
    sites = {s: wx[s] for s in observed.site.unique()}
    obs = observed[["site", "season", "onset"]]
    at_base = fit_thermal_time(sites, obs, bases=[REPORT_BASE], units="F", method="simple", holdout="season")
    scan = fit_thermal_time(sites, obs, bases=cp.BASES, units="F", method="simple", holdout="season")
    plausible = scan.plausible_bases()
    return {
        "stage": stage,
        "data_source": data_source,
        "threshold": round(at_base.threshold, 1),
        "units": "F", "base": REPORT_BASE, "upper": None, "method": "simple", "season_start": "01-01",
        "region_states": region_states, "lat_range": lat_range,
        "n_site_years": len(observed), "n_seasons": int(observed.season.nunique()),
        "seasons": [int(observed.season.min()), int(observed.season.max())],
        "loyo_rmse_days": round(at_base.loo_rmse_days, 2),
        "baseline_rmse_days": round(at_base.skill.baseline_rmse_days, 2),
        "r": round(at_base.skill.r, 3),
        "bias_days": round(at_base.skill.bias_days, 2),
        "plausible_base_range": [min(plausible), max(plausible)],
        "inputs": inputs,
    }


def main():
    entries = []
    for scientific, inat_id, npn_id, annotation, window_end, phenophase in TARGETS:
        # iNaturalist
        rows, inputs, wx = [], [], {}
        for city, (lat, lon) in cp.CITIES.items():
            counts = inaturalist.daily_counts(inat_id, lat=lat, lng=lon, radius_km=cp.RADIUS_KM, start=cp.START,
                                              end=cp.END, annotation=annotation, quality_grade=cp.GRADES,
                                              cache_dir=cp.CACHE)
            onsets = observed_onsets(counts, q=0.05, window_end=window_end, min_obs=10)
            if onsets.empty:
                continue
            for season, r in onsets.iterrows():
                rows.append({"site": city, "season": int(season), "onset": r.onset})
            wx[city] = cp.weather(city, lat, lon)
            inputs.append({"kind": "inaturalist", "label": city, "file": str(Path(counts.attrs["cache_file"]).resolve()),
                           "sha256": sha256(counts.attrs["cache_file"]), "url": counts.attrs["request_url"],
                           "params": counts.attrs["request_params"]})
            inputs.append(weather_input(city, lat, lon))
        observed = pd.DataFrame(rows)
        states = sorted({c.split()[-1] for c in observed.site})
        lats = [cp.CITIES[c][0] for c in observed.site.unique()]
        entries.append({"scientific_name": scientific, "inaturalist_taxon_id": inat_id, **fit_entry(
            observed, wx, inputs, "flowering_onset_population", "iNaturalist", states, [min(lats), max(lats)])})

        # Nature's Notebook
        records = npn.individual_phenometrics([npn_id], cp.START, cp.END, states=cp.STATES, cache_dir=cp.CACHE)
        site_on = npn.site_onsets(records, phenophase, max_prior_no_days=14)
        site_on = site_on[(site_on.season >= 2017) & (site_on.onset <= pd.Timestamp(cp.END))]
        keys = [cp.cell_key(r.latitude, r.longitude) for r in site_on.itertuples()]
        site_on = site_on.assign(site=[k[0] for k in keys])
        inputs = [{"kind": "npn", "label": f"species {npn_id}, {', '.join(cp.STATES)}",
                   "file": str(Path(records.attrs["cache_file"]).resolve()), "sha256": sha256(records.attrs["cache_file"]),
                   "url": records.attrs["request_url"], "params": records.attrs["request_params"]}]
        wx = {}
        for key, la, lo in sorted(set(keys)):
            wx[key] = cp.weather(key, la, lo)
            inputs.append(weather_input(key, la, lo))
        observed = site_on.groupby(["site", "season"], as_index=False).agg(onset=("onset", "median"))
        states = sorted(records.loc[records.site_id.isin(site_on.site_id), "state"].unique())
        entries.append({"scientific_name": scientific, "npn_species_id": npn_id, **fit_entry(
            observed, wx, inputs, "flowering_onset_typical", "USA-NPN Nature's Notebook", states,
            [round(site_on.latitude.min(), 2), round(site_on.latitude.max(), 2)])})

    bundle = {
        "format": "phenocast-threshold-bundle/1",
        "generated": RUN_DATE,
        "phenocast_version": phenocast.__version__,
        "method": {
            "degree_days": "simple average, base and threshold in degrees F, accumulated from 1 January",
            "weather": "Open-Meteo historical archive (reanalysis), daily tmin/tmax at each site",
            "onset_inaturalist": "5th percentile of the year's photos annotated 'flowers' (research + needs-ID) "
                                 "within 50 km, up to 15 July; sites need >= 10 photos a year",
            "onset_npn": "first 'yes' for Open flowers with a 'no' at most 14 days before; median plant per site; "
                         "sites pooled to 0.25 degree weather cells",
            "threshold": "mean cumulative degree-days on the observed onset dates",
            "scoring": "leave-one-year-out; baseline = mean onset day of the other years",
            "base_range": "bases whose leave-one-year-out RMSE is within 0.5 day of the best, scanning 20-52 F",
        },
        "thresholds": entries,
    }
    out = cp.OUT / f"registry_bundle_{RUN_DATE}.json"
    out.write_text(json.dumps(bundle, indent=2, default=str))
    for e in entries:
        print(f"{e['scientific_name']} {e['stage']}: {e['threshold']} °F-days @ {e['base']} °F, "
              f"LOYO {e['loyo_rmse_days']} d vs {e['baseline_rmse_days']} d, n={e['n_site_years']}, "
              f"{len(e['inputs'])} input files, states {e['region_states']}")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
