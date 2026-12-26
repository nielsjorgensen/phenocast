"""Typical first-flowering dates in the West, for the species of docs/WEST_TEXAS_PROTOCOL.md and docs/WEST_PROTOCOL_2.md that meet the marks for them.

The rule is the protocol's: 20 or more site-years over 5 seasons, regions left out missed by at most 15 days and by no more than half a
day above a line on latitude and elevation (west_fit.py writes it to output/west2/summary_labelled.csv, or west3), and first-flowering dates from
classified photos that agree with people's tags or with dates read by eye. As in broad_dates.py, each date carries the model's full error.

A county's centre can sit thousands of feet above where a plant grows, so a county's date is for the spot in it where the species has
been seen flowering most (2017-2025): sightings within RADIUS_KM and BAND_M of elevation, at least MIN_SEEN of them, as in
build_west_points.py. A county without such a spot gets no date. Neither does a spot outside what was tested: the region needs
MIN_REGION site-years in the fit, and latitude and elevation must be within TOL_LAT and TOL_M of the fitted sites', which is less than
the reach of a site (50 km, 200 m). These limits were set on 2026-12-24 before any date was computed.

The stage is flowering_onset_broad_west, so that a species' eastern dates (musk thistle, purple loosestrife, sulphur cinquefoil, yellow flag iris, hoary alyssum) stay apart.
Only US counties: the registry has no areas for British Columbia and Alberta, although some fitted sites are there.

Run, with WEST_SET=3 for the species of WEST_PROTOCOL_2.md:
      cd examples && ../.venv/bin/python west_dates.py points <cb_2024_us_county_500k.shp> <lcd_000b21a_e.shp>
      cd examples && RUN_DATE=YYYY-MM-DD ../.venv/bin/python west_dates.py export <2024_Gaz_counties_national.txt>
The first writes output/west2/points_<key>.csv (or west3), the second registry bundles with run tags "broad-west-<key>".
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path
from types import SimpleNamespace

os.environ.setdefault("WEST_SET", "2")  # read by west_data.py: which ten species

import pandas as pd  # noqa: E402

import broad_dates as bd  # noqa: E402
import calibrate_plants as cp  # noqa: E402
import phenocast as pc  # noqa: E402
import range_fit as rf  # noqa: E402
import species_fit as spf  # noqa: E402
import west_fit as wf  # noqa: E402
from west_data import LABELS, OUT, SPECIES  # noqa: E402

STAGE = "flowering_onset_broad_west"
RADIUS_KM, BAND_M, MIN_SEEN = 20.0, 150.0, 8  # as in build_west_points.py
MIN_REGION, TOL_LAT, TOL_M = 5, 0.5, 150.0
KEYS = {"2": ["houndstongue", "orange_hawkweed", "musk_thistle", "sulphur_cinquefoil", "purple_loosestrife"],
        "3": ["yellow_flag_iris", "diffuse_knapweed", "hoary_alyssum"]}[os.environ["WEST_SET"]]
CHECKED = "first-flowering dates from the classifier were checked by eye by an AI model (Claude)"
NOTES = {
    "houndstongue": f"For the West only; {CHECKED}",
    "orange_hawkweed": f"For the West only. The photo classifier was trained partly on photos labelled by eye by an AI model (Claude), and {CHECKED}",
    "musk_thistle": f"For the West only; the eastern dates are a separate threshold. Not a forecast: on unseen years it misses by more than each place's own usual date; {CHECKED}",
    "sulphur_cinquefoil": f"For the West only; the eastern threshold is separate. Rests on 21 site-years at six places in two regions; {CHECKED}",
    "purple_loosestrife": "For the West only; the eastern dates are a separate threshold. The least precise of the western dates. The photo classifier was trained "
                          "partly on photos labelled by eye by an AI model (Claude)",
    "yellow_flag_iris": "For the West only; the eastern threshold is separate. On spring 2026, which the fit had not seen, forecasts from this threshold missed by 9.5 d at 22 places, "
                        "against 16.9 d for each place's usual date",
    "diffuse_knapweed": f"For the West only. Rests on 22 site-years at ten places, one of them on the Northwest coast; {CHECKED}",
    "hoary_alyssum": f"For the West only; the eastern dates are a separate threshold. The photo classifier was trained partly on photos labelled by eye by an AI model (Claude), and {CHECKED}",
}
# The registry marks these low confidence: spring 2026, which the fit had not seen, went worse than the error its dates carry, or the error is close to the limit.
CAVEATS = {
    "houndstongue": "On spring 2026 forecasts from this threshold missed by 11.7 d at 12 places, against the 6.7 d these dates carry, and it flowered about "
                    "10 days earlier than usual, so real dates can fall outside the range",
    "orange_hawkweed": "On spring 2026 forecasts from this threshold missed by 8.9 d at 13 places, against the 5.6 d these dates carry, and by 11.7 d on the "
                       "Northwest coast, so real dates can fall outside the range",
    "hoary_alyssum": "Rough dates: on unseen years and in new regions the threshold misses by about 14.5 d, just under the limit of 15, and no less than each place's own "
                     "usual date",
}


def qualifying() -> pd.DataFrame:
    s = pd.read_csv(OUT / "summary_labelled.csv").set_index("key")
    bad = [k for k in KEYS if not bool(s.typical_dates[k])]
    if bad:
        raise SystemExit(f"do not meet the marks for typical dates: {bad}")
    return s


def fitted(key: str) -> pd.DataFrame:
    return pd.read_csv(OUT / f"{key}_labelled_onsets.csv", parse_dates=["onset"])


def points(us_shp: Path, ca_shp: Path):
    """Each species' densest spot in each county, inside the tested area; and the state or province of every fitted site."""
    import shapefile
    from shapely.geometry import Point, shape
    from shapely.strtree import STRtree

    import build_west_points as bw
    from west_page import STATES

    qualifying()
    r = shapefile.Reader(str(us_shp))
    polys = [(shape(r.shape(i).__geo_interface__), x["GEOID"], x["NAMELSAD"], x["STUSPS"]) for i, x in enumerate(r.iterRecords()) if x["STUSPS"] in STATES]
    polys += [(g, "", name, st) for g, name, st in bw.counties(us_shp, ca_shp) if st in ("BC", "AB")]
    tree = STRtree([p[0] for p in polys])
    where = lambda lat, lon: polys[int(tree.nearest(Point(lon, lat)))]  # noqa: E731
    d = wf.observations(True)
    states = {}
    wf.RADIUS_KM, wf.BAND_M, wf.MIN_POOL = RADIUS_KM, BAND_M, MIN_SEEN
    for key in KEYS:
        f = fitted(key)
        states[key] = {s: where(g.lat.iloc[0], g.lon.iloc[0])[3] for s, g in f.groupby("site")}
        n = f.region.value_counts()
        regions = n.index[n >= MIN_REGION]
        x = d[(d.key == key) & d.use].reset_index(drop=True)
        p, _ = wf.build_sites(x)
        total = len(p)
        p = p[p.region.isin(regions) & p.lat.between(f.lat.min() - TOL_LAT, f.lat.max() + TOL_LAT) & p.elev.between(f.elev.min() - TOL_M, f.elev.max() + TOL_M)]
        rows = []
        for q in p.itertuples():
            _, geoid, name, st = where(q.lat, q.lon)
            if geoid:
                rows.append({"state": st, "geoid": geoid, "name": name, "lat": q.lat, "lon": q.lon, "elev_ft": int(round(q.elev * 3.281, -1)), "seen": q.pool,
                             "region": q.region})
        out = pd.DataFrame(rows).sort_values("seen", ascending=False).drop_duplicates("geoid").sort_values("geoid")
        out.to_csv(OUT / f"points_{key}.csv", index=False)
        print(f"{key}: {total} spots, {len(p)} in the tested area ({', '.join(sorted(regions))}), {len(out)} US counties: {out.state.value_counts().to_dict()}", flush=True)
    (OUT / "site_states.json").write_text(json.dumps(states, indent=1))


def threshold_bundle(s, on: pd.DataFrame, tag: str, rule: str, states: list[str]) -> Path:
    import export_species_bundles as us

    key = s.key
    scan = pd.DataFrame([spf.evaluate(on, a, b, loro=False) for a in wf.STARTS for b in spf.BASES]).dropna(subset=["loyo"])
    near, best = scan[scan.loyo <= scan.loyo.min() + 0.5], scan.sort_values("loyo").iloc[0]
    if (best.start, float(best.base_F), best.threshold, best.loyo) != (s.start, s.base_F, s.threshold, s.loyo):
        raise SystemExit(f"{key}: the saved onsets do not give the saved fit: {best.to_dict()}")
    hand, eye = us.CHECKS / f"{key}_hand_labels.csv", us.CHECKS / "eye_check" / f"{key}.csv"
    files = [(f"photos labelled in flower in the West ({s.common_name}): people's tags and classifier labels", LABELS / f"{key}.csv"),
             ("western per-species classifier summary (out-of-region precision and recall)", LABELS.parent / "classifier_summary.csv"),
             ("western classifier-only vs tags-only onset agreement", OUT / "agreement.csv")]
    files += [(f"photos labelled by eye for training ({s.common_name})", hand)] if hand.exists() else []
    files += [(f"photos labelled by eye to check first-flowering dates ({s.common_name})", eye)] if eye.exists() else []
    inputs = [{"kind": "derived", "label": label, "file": str(f.resolve()), "sha256": us.sha256(f),
               "note": "built by examples/label_flowers from iNaturalist observations and photos"} for label, f in files]
    for site, g in on.groupby("site"):
        ds = rf.daymet_near(g.lat.iloc[0], g.lon.iloc[0])
        inputs.append({"kind": "daymet", "label": f"western site {site} ({g.elev.iloc[0]} m)", "file": str(Path(ds.attrs["cache_file"]).resolve()),
                       "sha256": us.sha256(ds.attrs["cache_file"]), "url": ds.attrs["request_url"], "params": ds.attrs["request_params"],
                       "note": "Daymet single-pixel CSV response as served"})
    entry = {
        "scientific_name": s.scientific_name, "inaturalist_taxon_id": s.inat_id, "stage": STAGE, "data_source": "iNaturalist", "threshold": s.threshold,
        "units": "F", "base": s.base_F, "upper": None, "method": "simple", "season_start": s.start, "region_states": states,
        "lat_range": [round(float(on.lat.min()), 2), round(float(on.lat.max()), 2)], "n_site_years": len(on), "n_seasons": int(on.season.nunique()),
        "seasons": [int(on.season.min()), int(on.season.max())], "loyo_rmse_days": s.loyo, "baseline_rmse_days": s.calendar, "r": None,
        "bias_days": float(best.bias), "plausible_base_range": [float(near.base_F.min()), float(near.base_F.max())], "loro_rmse_days": s.loro,
        "inputs": inputs, "note": f"{NOTES[key]}. Fitted sites lie at {on.elev.min()}-{on.elev.max()} m",
        **({"caveat": CAVEATS[key]} if key in CAVEATS else {}),
    }
    bundle = {
        "format": "phenocast-threshold-bundle/1", "generated": us.RUN_DATE, "run_tag": tag, "phenocast_version": pc.__version__,
        "method": {
            "degree_days": f"simple average, base {s.base_F:g} F, accumulated from {s.start}",
            "weather": "Daymet V4 R1 single-pixel daily tmin/tmax at each site, 2017-2025",
            "onset": "5th percentile of the year's iNaturalist photos in flower up to 15 October, after dropping early strays: people's 'flowers' annotations where "
                     "present, elsewhere a per-species classifier (openly licensed photos only); sites need >= 10 photos a year",
            "sites": "groups of flowering photos within 50 km and 200 m of elevation, west of 104 W, 31-51.5 N (examples/west_fit.py)",
            "threshold": "mean cumulative degree-days on the observed onset dates",
            "scoring": "leave-one-year-out and leave-one-region-out; baseline = the same site's mean onset day in its other years",
            "start_and_base": "chosen from a scan of starts (1 Jan, 1 Feb, 1 Mar, 1 Apr) and bases (32-50 F)", "acceptance": rule,
        },
        "thresholds": [entry],
    }
    out = cp.OUT / f"registry_bundle_{tag}_{us.RUN_DATE}.json"
    out.write_text(json.dumps(bundle, indent=1, default=str))
    return out


def export(gazetteer: Path):
    summary, taxa = qualifying(), {k: (c, sci, i) for k, c, sci, i in SPECIES}
    all_states = json.loads((OUT / "site_states.json").read_text())
    table = []
    for key in KEYS:
        r, on = summary.loc[key], fitted(key)
        common, sci, inat = taxa[key]
        s = SimpleNamespace(key=key, common_name=common, scientific_name=sci, inat_id=int(inat), start=r.start, base_F=float(r.base_F),
                            threshold=float(r.threshold), loyo=float(r.loyo), loro=float(r.loro), calendar=float(r.calendar))
        cover = bd.coverage(on, s, s.loro)
        rule = (f"typical dates for the West, not a forecast: at least {bd.MIN_SITE_YEARS} site-years over {bd.MIN_SEASONS} seasons, leave-one-region-out error "
                f"{s.loro} d (at most {bd.MAX_LORO:g}, and within {bd.SLACK} d of a line on latitude and elevation, {r.geography} d); "
                f"{cover:.0%} of observed onsets fall in their site's range")
        tag = f"broad-west-{key}"
        threshold_bundle(s, on, tag, rule, sorted(set(all_states[key].values())))
        pts = pd.read_csv(OUT / f"points_{key}.csv", dtype={"geoid": str})
        wx = bd.fetch_weather(pts, OUT / f"{key}_daymet_jan-sep_2001-2024.csv.gz", 9)
        rows = bd.county_rows(s, pts, bd.read_weather(wx), STAGE)
        ft = pts.set_index("geoid").elev_ft
        for row in rows:
            row["elev_ft"] = int(ft[row["geoid"]])
        bd.write_county_bundle(
            s, rows, tag=tag, rule=rule, caveat=CAVEATS.get(key), stage=STAGE, wx=wx, months="January-September",
            where="county's densest spot of flowering sightings", kind="census_gazetteer", points_file=gazetteer,
            domain=f"western counties with a spot of {MIN_SEEN} or more flowering sightings within {RADIUS_KM:g} km and {BAND_M:g} m of elevation, in regions with "
                   f"{MIN_REGION} or more fitted site-years and within {TOL_LAT} degrees and {TOL_M:g} m of the fitted sites' latitudes and elevations",
            extra={"points": "densest spots of flowering sightings in each county", "point": "spot in the county where the species has been seen flowering most, not the county's centre"})
        days = [x["doy_p50"] for x in rows]
        table.append({"key": key, "threshold": s.threshold, "base_F": s.base_F, "start": s.start, "loro": s.loro, "coverage": round(cover, 2), "counties": len(rows),
                      "of": len(pts), "p50_first": min(days), "p50_last": max(days), "feet": f"{ft.min()}-{ft.max()}"})
        print(table[-1], flush=True)
    pd.DataFrame(table).to_csv(OUT / "west_dates.csv", index=False)


if __name__ == "__main__":
    if sys.argv[1:2] == ["points"] and len(sys.argv) == 4:
        points(Path(sys.argv[2]), Path(sys.argv[3]))
    elif sys.argv[1:2] == ["export"] and len(sys.argv) == 3:
        export(Path(sys.argv[2]))
    else:
        sys.exit(__doc__)
