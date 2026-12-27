"""Put the fits of south_fit.py (southern and Texas networks) and north_fit.py that enter the catalogue, or get typical dates, where the exports look for them.

The exports (export_species_bundles.py, export_canada_county_dates.py, broad_dates.py, species_explorer.py) read species_fit.py's files:
output/species_fit/<key>[_labelled]_onsets.csv and _scan.csv, and a row in species_fit[_labelled]_summary.csv. Nothing is fitted again. For the southern
species, which south_fit.py describes more briefly, the missing fields (bias, bases about as good, model error for forecasts) are worked out from its saved
onsets as in species_fit.py, and the scores must match the ones it saved.

Run:  cd examples && ../.venv/bin/python adopt_fits.py
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor

import pandas as pd

import calibrate_plants as cp
import north_fit as nf
import range_fit as rf
import south_fit as sf
import species_fit as spf

SOUTH = {"star_of_bethlehem": "ORUM", "bouncing_bet": "SAOF4", "moth_mullein": "VEBL", "everlasting_pea": "LALA4", "ground_ivy": "GLHE2"}
TEXAS = {"chinaberry": "MEAZ", "alligatorweed": "ALPH"}  # fitted by south_fit.py with SITES=texas
NORTH = ["black_locust", "false_indigo", "meadow_hawkweed", "water_forgetmenot", "moneywort", "goutweed", "chinese_wisteria", "garden_valerian"]
FROM_TAGS = {"star_of_bethlehem", "ground_ivy"}  # people's tags only; the others also use classified photos
SPECS = {k: (k, *sf.SPECIES[c][:2], sf.INAT[c], None, sf.SPECIES[c][2]) for k, c in (SOUTH | TEXAS).items()}  # as in species_fit.SPECIES
for _k in SOUTH:
    spf.SETTINGS[_k] = dict(spf.DEFAULT, network="south")
for _k in TEXAS:
    spf.SETTINGS[_k] = dict(spf.DEFAULT, network="texas")
SDS = (0, 3, 4, 5, 6, 7)


def south_row(key: str) -> dict:
    network = "texas" if key in TEXAS else "south"
    code, folder = (SOUTH | TEXAS)[key], cp.OUT / f"{network}_fit"
    s = pd.read_csv(folder / "summary.csv").set_index("key").loc[code]
    d = pd.read_csv(folder / f"{code}_onsets.csv", parse_dates=["onset"])
    scan = pd.read_csv(folder / f"{code}_scan.csv")
    f = spf.evaluate(d, s.start, float(s.base))
    if (f["threshold"], f["loyo"], f["loro"]) != (s.threshold, s.loyo, s.loro):
        raise SystemExit(f"{key}: the saved onsets do not give the saved scores: {f}")
    near = scan[scan.loyo <= scan.loyo.min() + 0.5]
    sk = rf.forecast_skill(d, s.start, sds=SDS, base=float(s.base))
    cov = {sd: float(sk[f"in_{sd}"].mean()) for sd in SDS}
    sd = min(cov, key=lambda x: abs(cov[x] - 0.8) + (0.01 if cov[x] < 0.8 else 0))
    name = key if key in FROM_TAGS else f"{key}_labelled"
    d.to_csv(spf.OUT / f"{name}_onsets.csv", index=False)
    scan.to_csv(spf.OUT / f"{name}_scan.csv", index=False)
    _, common, sci, inat, npn, end = SPECS[key]
    return {"key": name, "source": "tags" if key in FROM_TAGS else "labels", "common_name": common, "scientific_name": sci, "inaturalist_taxon_id": inat,
            "npn_species_id": npn, "window_end": end, "stage": "flowering_onset_range", "annotation": "flowers", "network": network, "site_years": len(d),
            "sites": d.site.nunique(), "seasons": d.season.nunique(), "calendar_rmse": s.calendar, "start": s.start, "base_F": float(s.base),
            "threshold": s.threshold, "loyo_rmse": s.loyo, "loro_rmse": s.loro, "lat_r": s.lat_r, "bias": f["bias"],
            "near_starts": ",".join(sorted(near.start.unique())), "near_bases": f"{near.base_F.min():.0f}-{near.base_F.max():.0f}",
            "median_onset": (pd.Timestamp("2025-01-01") + pd.Timedelta(days=int(d.onset.dt.day_of_year.median()) - 1)).strftime("%d %b"),
            "verdict": s.verdict, "forecast_n": len(sk), "forecast_rmse": round(rf.rmse(sk.err), 2), "model_sd_days": sd, "coverage_at_sd": round(cov[sd], 2),
            "lat_line": s.lat_line}


def main():
    with ProcessPoolExecutor(3) as ex:
        rows = list(ex.map(south_row, SOUTH | TEXAS))
    north = pd.read_csv(nf.SUMMARY).set_index("key").loc[NORTH].reset_index()
    rows = pd.concat([pd.DataFrame(rows), north.assign(key=north.key + "_labelled")], ignore_index=True)
    for file, new in (("species_fit_summary.csv", rows[rows.source == "tags"]), ("species_fit_labelled_summary.csv", rows[rows.source == "labels"])):
        old = pd.read_csv(cp.OUT / file)
        pd.concat([old[~old.key.isin(new.key)], new], ignore_index=True).to_csv(cp.OUT / file, index=False)
    cols = ["key", "site_years", "sites", "start", "base_F", "threshold", "loyo_rmse", "loro_rmse", "calendar_rmse", "lat_line", "near_starts", "near_bases",
            "model_sd_days", "coverage_at_sd", "forecast_rmse", "verdict"]
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(rows[cols].to_string(index=False))
    for r in rows.itertuples():
        d = pd.read_csv(spf.OUT / f"{r.key}_onsets.csv")
        print(f"{r.key}: {d.lat.min()}-{d.lat.max()} N, {d.season.min()}-{d.season.max()}, {', '.join(sorted({s.split()[-1] for s in d.site}))}")


if __name__ == "__main__":
    main()
