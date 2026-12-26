"""Ten northern species on classified photos, under the rules in docs/SOUTH_PROTOCOL.md (last section, written before their results).

Fits come from species_fit.py, with the 10-day limit and the typical-dates rule of south_fit.py added.

Run, with LABEL_DIR set to the folder holding their labels:  cd examples
  ../.venv/bin/python north_fit.py fit [key ...]           writes output/north_fit_summary.csv
  ../.venv/bin/python north_fit.py strays [key ...]        isolated first photos of accepted species (stray_check.py puts them on sheets)
  ../.venv/bin/python north_fit.py lists2026 <key ...>     2026 photos near the sites, listed only once a species' fit is final
  ../.venv/bin/python north_fit.py test2026 <key ...>      the one test on spring 2026, after label_flowers/south_label.py 2026 <key ...>
"""

from __future__ import annotations

import sys
from concurrent.futures import ProcessPoolExecutor

import pandas as pd

import calibrate_plants as cp
import range_fit as rf
import south_fit as sf
import species_fit as spf
from phenocast.validate import observed_onsets

KEYS = ["black_locust", "moneywort", "goutweed", "meadow_hawkweed", "false_indigo", "floating_primrose", "chinese_wisteria",
        "european_privet", "water_forgetmenot", "brown_knapweed"]
SPEC = {s[0]: s for s in spf.BATCH7 + spf.BATCH8}
SUMMARY = cp.OUT / "north_fit_summary.csv"


def fit(key: str) -> dict:
    spf.SETTINGS[key]["source"] = "labels"
    if not (spf.LABELS_DIR / f"{key}.csv").exists():
        return {"key": key, "verdict": "no classifier"}
    row = spf.fit_species(SPEC[key]) | {"key": key}
    if "loyo_rmse" not in row:
        return row
    d = pd.read_csv(spf.OUT / f"{key}_labelled_onsets.csv", parse_dates=["onset"])
    row["lat_line"] = round(sf.latitude_line(d), 2) if d.region.nunique() > 1 else float("nan")
    broad = len(d) >= 20 and row["seasons"] >= 5 and row["loro_rmse"] <= 15 and row["loro_rmse"] <= row["lat_line"] + 0.5
    if row["verdict"] != "accepted" or row["loyo_rmse"] > 10:
        row["verdict"] = "typical dates" if broad else "too little data" if len(d) < 20 else "rejected"
    return row


def fits(keys: list[str]):
    spf.OUT.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(3) as ex:
        t = pd.DataFrame(ex.map(fit, keys))
    if SUMMARY.exists():  # keep the other species' results
        old = pd.read_csv(SUMMARY)
        pd.concat([old[~old.key.isin(t.key)], t], ignore_index=True).to_csv(SUMMARY, index=False)
    else:
        t.to_csv(SUMMARY, index=False)
    cols = ["key", "site_years", "sites", "seasons", "start", "base_F", "threshold", "loyo_rmse", "loro_rmse", "calendar_rmse", "lat_line", "model_sd_days", "median_onset", "verdict"]
    print("\n" + t[[c for c in cols if c in t]].to_string(index=False))


def isolated(key: str) -> pd.DataFrame:
    """First flowering photos of a site-year more than 21 days ahead of the second (as stray_check.isolated)."""
    d = pd.read_csv(spf.LABELS_DIR / f"{key}.csv", parse_dates=["observed_on"])
    d = d[(d.label == 1) & ~d.id.isin(spf.EXCLUDE)]
    rows = []
    for r in spf.labelled_onsets(key, SPEC[key][5]).itertuples():
        near = d[(d.site == r.site) & (d.observed_on.dt.year == r.season)].drop_duplicates("id").sort_values("observed_on")
        gap = (near.observed_on.iloc[1] - near.observed_on.iloc[0]).days
        if gap > spf.STRAY_GAP_DAYS:
            rows.append({"key": key, "id": int(near.id.iloc[0]), "site": r.site, "observed_on": near.observed_on.iloc[0].date(), "gap": gap})
    return pd.DataFrame(rows)


def lists_2026(key: str):
    sys.path.insert(0, "label_flowers")
    from scale_lists import paged, row, save

    end, out = SPEC[key][5], []
    for o in paged({"taxon_id": SPEC[key][3], "quality_grade": "research,needs_id", "photos": "true", "d1": "2026-01-01", "d2": f"2026-{end}",
                    "swlat": 24, "swlng": -98, "nelat": 47.5, "nelng": -66}):
        r = row(o)
        for site, (lat, lon, region) in spf.sites("dense").items() if r else ():
            if spf._km(r["lat"], r["lng"], lat, lon) <= rf.RADIUS_KM:
                out.append({**r, "site": site, "region": region})
    save(out, str(spf.LABELS_DIR.parent / "lists" / f"{key}_2026.csv"))
    print(f"{key}: {len({r['id'] for r in out})} photos in 2026, {len({r['id'] for r in out if 'inaturalist-open-data' in r['photo']})} openly licensed", flush=True)


def every_onset(key: str) -> pd.DataFrame:
    """Every season's onset at every city, 2017-2026, from the same labels as the fit."""
    old = pd.read_csv(spf.LABELS_DIR / f"{key}.csv", parse_dates=["observed_on"])
    new = pd.read_csv(spf.LABELS_DIR.parent / f"{key}_2026_labelled.csv", parse_dates=["observed_on"])
    rows = []
    for city, (lat, lon, region) in spf.sites("dense").items():
        both = pd.concat([old[old.site == city], new[spf._km(lat, lon, new.lat, new.lng) <= rf.RADIUS_KM]])
        both = both[(both.label == 1) & ~both.id.isin(spf.EXCLUDE)].drop_duplicates("id")
        if both.empty:
            continue
        o = observed_onsets(both.observed_on.value_counts().sort_index(), q=0.05, window_end=SPEC[key][5], min_obs=10, max_gap_days=spf.STRAY_GAP_DAYS)
        rows += [{"city": city, "lat": lat, "lon": lon, "region": region, "season": int(s), "onset": r.onset, "n": int(r.n_obs)}
                 for s, r in o.iterrows() if r.onset.day_of_year > 7]
    return pd.DataFrame(rows)


def test_2026(key: str):
    import spring_2026_test as st

    fitted = pd.read_csv(spf.OUT / f"{key}_labelled_onsets.csv", parse_dates=["onset"])
    ahead = pd.Timestamp("2026-01-01") + pd.Timedelta(days=int(fitted.onset.dt.day_of_year.median()) - 1 - 28)
    st.run(key, {"fit": pd.read_csv(SUMMARY).set_index("key").loc[key], "fitted": fitted, "every": every_onset(key), "name": SPEC[key][1],
                 "dates": (ahead.strftime("%m-%d"), (ahead + pd.Timedelta(days=21)).strftime("%m-%d"))})


if __name__ == "__main__":
    what, chosen = sys.argv[1], sys.argv[2:]
    if what == "fit":
        fits(chosen or KEYS)
    elif what == "strays":
        t = pd.read_csv(SUMMARY)
        print(pd.concat([isolated(k) for k in chosen or t.key[t.verdict == "accepted"]]).to_string(index=False))
    else:
        for k in chosen:
            {"lists2026": lists_2026, "test2026": test_2026}[what](k)
