# First-flowering dates from people's tags vs from model labels, and what they say about the
# fitted Amur honeysuckle threshold this far north. Run with phenocast's own environment.
import sys

import numpy as np
import pandas as pd

import os
WORK = os.environ.get("LABEL_DIR", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "output", "label_flowers"))
os.makedirs(WORK, exist_ok=True)
os.chdir(WORK)

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # phenocast/examples
import range_fit as rf
import phenocast as pc
from phenocast.validate import observed_onsets
from validate_inat import wifdn_months

SITES = {"Madison WI": (43.07, -89.40), "Milwaukee WI": (43.04, -87.91), "Chicago IL": (41.88, -87.63)}
L = pd.read_csv("labelled.csv", parse_dates=["observed_on"])
L = L[L.observed_on.dt.year.between(2017, 2025)]


def onsets(df, col):
    rows = []
    for (sp, site), g in df.groupby(["species", "site"]):
        days = g.loc[g[col] == 1, "observed_on"]
        counts = days.value_counts().sort_index()
        if counts.empty:
            continue
        for season, r in observed_onsets(counts, q=0.05, window_end="07-15", min_obs=10).iterrows():
            if r.onset.day_of_year > 7:
                rows.append({"species": sp, "site": site, "season": int(season), "onset": r.onset, "n": int(r.n_obs)})
    return pd.DataFrame(rows).set_index(["species", "site", "season"])

person = onsets(L[L.source == "person"], "flowering")            # what the fit uses today
model = onsets(L, "model_label")                                 # model alone, ignoring people's tags
both = onsets(L, "label")                                        # people's tags where present, model elsewhere

print("A. Model-only first-flowering date vs people's tags (site-years with >=10 tagged flowering photos)")
j = person.join(model, lsuffix="_person", rsuffix="_model", how="inner")
j["err"] = (j.onset_model - j.onset_person).dt.days
print(j[["n_person", "n_model", "onset_person", "onset_model", "err"]].to_string())
print(f"   mean error {j.err.mean():+.1f} d, RMSE {np.sqrt((j.err**2).mean()):.1f} d, n={len(j)}\n")

print("B. Usable site-years (>=10 flowering photos), people's tags only -> with model labels")
cov = pd.DataFrame({"tags_only": person.groupby(level=[0, 1]).size(), "with_labels": both.groupby(level=[0, 1]).size()}).fillna(0).astype(int)
print(cov.to_string(), "\n")
both.reset_index().assign(onset=lambda d: d.onset.dt.date).to_csv("onsets_labelled.csv", index=False)

print("C. Amur honeysuckle: fitted threshold (1155 F-days, base 35 F, from 1 Jan) vs labelled first flowering")
ev = pc.catalog.get("amur_honeysuckle", "flowering_onset_range")
rows = []
for site, (lat, lon) in SITES.items():
    cum = rf.cum_dd(lat, lon, ev.base, ev.start)
    for sp in ["Lonicera maackii", "Lonicera morrowii", "Lonicera tatarica", "Lonicera x bella"]:
        for season in range(2017, 2026):
            if (sp, site, season) not in both.index:
                continue
            o = both.loc[(sp, site, season)]
            pred = rf.predict(cum, season, ev.threshold)
            rows.append({"species": sp, "site": site, "season": season, "n": o.n, "observed": o.onset.date(),
                         "amur_model": pred.date() if pd.notna(pred) else None,
                         "err_days": (pred - o.onset).days if pd.notna(pred) else np.nan,
                         "dd_at_onset": round(float(cum.get(o.onset, np.nan)))})
C = pd.DataFrame(rows)
print(C.to_string(index=False))
print(C.groupby("species").agg(n=("err_days", "size"), bias=("err_days", "mean"),
                               rmse=("err_days", lambda e: np.sqrt((e**2).mean())), dd_mean=("dd_at_onset", "mean")).round(1).to_string(), "\n")

print("D. Wisconsin calendar (WIFDN, local only): one 'bush honeysuckles' (Lonicera spp.) entry")
months = wifdn_months("Plants", "Lonicera spp.", "flowers present")
print("   flowering months:", months)
for sp, d in both.reset_index().groupby("species"):
    e = (d.onset.map(lambda t: pd.Timestamp(t.year, months[0], 15)) - d.onset).dt.days
    print(f"   {sp}: '15th of the first month' RMSE {np.sqrt((e**2).mean()):.1f} d over {len(d)} site-years")
C.to_csv("amur_threshold_check.csv", index=False)
