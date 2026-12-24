# Do classifier-only first-flowering dates agree with dates from people's tags? And how many
# usable site-years does labelling add? Run with phenocast's own environment after scale_label.py.
# Tags-only onsets are themselves noisy: with 10-19 tagged photos the 5th percentile is close to the
# earliest one. So the disagreement is compared with a baseline: the RMSE between the classifier-only
# onset and onsets from random subsamples of the classifier's flowering photos of the same size as the
# tagged set. Rule (amended 2026-12-20 after the first species, Callery pear, showed tags-only dates
# are not ground truth): with >= 5 checkable site-years, a species passes if its RMSE is at most 1.5x
# its baseline and |mean error| <= 3 days; with fewer, the pooled figures over all species decide.
import os, sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import species_fit as spf  # noqa: E402
from phenocast.validate import observed_onsets  # noqa: E402

SPEC = {s[0]: s for s in spf.SPECIES + spf.BATCH2 + spf.BATCH3 + spf.BATCH4 + spf.BATCH5 + spf.BATCH6 + spf.BATCH7}
summ = pd.read_csv(spf.LABELS_DIR.parent / "classifier_summary.csv")
rows, all_err, all_sq = [], [], []
rng = np.random.default_rng(0)
for r in summ.itertuples():
    if r.verdict != "labelled":
        rows.append({"key": r.key, "check": r.verdict}); continue
    wend = SPEC[r.key][5]
    on = {c: spf.labelled_onsets(r.key, wend, c) for c in ("flowering", "model_label", "label")}
    none = pd.DataFrame({"site": [], "season": [], "onset": pd.to_datetime([]), "n_obs": []})
    on = {c: o if len(o) else none for c, o in on.items()}  # a species may have no site-year from tags alone
    tags, model = (on[c].set_index(["site", "season"]).onset for c in ("flowering", "model_label"))
    j = pd.concat([tags.rename("tags"), model.rename("model")], axis=1, join="inner")
    err = (j.model - j.tags).dt.days
    n = len(err)
    rmse = float(np.sqrt((err ** 2).mean())) if n else np.nan
    lab = pd.read_csv(spf.LABELS_DIR / f"{r.key}.csv", parse_dates=["observed_on"])
    ntag = on["flowering"].set_index(["site", "season"]).n_obs
    sq = []
    for (site, season) in j.index:
        days = lab[(lab.site == site) & (lab.model_label == 1) & (lab.observed_on.dt.year == season)].drop_duplicates("id").observed_on
        for _ in range(100):
            sub = days.sample(min(len(days), int(ntag[(site, season)])), random_state=rng).value_counts().sort_index()
            o = observed_onsets(sub, q=0.05, window_end=wend, min_obs=1)
            if season in o.index:
                sq.append(((o.loc[season, "onset"] - j.loc[(site, season), "model"]).days) ** 2)
    base = float(np.sqrt(np.mean(sq))) if sq else np.nan
    all_err.extend(err.tolist()); all_sq.extend(sq)
    ok = n >= 5 and rmse <= 1.5 * base and abs(err.mean()) <= 3
    rows.append({"key": r.key, "site_years_tags": len(on["flowering"]), "site_years_labelled": len(on["label"]),
                 "seasons_labelled": on["label"].season.nunique() if len(on["label"]) else 0,
                 "agree_n": n, "agree_bias": round(float(err.mean()), 1) if n else np.nan, "agree_rmse": round(rmse, 1),
                 "subsample_rmse": round(base, 1),
                 "check": "pass" if ok else ("too few to check" if n < 5 else "fail")})
out = pd.DataFrame(rows)
e = np.array(all_err)
pooled = {"n": len(e), "bias": round(float(e.mean()), 1), "rmse": round(float(np.sqrt((e ** 2).mean())), 1),
          "subsample_rmse": round(float(np.sqrt(np.mean(all_sq))), 1)}
pooled_ok = pooled["rmse"] <= 1.5 * pooled["subsample_rmse"] and abs(pooled["bias"]) <= 3
out.loc[out.check == "too few to check", "check"] = "pooled pass" if pooled_ok else "pooled fail"
out.to_csv(spf.LABELS_DIR.parent / "onset_agreement.csv", index=False)
print(summ.to_string(index=False), "\n")
print(out.to_string(index=False))
print("pooled:", pooled, "->", "pass" if pooled_ok else "fail")
