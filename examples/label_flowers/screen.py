# Screen "in flower?" classifiers on tagged training photos alone, before a species' full photo set is listed and
# streamed (scale_lists.py --train-only, then scale_embed.py). Same model, cross-fitting by region and cutoff rule as
# scale_label.py, which decides again on all tagged photos. Training photos are about half flowering by design, so
# precision is computed at the share of flowering among all tagged photos in the East (one count request each, cached).
#   usage: screen.py <key ...>    writes screen.csv
import glob, json, math, os, sys

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
WORK = os.environ.get("LABEL_DIR", os.path.join(HERE, "..", "output", "label_flowers", "scale"))
import species_fit as spf  # noqa: E402
from scale_lists import EAST, SPEC, get  # noqa: E402

SITES = np.array([(v[0], v[1]) for v in spf.sites("dense").values()])
REGION = np.array([v[2] for v in spf.sites("dense").values()])
emb = {}
for f in sorted(glob.glob(os.path.join(WORK, "emb", "shard_*.npz"))):
    z = np.load(f)
    emb.update(zip(z["ids"].tolist(), z["emb"].astype(np.float32)))
RATES = os.path.join(WORK, "tag_rates.json")
rates = json.load(open(RATES)) if os.path.exists(RATES) else {}


def flowering_rate(key):
    """Share of flowering among all tagged photos in the East, 2017-2025, within the species' window."""
    if key not in rates:
        q = {"taxon_id": SPEC[key][3], "term_id": 12, "quality_grade": "research,needs_id", "photos": "true", "per_page": 1,
             "d1": "2017-01-01", "d2": "2025-12-31", "month": ",".join(map(str, range(1, int(SPEC[key][5][:2]) + 1))), **EAST}
        rates[key] = get({**q, "term_value_id": 13})["total_results"] / get(q)["total_results"]
        json.dump(rates, open(RATES, "w"))
    return rates[key]


fit = lambda a, b: LogisticRegression(max_iter=3000, class_weight="balanced").fit(a, b)  # noqa: E731
rows = []
for key in sys.argv[1:]:
    t = pd.read_csv(os.path.join(WORK, "train", f"{key}.csv"))
    t = t[t.id.isin(emb)].reset_index(drop=True)
    y = t.flowering.to_numpy()
    row = {"key": key, "flowering": int(y.sum()), "other": int((1 - y).sum())}
    rows.append(row)
    if min(row["flowering"], row["other"]) < 40:
        row["screen"] = "too few tagged photos to train"; print(row); continue
    X = np.stack([emb[i] for i in t.id])
    reg = np.array([REGION[np.argmin((SITES[:, 0] - a) ** 2 + ((SITES[:, 1] - b) * math.cos(math.radians(a))) ** 2)]
                    for a, b in zip(t.lat, t.lng)])
    p = np.empty(len(y))
    for r in np.unique(reg):
        k = reg != r
        m = fit(X[k], y[k]) if min(y[k].sum(), (1 - y[k]).sum()) >= 30 else fit(X, y)
        p[~k] = m.predict_proba(X[~k])[:, 1]
    row["auc"] = round(roc_auc_score(y, p), 3)
    row["screen"], rate = "fail", flowering_rate(key)
    row["rate"] = round(rate, 3)

    def scores(c):
        tpr, fpr = (p[y == 1] >= c).mean(), (p[y == 0] >= c).mean()
        return (tpr * rate / (tpr * rate + fpr * (1 - rate)) if tpr else 0.0), tpr

    for target in (0.985, 0.95):
        ok = [c for c in np.arange(0.5, 0.96, 0.01) if scores(c)[0] >= target and scores(c)[1] >= 0.6]
        if ok:
            row.update({"cutoff": round(float(ok[0]), 2), "precision": round(float(scores(ok[0])[0]), 3),
                        "recall": round(float(scores(ok[0])[1]), 3), "screen": "pass"})
            break
    else:
        best = max((scores(c)[0], c) for c in np.arange(0.5, 0.96, 0.01) if scores(c)[1] >= 0.6)
        row["best_precision"] = round(float(best[0]), 3)
    print(row, flush=True)
pd.DataFrame(rows).to_csv(os.path.join(WORK, "screen.csv"), index=False)
