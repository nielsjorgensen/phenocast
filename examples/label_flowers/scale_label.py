# Per-species "in flower?" classifiers on the streamed embeddings, cross-fitted by region:
# every photo is labelled by a model that never saw a tagged photo from its region.
#   labelled/<key>.csv   - every listed observation with p_flower, model_label and label
#                          (label = the person's tag where there is one, else the model's)
#   classifier_summary.csv
# Rules fixed before looking at results: cutoff = lowest giving out-of-region precision >= 0.985;
# if none does with recall >= 0.6, the lowest giving >= 0.95; otherwise the species is not labelled.
import csv, glob, math, os, sys

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import precision_score, recall_score, roc_auc_score

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
WORK = os.environ.get("LABEL_DIR", os.path.join(HERE, "..", "output", "label_flowers", "scale"))
os.makedirs(os.path.join(WORK, "labelled"), exist_ok=True)
from scale_lists import KEYS  # noqa: E402
import species_fit as spf  # noqa: E402

SITES = spf.sites("dense")
SLAT = np.array([v[0] for v in SITES.values()]); SLON = np.array([v[1] for v in SITES.values()])
SREG = np.array([v[2] for v in SITES.values()])


def nearest_region(lat, lon):
    d = (SLAT - lat) ** 2 + ((SLON - lon) * math.cos(math.radians(lat))) ** 2
    return SREG[int(np.argmin(d))]


emb = {}
for f in sorted(glob.glob(os.path.join(WORK, "emb", "shard_*.npz"))):
    z = np.load(f)
    emb.update(zip(z["ids"].tolist(), z["emb"].astype(np.float32)))
print("embeddings", len(emb))


def cutoff(y, p):
    for target in (0.985, 0.95):
        for t in np.arange(0.5, 0.96, 0.01):
            k = p >= t
            if k.sum() and precision_score(y, k) >= target and recall_score(y, k) >= 0.6:
                return round(float(t), 2), target
    return None, None


summary = []
for key in sys.argv[1:] or KEYS:
    lst = pd.read_csv(os.path.join(WORK, "lists", f"{key}.csv"))
    tr = pd.read_csv(os.path.join(WORK, "train", f"{key}.csv"))
    tr["region"] = [nearest_region(a, b) for a, b in zip(tr.lat, tr.lng)]
    tagged = pd.concat([lst[lst.tagged == 1].drop_duplicates("id"), tr]).drop_duplicates("id")
    tagged = tagged[tagged.id.isin(emb)].reset_index(drop=True)
    # untagged observations without an embedding (photo not in the open-data store) are dropped;
    # tagged ones stay, so people's tags still count
    lst = lst[lst.id.isin(emb) | (lst.tagged == 1)].reset_index(drop=True)
    has = lst.id.isin(emb).to_numpy()
    X = np.stack([emb[i] for i in tagged.id]); y = tagged.flowering.to_numpy()
    row = {"key": key, "tagged": len(tagged), "tagged_flowering": int(y.sum()), "listed": len(lst), "embedded": int(has.sum())}
    if y.sum() < 40 or (1 - y).sum() < 40:
        row["verdict"] = "too few tagged photos to train"
        summary.append(row); print(row); continue
    # out-of-region probabilities for tagged photos, and the model used for each region's listed photos
    oof = np.full(len(tagged), np.nan); p_list = np.full(len(lst), np.nan); fallback = []
    full = LogisticRegression(max_iter=3000, class_weight="balanced").fit(X, y)
    for reg in sorted(set(tagged.region) | set(lst.region)):
        k = (tagged.region != reg).to_numpy()
        if y[k].sum() >= 30 and (1 - y[k]).sum() >= 30:
            m = LogisticRegression(max_iter=3000, class_weight="balanced").fit(X[k], y[k])
        else:
            m = full; fallback.append(reg)
        if (~k).any():
            oof[~k] = m.predict_proba(X[~k])[:, 1]
        kl = (lst.region == reg).to_numpy() & has
        if kl.any():
            p_list[kl] = m.predict_proba(np.stack([emb[i] for i in lst.id[kl]]))[:, 1]
    t, target = cutoff(y, oof)
    row.update({"auc": round(roc_auc_score(y, oof), 3), "cutoff": t, "precision_target": target,
                "fallback_regions": ",".join(fallback)})
    if t is None:
        row["verdict"] = "classifier not precise enough"
        summary.append(row); print(row); continue
    row.update({"precision": round(precision_score(y, oof >= t), 3), "recall": round(recall_score(y, oof >= t), 3),
                "verdict": "labelled"})
    lst["p_flower"] = p_list.round(3)
    lst["model_label"] = np.where(has, (p_list >= t).astype(int), -1)  # -1: no photo embedded
    lst["label"] = np.where(lst.tagged == 1, lst.flowering, lst.model_label)
    lst.drop(columns=["photo"]).to_csv(os.path.join(WORK, "labelled", f"{key}.csv"), index=False)
    row["flowering_tags"] = int(lst.drop_duplicates("id").flowering.sum())
    row["flowering_labelled"] = int(lst.drop_duplicates("id").label.sum())
    summary.append(row); print(row, flush=True)
pd.DataFrame(summary).to_csv(os.path.join(WORK, "classifier_summary.csv"), index=False)
