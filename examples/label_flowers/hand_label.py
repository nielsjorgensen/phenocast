# "In flower?" classifier trained on labels assigned by eye, for species whose flowering tags are too few or
# too uneven (scale_label.py trains on people's tags). Same embeddings, same cross-fitting by region and the
# same rules, fixed before looking at results: cutoff = lowest giving out-of-region precision >= 0.985 with
# recall >= 0.6; if none, the lowest giving >= 0.95; otherwise the species is not labelled. With a "batch" column,
# precision is estimated at the "random" batch's flowering rate, so flowering photos added on purpose do not inflate it.
# A "chosen" batch (photos picked by a model's score) is used for training only: precision and recall come from the random photos.
#   usage: hand_label.py <key> <hand_labels.csv> <stages counted as flowering, e.g. F> [train]
#   with "train", labelled photos outside the sites (train/<key>.csv) are used too, each in its nearest site's region
#   hand labels: id, observed_on, stage (X = can't tell, left out)
#   writes labelled/<key>.csv in scale_label.py's format (label = the person's tag where there is one,
#   else the model's) and prints the classifier's out-of-region scores
import glob, os, sys
from types import SimpleNamespace

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import precision_score, recall_score, roc_auc_score

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ.get("LABEL_DIR", os.path.join(HERE, "..", "output", "label_flowers", "scale"))
emb = {}
for f in sorted(glob.glob(os.path.join(WORK, "emb", "shard_*.npz"))):
    z = np.load(f)
    emb.update(zip(z["ids"].tolist(), z["emb"].astype(np.float32)))


def cutoff(y, p):  # as in scale_label.py
    for target in (0.985, 0.95):
        for t in np.arange(0.5, 0.96, 0.01):
            k = p >= t
            if k.sum() and precision_score(y, k) >= target and recall_score(y, k) >= 0.6:
                return round(float(t), 2), target
    return None, None


sl = SimpleNamespace(WORK=WORK, emb=emb, cutoff=cutoff)
key, hand_path, positive = sys.argv[1], sys.argv[2], set(sys.argv[3])
lst = pd.read_csv(os.path.join(sl.WORK, "lists", f"{key}.csv"))
hand = pd.read_csv(hand_path)
where = lst.drop_duplicates("id")[["id", "lat", "lng", "region"]]
if "train" in sys.argv[4:]:
    sys.path.insert(0, os.path.join(HERE, ".."))
    import species_fit as spf

    lat, lon, reg = (np.array(v) for v in zip(*spf.sites("dense").values()))

    def nearest_region(a, b):  # as in scale_label.py
        return reg[int(np.argmin((lat - a) ** 2 + ((lon - b) * np.cos(np.radians(a))) ** 2))]

    tr = pd.read_csv(os.path.join(sl.WORK, "train", f"{key}.csv"))
    tr = tr[~tr.id.isin(where.id)].drop_duplicates("id")
    tr["region"] = [nearest_region(a, b) for a, b in zip(tr.lat, tr.lng)]
    where = pd.concat([where, tr[["id", "lat", "lng", "region"]]])
hand = hand[(hand.stage != "X") & hand.id.isin(sl.emb)].merge(where, on="id")
X = np.stack([sl.emb[i] for i in hand.id]); y = hand.stage.isin(positive).to_numpy().astype(int)
row = {"key": key, "hand_labels": len(hand), "flowering": int(y.sum())}
fit = lambda a, b: LogisticRegression(max_iter=3000, class_weight="balanced").fit(a, b)  # noqa: E731
oof = np.full(len(y), np.nan)
for reg in sorted(hand.region.unique()):
    k = (hand.region != reg).to_numpy()
    oof[~k] = fit(X[k], y[k]).predict_proba(X[~k])[:, 1]
rnd = (hand.batch == "random").to_numpy() if "batch" in hand else np.ones(len(y), bool)
score = rnd if "batch" in hand and (hand.batch == "chosen").any() else np.ones(len(y), bool)


def weighted_precision(k):
    """Precision at the random sample's flowering rate: added flowering photos would otherwise inflate it."""
    prev, tpr, fpr = y[rnd].mean(), k[score & (y == 1)].mean(), k[rnd & (y == 0)].mean()
    return tpr * prev / (tpr * prev + fpr * (1 - prev)) if tpr * prev + fpr * (1 - prev) else 0.0


def cutoff(y, p):  # scale_label.py's rule, with precision at the random sample's rate
    for target in (0.985, 0.95):
        for t in np.arange(0.5, 0.96, 0.01):
            k = p >= t
            if k.sum() and weighted_precision(k) >= target and recall_score(y[score], k[score]) >= 0.6:
                return round(float(t), 2), target
    return None, None


t, target = cutoff(y, oof)
row.update({"auc": round(roc_auc_score(y[score], oof[score]), 3), "cutoff": t, "precision_target": target})
if t is None:
    print(row | {"verdict": "classifier not precise enough"}); sys.exit()
row.update({"precision": round(precision_score(y[score], oof[score] >= t), 3), "recall": round(recall_score(y[score], oof[score] >= t), 3)})
row.update({"random_prevalence": round(float(y[rnd].mean()), 3),
            "precision_at_random_rate": round(float(weighted_precision(oof >= t)), 3)})
lst = lst[lst.id.isin(sl.emb) | (lst.tagged == 1)].reset_index(drop=True)
has = lst.id.isin(sl.emb).to_numpy()
p = np.full(len(lst), np.nan)
for reg in sorted(lst.region.unique()):  # each region's photos labelled by a model that never saw its hand labels
    k = (hand.region != reg).to_numpy()
    kl = (lst.region == reg).to_numpy() & has
    if kl.any():
        p[kl] = fit(X[k], y[k]).predict_proba(np.stack([sl.emb[i] for i in lst.id[kl]]))[:, 1]
lst["p_flower"] = p.round(3)
lst["model_label"] = np.where(has, (p >= t).astype(int), -1)
lst["label"] = np.where(lst.tagged == 1, lst.flowering, lst.model_label)
tags = lst[(lst.tagged == 1) & has].drop_duplicates("id")
row["agree_with_tags"] = round(float((tags.model_label == tags.flowering).mean()), 3)
row["tag_precision"] = round(float(tags.flowering[tags.model_label == 1].mean()), 3)
lst.drop(columns=["photo"]).to_csv(os.path.join(sl.WORK, "labelled", f"{key}.csv"), index=False)
d = lst.drop_duplicates("id")
summary = os.path.join(sl.WORK, "classifier_summary.csv")
if "train" in sys.argv[4:] and os.path.exists(summary):  # so that scale_check.py and the 2026 labels find the cutoff
    old = pd.read_csv(summary)
    pd.concat([old[old.key != key], pd.DataFrame([row | {"verdict": "labelled"}])]).to_csv(summary, index=False)
print(row | {"flowering_tags": int(d.flowering.sum()), "flowering_labelled": int(d.label.sum()), "verdict": "labelled"})
