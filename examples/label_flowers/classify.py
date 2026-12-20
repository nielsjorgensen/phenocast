# Linear probe "in flower?" on CLIP embeddings: train on tagged photos outside WI/Chicago,
# score on the tagged photos inside, then label the untagged ones.
import csv, sys

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import precision_score, recall_score, roc_auc_score
from sklearn.model_selection import GroupKFold, cross_val_predict

import os
WORK = os.environ.get("LABEL_DIR", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "output", "label_flowers"))
os.makedirs(WORK, exist_ok=True)
os.chdir(WORK)

def load(csvp, npz):
    rows = {int(r["id"]): r for r in csv.DictReader(open(csvp))}
    z = np.load(npz)
    return rows, dict(zip(z["ids"].tolist(), z["emb"])), z["text"], list(z["prompts"])

tr_rows, tr_emb, text, prompts = load("train.csv", "train_emb.npz")
tg_rows, tg_emb, _, _ = load("target.csv", "target_emb.npz")
Xtr = np.array([tr_emb[i] for i in tr_rows if i in tr_emb]); ytr = np.array([int(tr_rows[i]["flowering"]) for i in tr_rows if i in tr_emb])
tagged = [i for i, r in tg_rows.items() if r["tagged"] == "1" and i in tg_emb]
Xte = np.array([tg_emb[i] for i in tagged]); yte = np.array([int(tg_rows[i]["flowering"]) for i in tagged])

def report(name, p, y, thr):
    yhat = p >= thr
    print(f"{name:<28} AUC {roc_auc_score(y, p):.3f}  acc {np.mean(yhat == y):.3f}  "
          f"precision {precision_score(y, yhat):.3f}  recall {recall_score(y, yhat):.3f}  (n={len(y)}, {y.sum()} flowering)")

# zero-shot baseline: flower prompts minus the rest
zs = lambda X: (X @ text[:2].T).max(1) - (X @ text[2:].T).max(1)
report("zero-shot (train)", zs(Xtr), ytr, 0.0)
report("zero-shot (WI/Chicago)", zs(Xte), yte, 0.0)

clf = LogisticRegression( max_iter=2000, class_weight="balanced")
# cross-validate by 2-degree latitude band, so every fold is scored on a region it did not see
gtr = np.array([int(float(tr_rows[i]["lat"]) // 2) for i in tr_rows if i in tr_emb])
pcv = cross_val_predict(clf, Xtr, ytr, cv=GroupKFold(5), groups=gtr, method="predict_proba")[:, 1]
# threshold: lowest one that keeps cross-validated precision >= 0.985 (false "flowering" calls,
# mostly flower buds and fresh spring leaves, drag onsets early)
thr = min(t for t in np.arange(0.5, 0.96, 0.01) if precision_score(ytr, pcv >= t) >= 0.985)
print(f"threshold {thr:.2f}")
report("probe (region CV, train)", pcv, ytr, thr)
clf.fit(Xtr, ytr)
pte = clf.predict_proba(Xte)[:, 1]
report("probe (WI/Chicago, held out)", pte, yte, thr)
report("probe @0.5 (WI/Chicago)", pte, yte, 0.5)

# errors by month on the held-out set
mon = np.array([int(tg_rows[i]["observed_on"][5:7]) for i in tagged])
for m in range(1, 8):
    k = mon == m
    if k.any():
        fp = int(((pte >= thr) & (yte == 0) & k).sum()); fn = int(((pte < thr) & (yte == 1) & k).sum())
        print(f"  month {m}: n={k.sum():4d}  flowering={yte[k].sum():3d}  false+ {fp}  false- {fn}")

# label everything in the target set (people's tags win where present)
out = []
for i, r in tg_rows.items():
    if i not in tg_emb:
        continue
    p = float(clf.predict_proba(tg_emb[i][None])[0, 1])
    lab = int(r["flowering"]) if r["tagged"] == "1" else int(p >= thr)
    out.append({**r, "p_flower": round(p, 3), "label": lab, "model_label": int(p >= thr), "source": "person" if r["tagged"] == "1" else "model"})
with open("labelled.csv", "w", newline="") as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader(); w.writerows(out)
print("labelled", len(out), "flowering", sum(o["label"] for o in out), "of which model", sum(o["label"] for o in out if o["source"] == "model"))
np.save("probe_threshold.npy", thr)
