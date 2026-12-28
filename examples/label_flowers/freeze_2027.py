# Freeze the classifiers that will label 2027's photos (docs/SCORE_2027_PROTOCOL.md, rule 7): trained on people's tags from 2017-2025 only,
# at the cutoffs used in the test on spring 2026 (Morrow's honeysuckle: the cutoff of its fit).
#   freeze_2027.py          (labelling environment)  -> ../data/classifiers_2027.npz; refuses to replace it
#   freeze_2027.py check    -> compares the frozen classifiers with the labels given to 2026's photos
import os, sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from label_2026 import BASE, embeddings  # noqa: E402

OUT = os.path.join(HERE, "..", "data", "classifiers_2027.npz")
# key: (cutoff, folder with the embeddings, tag files, labelled 2026 photos to compare with)
SOURCES = {
    "autumn_olive": (0.63, "east2026", ["train/autumn_olive.csv"], "east2026/autumn_olive_labelled.csv"),
    "amur_honeysuckle": (0.50, "east2026", ["train/amur_honeysuckle.csv"], "east2026/amur_honeysuckle_labelled.csv"),
    "morrows_honeysuckle": (0.71, "scale", ["lists/morrows_honeysuckle.csv", "train/morrows_honeysuckle.csv"], None),
    "tatarian_honeysuckle": (0.83, "scale", ["lists/tatarian_honeysuckle.csv", "train/tatarian_honeysuckle.csv"], "east2026/tatarian_honeysuckle_labelled.csv"),
    "yellow_flag_iris": (0.50, "scale", ["lists/yellow_flag_iris.csv", "train/yellow_flag_iris.csv"], "east2026/yellow_flag_iris_labelled.csv"),
    "st_johns_wort": (0.68, "west", ["lists/st_johns_wort.csv"], "west2026/labelled.csv"),
}


def load(path=OUT):
    z = np.load(path)
    return {k: (z[f"{k}__weights"], float(z[f"{k}__intercept"]), float(z[f"{k}__cutoff"])) for k in SOURCES}


def probability(x, weights, intercept):
    return 1 / (1 + np.exp(-(np.asarray(x, np.float64) @ weights + intercept)))


def freeze():
    from sklearn.linear_model import LogisticRegression

    if os.path.exists(OUT):
        sys.exit("already frozen")
    arrays = {}
    for key, (cut, folder, files, _) in SOURCES.items():
        d = pd.concat([pd.read_csv(os.path.join(BASE, folder, f)) for f in files])
        d = d[d.tagged == 1].drop_duplicates("id")
        assert d.observed_on.max() < "2026"
        emb = embeddings(os.path.join(BASE, folder), d.id)
        d = d[d.id.isin(emb)]
        m = LogisticRegression(max_iter=3000, class_weight="balanced").fit(np.stack([emb[i] for i in d.id]), d.flowering)
        arrays |= {f"{key}__weights": m.coef_[0].astype(np.float64), f"{key}__intercept": m.intercept_[0], f"{key}__cutoff": cut}
        print(f"{key}: {len(d)} tagged photos, {int(d.flowering.sum())} in flower, cutoff {cut}", flush=True)
    np.savez_compressed(OUT, **arrays)


def check():
    for key, (w, b, cut) in load().items():
        path = SOURCES[key][3]
        if path is None:
            print(f"{key}: no labelled 2026 photos to compare with")
            continue
        d = pd.read_csv(os.path.join(BASE, path)).drop_duplicates("id")
        emb = embeddings(os.path.join(BASE, os.path.dirname(path)), d.id)
        d = d[d.id.isin(emb)]
        p = probability(np.stack([emb[i] for i in d.id]), w, b)
        same = ((p >= cut).astype(int) == d.model_label).mean()
        t = d.tagged == 1
        called = t & (p >= cut)
        print(f"{key}: {len(d)} photos of 2026, same label for {same:.2%}, largest difference in probability {np.abs(p - d.p).max():.4f}; "
              f"right on {d.flowering[called].mean():.1%} of {int(called.sum())} tagged photos called flowering")


if __name__ == "__main__":
    check() if sys.argv[1:] == ["check"] else freeze()
