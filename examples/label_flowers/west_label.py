# Label untagged western photos as in flower or not, for west_fit.py. Same model, download limits and
# precision rules as the eastern run (scale_*.py); the differences are that every observation in the
# western box is listed, not only those near cities, and classifiers are cross-fitted by the climate
# regions of west_fit.py.
#
#   export LABEL_DIR=<repo>/examples/output/label_flowers/west
#   python west_label.py lists     # observation lists (openly licensed photos only), resumable
#   python scale_embed.py          # stream the photos through the model (can run at the same time)
#   python west_label.py label     # classifiers -> labelled/<key>.csv, classifier_summary.csv
# WEST_SET=2 runs the ten species of docs/WEST_TEXAS_PROTOCOL.md, in label_flowers/west2; WEST_SET=3 the ten of docs/WEST_PROTOCOL_2.md, in west3; WEST_SET=4 the seven of docs/WEST_SOUTH_PROTOCOL_3.md, in west4; WEST_SET=5 the three of docs/EAST_WEST_PROTOCOL_4.md, in west5.
import os, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
os.environ.setdefault("LABEL_DIR", os.path.join(HERE, "..", "output", "label_flowers", "west" + os.environ.get("WEST_SET", "1").replace("1", "")))
import scale_lists as sl  # noqa: E402
from west_data import BOX, SET, SPECIES  # noqa: E402

WORK = os.environ["LABEL_DIR"]
KEYS = ["canada_thistle", "st_johns_wort", "dalmatian_toadflax", "yellow_star_thistle", "spotted_knapweed", "scotch_broom"]
if SET != "1":  # docs/WEST_TEXAS_PROTOCOL.md, docs/WEST_PROTOCOL_2.md, docs/WEST_SOUTH_PROTOCOL_3.md
    KEYS = [k for k, *_ in SPECIES]
# too few "not in flower" tags to train on: labels by eye (hand_sample.py) are added, precision is taken at the random photos' flowering rate (hand_label.py)
BY_EYE = {"2": {"purple_loosestrife", "butter_and_eggs", "orange_hawkweed"}, "3": {"hoary_alyssum", "dyers_woad", "russian_knapweed", "whitetop"}}.get(SET, set())
TAXON = {k: t for k, _, _, t in SPECIES}
OPEN = "cc0,cc-by,cc-by-nc,cc-by-sa,cc-by-nd,cc-by-nc-sa,cc-by-nc-nd"


def lists():
    sl.FIELDS_V2 += ",positional_accuracy"
    sl.FIELDS = sl.FIELDS + ["accuracy_m"]
    os.makedirs(os.path.join(WORK, "lists"), exist_ok=True)
    os.makedirs(os.path.join(WORK, "train"), exist_ok=True)
    for key in KEYS:
        path = os.path.join(WORK, "lists", f"{key}.csv")
        if os.path.exists(path):
            continue
        t, rows, seen = time.time(), [], 0
        for o in sl.paged({"taxon_id": TAXON[key], **BOX, "quality_grade": "research,needs_id", "photos": "true",
                           "photo_license": OPEN, "d1": "2017-01-01", "d2": "2025-12-31"}):
            seen += 1
            r = sl.row(o)
            if r and "inaturalist-open-data" in r["photo"]:
                rows.append(r | {"accuracy_m": o.get("positional_accuracy")})
            if seen % 2000 == 0:
                print(f"  {key}: {seen} listed", flush=True)
        sl.save(rows, path)
        print(f"{key}: {len(rows)} with an open photo, {sum(r['tagged'] for r in rows)} tagged "
              f"({sum(r['flowering'] for r in rows)} in flower), {time.time() - t:.0f} s", flush=True)
    open(os.path.join(WORK, "lists.done"), "w").close()


def label():
    import glob

    import numpy as np
    import pandas as pd
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import precision_score, recall_score, roc_auc_score

    from west_fit import region

    emb = {}
    for f in sorted(glob.glob(os.path.join(WORK, "emb", "shard_*.npz"))):
        z = np.load(f)
        emb.update(zip(z["ids"].tolist(), z["emb"].astype(np.float32)))
    print("embeddings", len(emb))
    fit = lambda X, y: LogisticRegression(max_iter=3000, class_weight="balanced").fit(X, y)  # noqa: E731
    os.makedirs(os.path.join(WORK, "labelled"), exist_ok=True)
    out = []
    for key in KEYS:
        d = pd.read_csv(os.path.join(WORK, "lists", f"{key}.csv")).drop_duplicates("id")
        d = d[d.id.isin(emb)].reset_index(drop=True)
        d["region"] = [region(a, b) for a, b in zip(d.lat, d.lng)]
        X = np.stack([emb[i] for i in d.id])
        tag, y = (d.tagged == 1).to_numpy(), d.flowering.to_numpy().copy()
        rnd, scored = None, slice(None)
        if key in BY_EYE:
            hand = pd.read_csv(os.path.join(HERE, "..", "data", f"{key}_hand_labels.csv")).set_index("id")
            stage = d.id.map(hand.stage)
            tag, y = stage.isin(["F", "N"]).to_numpy(), (stage == "F").to_numpy().astype(int)
            batch = d.id.map(hand.batch).to_numpy()[tag]
            rnd, scored = batch == "random", batch != "chosen"  # photos picked by a model's score train it but do not score it
        row = {"key": key, "photos": len(d), "tagged": int(tag.sum()), "tagged_flowering": int(y[tag].sum())}
        if y[tag].sum() < 40 or (1 - y[tag]).sum() < 40:
            out.append(row | {"verdict": "too few tagged photos to train"}); print(out[-1]); continue
        p, fallback = np.full(len(d), np.nan), []
        for reg in sorted(d.region.unique()):
            here = (d.region == reg).to_numpy()
            train = tag & ~here
            if y[train].sum() < 30 or (1 - y[train]).sum() < 30:  # one-region species: hold out by 1-degree cell instead
                fallback.append(reg)
                cell = (d.lat.round() * 1000 + d.lng.round()).to_numpy()
                cells = np.unique(cell[here])
                fold = {c: i % 5 for i, c in enumerate(cells)}
                f_ = np.array([fold.get(c, -1) for c in cell])
                for k in range(5):
                    test, tr = here & (f_ == k), tag & (f_ != k)
                    if test.any():
                        p[test] = fit(X[tr], y[tr]).predict_proba(X[test])[:, 1]
            else:
                p[here] = fit(X[train], y[train]).predict_proba(X[here])[:, 1]

        def precise(k):
            if rnd is None:
                return precision_score(y[tag], k)
            prev, tpr, fpr = y[tag][rnd].mean(), k[scored & (y[tag] == 1)].mean(), k[scored & (y[tag] == 0)].mean()
            return tpr * prev / (tpr * prev + fpr * (1 - prev))

        t = target = None
        for goal in (0.985, 0.95):  # the eastern rule: lowest cutoff reaching the precision with recall >= 0.6
            for c in np.arange(0.5, 0.96, 0.01):
                k = p[tag] >= c
                if t is None and k.sum() and precise(k) >= goal and recall_score(y[tag][scored], k[scored]) >= 0.6:
                    t, target = round(float(c), 2), goal
        row |= {"auc": round(roc_auc_score(y[tag][scored], p[tag][scored]), 3), "cutoff": t, "precision_target": target, "held_out_by_cell": ",".join(fallback)}
        if t is None:
            out.append(row | {"verdict": "classifier not precise enough"}); print(out[-1]); continue
        d["p_flower"], d["model_label"] = p.round(3), (p >= t).astype(int)
        d["label"] = np.where(d.tagged == 1, d.flowering, d.model_label)
        d.drop(columns=["photo", "site"]).to_csv(os.path.join(WORK, "labelled", f"{key}.csv"), index=False)
        out.append(row | {"precision": round(precise(p[tag] >= t), 3), "recall": round(recall_score(y[tag][scored], p[tag][scored] >= t), 3),
                          "flowering_labelled": int(d.label.sum()), "verdict": "labelled"})
        print(out[-1], flush=True)
    pd.DataFrame(out).to_csv(os.path.join(WORK, "classifier_summary.csv"), index=False)


if __name__ == "__main__":
    {"lists": lists, "label": label}[sys.argv[1]]()
