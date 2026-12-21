# Cheatgrass (Bromus tectorum) stages from photos: green, purple (seed ripening) or straw (dry, fire fuel).
# People almost never tag these stages, so the training labels are assigned by eye from contact sheets of
# a random sample (see VALIDATION.md); the classifier and its cross-fitting follow west_label.py.
#
#   export LABEL_DIR=<repo>/examples/output/label_flowers/cheatgrass
#   python cheatgrass_label.py lists      # observation list, openly licensed photos only (metadata)
#   python scale_embed.py                 # stream photos through the model (photos are not kept)
#   python cheatgrass_label.py label      # classifier on ../data/cheatgrass_hand_labels.csv -> labelled.csv
#   then, with phenocast's environment:  cd examples && python cheatgrass_dates.py
import os, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
os.environ.setdefault("LABEL_DIR", os.path.join(HERE, "..", "output", "label_flowers", "cheatgrass"))
import scale_lists as sl  # noqa: E402
from west_data import BOX  # noqa: E402

WORK = os.environ["LABEL_DIR"]
TAXON = 58369
OPEN = "cc0,cc-by,cc-by-nc,cc-by-sa,cc-by-nd,cc-by-nc-sa,cc-by-nc-nd"
MONTHS = "3,4,5,6,7,8"


def lists():
    sl.FIELDS_V2 += ",positional_accuracy"
    sl.FIELDS = sl.FIELDS + ["accuracy_m"]
    os.makedirs(os.path.join(WORK, "lists"), exist_ok=True)
    path = os.path.join(WORK, "lists", "cheatgrass.csv")
    rows = []
    for o in sl.paged({"taxon_id": TAXON, **BOX, "quality_grade": "research,needs_id", "photos": "true",
                       "photo_license": OPEN, "month": MONTHS, "d1": "2017-01-01", "d2": "2025-12-31"}):
        r = sl.row(o)
        if r and "inaturalist-open-data" in r["photo"]:
            rows.append(r | {"accuracy_m": o.get("positional_accuracy")})
    sl.save(rows, path)
    print(f"cheatgrass: {len(rows)} with an open photo", flush=True)


def label():
    import glob

    import numpy as np
    import pandas as pd
    from sklearn.linear_model import LogisticRegression

    from west_fit import region

    emb = {}
    for f in sorted(glob.glob(os.path.join(WORK, "emb", "shard_*.npz"))):
        z = np.load(f)
        emb.update(zip(z["ids"].tolist(), z["emb"]))
    unit = lambda ids: (lambda x: x / np.linalg.norm(x, axis=1, keepdims=True))(np.stack([emb[i] for i in ids]))  # noqa: E731
    hand = pd.read_csv(os.path.join(HERE, "..", "data", "cheatgrass_hand_labels.csv"))
    obs = pd.read_csv(os.path.join(WORK, "lists", "cheatgrass.csv"))
    hand = hand[(hand.stage != "X") & hand.id.isin(emb)].merge(obs[["id", "lat", "lng"]], on="id")
    hand["region"] = [region(a, b) for a, b in zip(hand.lat, hand.lng)]
    x, y = unit(hand.id), hand.stage.to_numpy()
    fit = lambda a, b: LogisticRegression(C=2.0, max_iter=3000, class_weight="balanced").fit(a, b)  # noqa: E731
    pred = np.empty(len(y), object)
    for r in hand.region.unique():  # each region scored by a model trained on the others
        m = (hand.region == r).to_numpy()
        pred[m] = fit(x[~m], y[~m]).predict(x[m])
    print(f"{len(y)} hand labels; cross-fitted by region: accuracy {(pred == y).mean():.3f}")
    for s in ("G", "P", "S"):
        print(f"  {s}: precision {(y[pred == s] == s).mean():.2f}, recall {(pred[y == s] == s).mean():.2f}")
    obs = obs[obs.id.isin(emb)].copy()
    model = fit(x, y)
    obs["stage"] = model.predict(unit(obs.id))
    given = dict(zip(hand.id, hand.stage))
    obs["hand"] = obs.id.isin(given)
    obs["stage"] = [given.get(i, s) for i, s in zip(obs.id, obs.stage)]
    obs.to_csv(os.path.join(WORK, "labelled.csv"), index=False)
    print(len(obs), "labelled", obs.stage.value_counts().to_dict())


if __name__ == "__main__":
    {"lists": lists, "label": label}[sys.argv[1]]()
