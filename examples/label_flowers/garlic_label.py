# Garlic mustard (Alliaria petiolata) stages from photos: in flower without pods, green pods, or brown pods
# (seed ripe, the last date to pull plants before they drop seed). Training labels are a random sample
# assigned by eye, with people's own "fruits or seeds" tags as a check (see VALIDATION.md).
#
#   export LABEL_DIR=<repo>/examples/output/label_flowers/garlic
#   python garlic_label.py lists      # observation list, openly licensed photos only (metadata)
#   python scale_embed.py             # stream photos through the model (photos are not kept)
#   python garlic_label.py label      # classifier on ../data/garlic_hand_labels.csv -> labelled.csv
import os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
os.environ.setdefault("LABEL_DIR", os.path.join(HERE, "..", "output", "label_flowers", "garlic"))
import scale_lists as sl  # noqa: E402

WORK = os.environ["LABEL_DIR"]
TAXON = 56061
OPEN = "cc0,cc-by,cc-by-nc,cc-by-sa,cc-by-nd,cc-by-nc-sa,cc-by-nc-nd"
WINDOW = ("05-15", "08-31")   # pods start forming around mid-May in the south; flowering-only photos before add little


def lists():
    sl.FIELDS_V2 += ",positional_accuracy"
    sl.FIELDS = sl.FIELDS + ["accuracy_m"]
    os.makedirs(os.path.join(WORK, "lists"), exist_ok=True)
    path = os.path.join(WORK, "lists", "garlic.csv")
    rows = []
    for y in sl.YEARS:
        for o in sl.paged({"taxon_id": TAXON, **sl.EAST, "quality_grade": "research,needs_id", "photos": "true",
                           "photo_license": OPEN, "d1": f"{y}-{WINDOW[0]}", "d2": f"{y}-{WINDOW[1]}"}):
            r = sl.row(o)
            if r and "inaturalist-open-data" in r["photo"]:
                rows.append(r | {"accuracy_m": o.get("positional_accuracy")})
        print(y, len(rows), flush=True)
    sl.save(rows, path)
    print(f"garlic mustard: {len(rows)} with an open photo", flush=True)


STAGES = ("F", "G", "B", "R")   # flowers without pods, green pods, brown pods, rosette only (X = unusable)


def region(lat, lng):
    if lng < -90:
        return "West of the Mississippi" if lat < 41 else "Upper Midwest"
    if lng < -82:
        return "Ohio Valley" if lat < 40 else "Great Lakes"
    if lat < 39:
        return "Southeast"
    return "Mid-Atlantic" if lat < 41.5 else "Northeast"


def label():
    import glob

    import numpy as np
    import pandas as pd
    from sklearn.linear_model import LogisticRegression

    emb = {}
    for f in sorted(glob.glob(os.path.join(WORK, "emb", "shard_*.npz"))):
        z = np.load(f)
        emb.update(zip(z["ids"].tolist(), z["emb"]))
    unit = lambda ids: (lambda x: x / np.linalg.norm(x, axis=1, keepdims=True))(np.stack([emb[i] for i in ids]))  # noqa: E731
    hand = pd.read_csv(os.path.join(HERE, "..", "data", "garlic_hand_labels.csv"))
    obs = pd.read_csv(os.path.join(WORK, "lists", "garlic.csv"), dtype={"values": str})
    hand = hand[(hand.stage != "X") & hand.id.isin(emb)].merge(obs[["id", "lat", "lng", "values"]], on="id")
    hand["region"] = [region(a, b) for a, b in zip(hand.lat, hand.lng)]
    x, y = unit(hand.id), hand.stage.to_numpy()
    fit = lambda a, b: LogisticRegression(C=2.0, max_iter=3000, class_weight="balanced").fit(a, b)  # noqa: E731
    pred = np.empty(len(y), object)
    for r in hand.region.unique():  # each region scored by a model trained on the others
        m = (hand.region == r).to_numpy()
        pred[m] = fit(x[~m], y[~m]).predict(x[m])
    print(f"{len(y)} hand labels; cross-fitted by region: accuracy {(pred == y).mean():.3f}")
    for s in STAGES:
        print(f"  {s}: n {(y == s).sum()}, precision {(y[pred == s] == s).mean():.2f}, recall {(pred[y == s] == s).mean():.2f}")
    obs = obs[obs.id.isin(emb)].copy()
    model = fit(x, y)
    obs["stage"] = model.predict(unit(obs.id))
    given = dict(zip(hand.id, hand.stage))
    obs["hand"] = obs.id.isin(given)
    obs["stage"] = [given.get(i, s) for i, s in zip(obs.id, obs.stage)]
    # people's own tags as an outside check: 14 = fruits or seeds, 13 = flowering
    tags = obs["values"].fillna("").astype(str)
    fr = tags.map(lambda v: "14" in v.split("|")) & ~obs.hand
    print("photos people tagged 'fruits or seeds':", fr.sum(), "called", obs.stage[fr].value_counts().to_dict())
    obs.to_csv(os.path.join(WORK, "labelled.csv"), index=False)
    print(len(obs), "labelled", obs.stage.value_counts().to_dict())


if __name__ == "__main__":
    {"lists": lists, "label": label}[sys.argv[1]]()
