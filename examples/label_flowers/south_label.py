# Chinese privet's 2026 photos: list those near the southern network's sites, and label them with a classifier that has
# seen only 2017-2025 tags, at the cutoff screen.py chose on those years. People's tags are kept where they exist.
#   LABEL_DIR=<folder> south_label.py list     (phenocast's environment)
#   LABEL_DIR=<folder> south_label.py label    (labelling environment, after scale_embed.py and screen.py)
import os, sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, HERE)
from scale_lists import SPEC, WORK, paged, row, save  # noqa: E402

KEY, TAGS = "chinese_privet", "LISI"
NEW = os.path.join(WORK, "lists", f"{KEY}_2026.csv")


def listing():
    from south_fit import km, network

    sites, out = list(network().values()), []
    for o in paged({"taxon_id": SPEC[KEY][3], "quality_grade": "research,needs_id", "photos": "true", "d1": "2026-01-01", "d2": f"2026-{SPEC[KEY][5]}",
                    "swlat": 24, "swlng": -97, "nelat": 47, "nelng": -66}):
        r = row(o)
        if r and min(km(r["lat"], r["lng"], a, b) for a, b, _ in sites) <= 50:
            out.append(r)
    os.makedirs(os.path.dirname(NEW), exist_ok=True)
    save(out, NEW)
    print(len(out), "photos near sites;", sum("inaturalist-open-data" in r["photo"] for r in out), "openly licensed;", sum(r["tagged"] for r in out), "tagged")


def label():
    from label_2026 import embeddings
    from sklearn.linear_model import LogisticRegression

    old, new = pd.read_csv(os.path.join(WORK, "train", f"{KEY}.csv")), pd.read_csv(NEW).drop_duplicates("id")
    emb = embeddings(WORK, [*old.id, *new.id])
    old = old[old.id.isin(emb)]
    m = LogisticRegression(max_iter=3000, class_weight="balanced").fit(np.stack([emb[i] for i in old.id]), old.flowering)
    cut = float(pd.read_csv(os.path.join(WORK, "screen.csv")).set_index("key").cutoff[KEY])
    has = new.id.isin(emb).to_numpy()
    new["p"] = np.nan
    new.loc[has, "p"] = m.predict_proba(np.stack([emb[i] for i in new.id[has]]))[:, 1]
    new["label"] = np.where(new.tagged == 1, new.flowering, (new.p >= cut).astype(int))
    t = new[(new.tagged == 1) & has]
    hit = ((t.p >= cut) & (t.flowering == 1)).sum()
    print(f"cutoff {cut}; {has.sum()} of {len(new)} embedded, {int(new.label.sum())} in flower; on {len(t)} tags of 2026 "
          f"({int(t.flowering.sum())} flowering) precision {hit / max((t.p >= cut).sum(), 1):.3f}, recall {hit / max(t.flowering.sum(), 1):.3f}")
    new[new.label == 1][["id", "observed_on", "lat", "lng"]].to_csv(os.path.join(HERE, "..", "output", "south_fit", "tags", f"{TAGS}_2026_labelled.csv"), index=False)


if __name__ == "__main__":
    {"list": listing, "label": label}[sys.argv[1]]()
