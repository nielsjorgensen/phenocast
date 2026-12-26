# Photo lists and spring 2026 labels for the southern species (south_fit.py). Set SITES=south and LABEL_DIR=<folder>; SITES=texas adds the Texas and Oklahoma cities.
#   south_label.py lists <key ...>   (phenocast's environment) every photo within 50 km of a site: lists/<key>.csv for 2017-2025 and, kept
#                                    apart so that no classifier or cutoff sees it, lists/<key>_2026.csv
#   south_label.py past <key ...>    the same for 2017-2025 only, so that 2026 stays unlisted until the fits are final
#   south_label.py new <key ...>     then 2026 only
#   south_label.py 2026 <key ...>    (labelling environment, after scale_embed.py and scale_label.py) labels 2026 with a classifier
#                                    trained on 2017-2025 tags, at the cutoff chosen on them; people's tags are kept where they exist
# Chinese privet, fitted on tags, takes its cutoff from screen.py.
import os, sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, HERE)
import species_fit as spf  # noqa: E402
from scale_lists import SPEC, WORK, paged, row, save  # noqa: E402

NETWORK = os.environ.get("SITES", "south")
BY_EYE = ("chinese_tallow", "everlasting_pea", "common_morning_glory", "water_forgetmenot", "brown_knapweed")  # labelled by eye (hand_sample.py, hand_label.py): trained on those labels


def listing(key, first="2017-01-01", last="2026-12-10"):
    end, old, new = SPEC[key][5], [], []
    for o in paged({"taxon_id": SPEC[key][3], "quality_grade": "research,needs_id", "photos": "true", "d1": first, "d2": last,
                    "month": ",".join(map(str, range(1, int(end[:2]) + 1))), "swlat": 24, "swlng": -107 if NETWORK == "texas" else -97.5, "nelat": 47.5, "nelng": -66}):
        r = row(o)
        if r and r["observed_on"][5:] <= end:
            for site, (lat, lon, region) in spf.sites(NETWORK).items():
                if spf._km(r["lat"], r["lng"], lat, lon) <= 50:
                    (new if r["observed_on"] >= "2026" else old).append({**r, "site": site, "region": region})
    if first < "2026":
        save(old, os.path.join(WORK, "lists", f"{key}.csv"))
    if last >= "2026":
        save(new, os.path.join(WORK, "lists", f"{key}_2026.csv"))
    n = len({r["id"] for r in old + new if "inaturalist-open-data" in r["photo"]})
    print(f"{key}: {len({r['id'] for r in old})} photos to 2025, {len({r['id'] for r in new})} in 2026; {n} openly licensed, about {n * 46e3 / 1e9:.2f} GB", flush=True)


def label(key):
    from label_2026 import embeddings
    from sklearn.linear_model import LogisticRegression

    fitted = pd.read_csv(os.path.join(WORK, "classifier_summary.csv")).set_index("key") if key != "chinese_privet" else None
    cut = float((pd.read_csv(os.path.join(WORK, "screen_first4.csv")).set_index("key") if fitted is None else fitted).cutoff[key])
    parts = [f for f in (os.path.join(WORK, s, f"{key}.csv") for s in ("lists", "train")) if os.path.exists(f)]
    old, new = pd.concat([pd.read_csv(f) for f in parts]), pd.read_csv(os.path.join(WORK, "lists", f"{key}_2026.csv")).drop_duplicates("id")
    old = old[old.tagged == 1].drop_duplicates("id")
    if key in BY_EYE:
        old = pd.read_csv(os.path.join(HERE, "..", "data", f"{key}_hand_labels.csv"))
        old = old[old.stage != "X"].assign(flowering=lambda d: (d.stage == "F").astype(int))
    assert old.observed_on.max() < "2026"
    emb = embeddings(WORK, [*old.id, *new.id])
    old = old[old.id.isin(emb)]
    m = LogisticRegression(max_iter=3000, class_weight="balanced").fit(np.stack([emb[i] for i in old.id]), old.flowering)
    has = new.id.isin(emb).to_numpy()
    new["p"] = np.nan
    if has.any():
        new.loc[has, "p"] = m.predict_proba(np.stack([emb[i] for i in new.id[has]]))[:, 1]
    new["label"] = np.where(new.tagged == 1, new.flowering, (new.p >= cut).astype(int))
    t = new[(new.tagged == 1) & has]
    hit = ((t.p >= cut) & (t.flowering == 1)).sum()
    print(f"{key}: cutoff {cut}; {has.sum()} of {len(new)} embedded, {int(new.label.sum())} in flower; on {len(t)} tags of 2026 "
          f"({int(t.flowering.sum())} flowering) precision {hit / max((t.p >= cut).sum(), 1):.3f}, recall {hit / max(t.flowering.sum(), 1):.3f}")
    new.drop(columns=["photo"]).to_csv(os.path.join(WORK, f"{key}_2026_labelled.csv"), index=False)


if __name__ == "__main__":
    for k in sys.argv[2:]:
        {"lists": listing, "past": lambda k: listing(k, last="2025-12-31"), "new": lambda k: listing(k, first="2026-01-01"), "2026": label}[sys.argv[1]](k)
