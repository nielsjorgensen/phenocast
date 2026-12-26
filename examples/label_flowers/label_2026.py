# Label a species' 2026 photos with a classifier that has seen only its 2017-2025 tags, at the cutoff chosen
# for 2017-2025 (classifier_summary.csv), then check first-flowering dates on 2026 alone.
#   label_2026.py label <key>   (labelling environment)  -> <key>_2026_labelled.csv
#   label_2026.py check <key>   (phenocast's environment)
# Species in HAND were labelled by eye (hand_label.py): the classifier is trained on those labels instead.
# Onset check, set before the photos were fetched: scale_check.py's limits (RMSE at most 1.5x the subsampling
# baseline, mean error within 3 days, >= 5 cities) at cities with >= 10 tagged flowering photos; if there are
# fewer than 5 such cities, at cities with >= 5 (the baseline is subsampled to the same sizes).
import glob, math, os, sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
BASE = os.path.join(HERE, "..", "output", "label_flowers")
WORK = os.environ.get("LABEL_DIR", os.path.join(BASE, "batch4"))
SCALE = os.path.join(BASE, "scale")
HAND = {"plumeless_thistle": ("batch4", 0.5), "leafy_spurge_virgata": ("batch5", 0.5)}  # embeddings' folder, 2017-2025 cutoff


def embeddings(folder, ids):
    out, ids = {}, set(ids)
    for f in sorted(glob.glob(os.path.join(folder, "emb", "shard_*.npz"))):
        z = np.load(f)
        out.update((i, e.astype(np.float32)) for i, e in zip(z["ids"].tolist(), z["emb"]) if i in ids)
    return out


def label(key):
    from sklearn.linear_model import LogisticRegression

    if key in HAND:
        old = pd.read_csv(os.path.join(HERE, "..", "data", f"{key}_hand_labels.csv"))
        old = old[old.stage != "X"].assign(flowering=lambda d: (d.stage == "F").astype(int))
        emb = embeddings(os.path.join(BASE, HAND[key][0]), old.id)
    else:
        old = pd.concat([pd.read_csv(os.path.join(SCALE, s, f"{key}.csv")) for s in ("lists", "train")])
        old = old[old.tagged == 1].drop_duplicates("id")
        emb = embeddings(SCALE, old.id)
    old = old[old.id.isin(emb)]
    m = LogisticRegression(max_iter=3000, class_weight="balanced").fit(np.stack([emb[i] for i in old.id]), old.flowering)
    cut = HAND[key][1] if key in HAND else float(pd.read_csv(os.path.join(SCALE, "classifier_summary.csv")).set_index("key").cutoff[key])
    new = pd.read_csv(os.path.join(WORK, "lists", f"{key}_2026.csv")).drop_duplicates("id")
    emb = embeddings(WORK, new.id)
    has = new.id.isin(emb).to_numpy()
    p = np.full(len(new), np.nan)
    p[has] = m.predict_proba(np.stack([emb[i] for i in new.id[has]]))[:, 1]
    new["p_flower"], new["model_label"] = p.round(3), np.where(has, (p >= cut).astype(int), -1)
    new["label"] = np.where(new.tagged == 1, new.flowering, new.model_label)
    new.drop(columns=["photo"]).to_csv(os.path.join(WORK, f"{key}_2026_labelled.csv"), index=False)
    t = new[(new.tagged == 1) & has]
    hit = (t.model_label == 1) & (t.flowering == 1)
    print(f"{key}: trained on {len(old)} labels, cutoff {cut}; {len(new)} listed, {has.sum()} embedded, {int((new.label == 1).sum())} in flower; "
          f"on 2026's {len(t)} tags precision {hit.sum() / max((t.model_label == 1).sum(), 1):.3f}, recall {hit.sum() / max(t.flowering.sum(), 1):.3f}")


def near(d, lat, lon, km=50):
    r = np.radians
    a = np.sin(r(d.lat - lat) / 2) ** 2 + math.cos(r(lat)) * np.cos(r(d.lat)) * np.sin(r(d.lng - lon) / 2) ** 2
    return d[2 * 6371 * np.arcsin(np.sqrt(a)) <= km]


def check(key):
    import species_fit as spf
    from phenocast.validate import observed_onsets

    wend = {s[0]: s[5] for s in spf.SPECIES + spf.BATCH2 + spf.BATCH4 + spf.BATCH5 + spf.BATCH6 + spf.BATCH7 + spf.BATCH8}[key]
    d = pd.read_csv(os.path.join(WORK, f"{key}_2026_labelled.csv"), parse_dates=["observed_on"])

    def onset(days, least):
        o = observed_onsets(days.value_counts().sort_index(), q=0.05, window_end=wend, min_obs=least)
        return o.loc[2026, "onset"] if 2026 in o.index else None

    rng = np.random.default_rng(0)
    for least in (10, 5):
        rows, sq = [], []
        for city, (lat, lon, _) in spf.sites("dense").items():
            g = near(d, lat, lon)
            tags, model = g[g.flowering == 1].observed_on, g[g.model_label == 1].observed_on
            if len(tags) < least or len(model) < least:
                continue
            a, b = onset(tags, least), onset(model, least)
            if a is None or b is None:
                continue
            rows.append({"city": city, "tags": len(tags), "model": len(model), "tag_onset": a, "model_onset": b, "diff": (b - a).days})
            for _ in range(100):
                o = onset(model.sample(min(len(model), len(tags)), random_state=rng), 1)
                sq.append((o - b).days ** 2 if o is not None else np.nan)
        if len(rows) >= 5:
            break
    r = pd.DataFrame(rows)
    print(r.to_string(index=False))
    if len(r) < 5:
        print("fewer than 5 cities to check: FAIL"); return
    rmse, base = float(np.sqrt((r["diff"] ** 2).mean())), float(np.sqrt(np.nanmean(sq)))
    ok = rmse <= 1.5 * base and abs(r["diff"].mean()) <= 3
    print(f"cities with >= {least} tags: {len(r)}; mean error {r['diff'].mean():+.1f} d, RMSE {rmse:.1f} d, baseline {base:.1f} d -> {'pass' if ok else 'FAIL'}")


if __name__ == "__main__":
    {"label": label, "check": check}[sys.argv[1]](sys.argv[2])
