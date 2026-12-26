"""The one spring 2026 test of western species (docs/WEST_TEXAS_PROTOCOL.md), for species whose fits are final.

Written before any of their fits were seen. Places are west_fit.py's sites with 10 or more flowering photos in 2026 (each photo goes to the nearest site
within 50 km and 200 m of elevation; early strays dropped by its rule). The forecast is made four weeks before each place's own usual date (the model's
median over 2001-2024). Weather and marks are spring_2026_test.py's, with 15 places instead of 10. A region passes on its own with 10 or more places.

Run, with WEST_SET=2 (or 3 or 4, and west3 or west4 below):  cd examples
  ../.venv/bin/python west_2026.py lists <key ...>        # 2026 photos; then label_flowers/scale_embed.py with LABEL_DIR=.../west2_2026
  <labelling environment> west_2026.py label <key ...>    # classifier trained on 2017-2025 tags, at the cutoff chosen on them
  ../.venv/bin/python west_2026.py test <key ...>         # looks up elevations, scores, writes output/west2/spring_2026_<key>.csv
"""

from __future__ import annotations

import sys

import numpy as np
import pandas as pd

import west_fit as wf
from west_data import BOX, LABELS, OUT, SPECIES, _get

OLD = LABELS.parent
NEW = OLD.with_name(OLD.name + "_2026")
AHEAD, MIN_PLACES, MIN_REGION, MIN_COVERAGE = 28, 15, 10, 0.70


def lists(key: str):
    sys.path.insert(0, "label_flowers")
    import scale_lists as sl

    sl.FIELDS_V2 += ",positional_accuracy" if "positional_accuracy" not in sl.FIELDS_V2 else ""
    sl.FIELDS = [*dict.fromkeys([*sl.FIELDS, "accuracy_m"])]
    (NEW / "lists").mkdir(parents=True, exist_ok=True)
    taxon = {k: t for k, _, _, t in SPECIES}[key]
    rows = []
    for o in sl.paged({"taxon_id": taxon, **BOX, "quality_grade": "research,needs_id", "photos": "true", "d1": "2026-01-01", "d2": "2026-10-15",
                       "photo_license": "cc0,cc-by,cc-by-nc,cc-by-sa,cc-by-nd,cc-by-nc-sa,cc-by-nc-nd"}):
        r = sl.row(o)
        if r and "inaturalist-open-data" in r["photo"]:
            rows.append(r | {"accuracy_m": o.get("positional_accuracy")})
    sl.save(rows, str(NEW / "lists" / f"{key}.csv"))
    print(f"{key}: {len(rows)} openly licensed photos in 2026, about {len(rows) * 46e3 / 1e9:.2f} GB", flush=True)


def label(key: str):
    sys.path.insert(0, "label_flowers")
    from label_2026 import embeddings
    from sklearn.linear_model import LogisticRegression

    cut = float(pd.read_csv(OLD / "classifier_summary.csv").set_index("key").cutoff[key])
    old = pd.read_csv(OLD / "lists" / f"{key}.csv").drop_duplicates("id")
    from west_label import BY_EYE

    if key in BY_EYE:  # trained on photos labelled by eye, as in west_label.py
        stage = old.id.map(pd.read_csv(f"data/{key}_hand_labels.csv").set_index("id").stage)
        old = old[stage.isin(["F", "N"])].assign(flowering=(stage == "F").astype(int))
    else:
        old = old.query("tagged == 1")
    new = pd.read_csv(NEW / "lists" / f"{key}.csv").drop_duplicates("id")
    assert old.observed_on.max() < "2026"
    a, b = embeddings(str(OLD), old.id), embeddings(str(NEW), new.id)
    old, new = old[old.id.isin(a)], new[new.id.isin(b)].copy()
    m = LogisticRegression(max_iter=3000, class_weight="balanced").fit(np.stack([a[i] for i in old.id]), old.flowering)
    new["p"] = m.predict_proba(np.stack([b[i] for i in new.id]))[:, 1]
    new["label"] = np.where(new.tagged == 1, new.flowering, (new.p >= cut).astype(int))
    t = new[new.tagged == 1]
    hit = ((t.p >= cut) & (t.flowering == 1)).sum()
    print(f"{key}: cutoff {cut}; {len(new)} photos, {int(new.label.sum())} in flower; on {len(t)} tags of 2026 precision "
          f"{hit / max((t.p >= cut).sum(), 1):.3f}, recall {hit / max(t.flowering.sum(), 1):.3f}")
    new.drop(columns=["photo"]).to_csv(NEW / f"{key}_labelled.csv", index=False)


def places(key: str) -> pd.DataFrame:
    """First-flowering dates in 2026 at the sites of the fit."""
    d = pd.read_csv(NEW / f"{key}_labelled.csv", parse_dates=["observed_on"]).query("label == 1")
    d = d[d.accuracy_m.isna() | (d.accuracy_m <= 2000)].reset_index(drop=True)
    path = OUT / "elevation.csv"
    known = pd.read_csv(path, dtype={"cell": str}).set_index("cell").elevation_m.to_dict()
    cell = [f"{a:.2f},{b:.2f}" for a, b in zip(d.lat, d.lng)]
    todo = sorted(set(cell) - set(known))
    for i in range(0, len(todo), 100):
        got = _get("https://api.opentopodata.org/v1/mapzen", {"locations": "|".join(todo[i:i + 100])}, 1.1)
        known |= {c: x["elevation"] for c, x in zip(todo[i:i + 100], got["results"])}
    pd.Series(known, name="elevation_m").rename_axis("cell").to_csv(path)
    d["elev"] = [known[c] for c in cell]
    s = pd.read_csv(OUT / "sites_labelled.csv")
    dist = np.stack([np.where(np.abs(d.elev - r.elev) <= wf.BAND_M, wf.km(d.lat, d.lng, r.lat, r.lon), np.inf) for r in s.itertuples()], axis=1)
    d["site"] = np.where(dist.min(1) <= wf.RADIUS_KM, dist.argmin(1), -1)
    d["key"], d["use"] = key, True
    wf.YEARS = (2026, 2026)
    return wf.onsets(d, wf.on_land(s), key).rename(columns={"site": "city", "n_obs": "n"})


def test(key: str):
    import spring_2026_test as st

    st.WEATHER["2026"] = ("2026-01-01", "2026-09-30")
    fit = pd.read_csv(OUT / "summary_labelled.csv").set_index("key").loc[key]
    fitted = pd.read_csv(OUT / f"{key}_labelled_onsets.csv", parse_dates=["onset"])
    from range_fit import forecast_skill
    sds = (0, 3, 4, 5, 6, 7, 8, 10)
    skill = forecast_skill(fitted, fit.start, sds=sds, base=float(fit.base_F))
    cover = {s: float(skill[f"in_{s}"].mean()) for s in sds}
    sd = min(cover, key=lambda s: abs(cover[s] - 0.8) + (0.01 if cover[s] < 0.8 else 0))  # as in species_fit.py
    now = places(key)
    every = pd.concat([now, fitted.rename(columns={"site": "city", "n_obs": "n"})], ignore_index=True)
    out = st.run(f"west_{key}", {"fit": pd.Series({"base_F": fit.base_F, "threshold": fit.threshold, "start": fit.start, "model_sd_days": sd}), "fitted": fitted,
                       "every": every, "name": fit.common_name, "dates": None, "ahead": AHEAD})
    out.to_csv(OUT / f"spring_2026_{key}.csv", index=False)
    print(f"  marks here: {MIN_PLACES} places")
    for name, g in [("all", out), *out.groupby("region")]:
        e, u = (np.sqrt((g[c] ** 2).mean()) for c in ("err0", "usual"))
        ok = len(g) >= (MIN_PLACES if name == "all" else MIN_REGION) and e < u and g.in0.mean() >= MIN_COVERAGE
        print(f"  {name}: {len(g)} places, forecast {e:.1f} d, usual {u:.1f} d, in range {g.in0.mean():.0%} -> {'pass' if ok else 'does not pass'}")


if __name__ == "__main__":
    for k in sys.argv[2:]:
        {"lists": lists, "label": label, "test": test}[sys.argv[1]](k)
    if sys.argv[1] == "lists":
        (NEW / "lists.done").touch()  # tells scale_embed.py that no more lists are coming
