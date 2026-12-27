# Direct onset check for species with fewer than 5 site-years that people tagged densely enough (scale_check.py can
# then only pool them with other species, and the pooled verdict depends on which species share the batch).
# Site-years are drawn at random, every one of their processed photos is labelled by eye from shuffled sheets that
# show no date, place or classifier score, and the first-flowering dates are compared with the classifier's.
# Marks fixed on 2026-12-23 before any of these photos were viewed: at least 6 site-years where both give a date,
# |mean error| <= 3 days, RMSE <= 5 days.
#   usage: eye_check.py sample <key> <folder> [site-years, default 8]     then label sample.csv's numbers in
#          examples/data/eye_check/<key>.csv (id, stage: F = open flower, N = none, X = can't tell, left out)
#          eye_check.py sample <key> <new folder> <n> <first folder>     draws more, if too few could be scored
#          eye_check.py score <key> <folder> [more folders]
# Each site-year is scored on its own season, so the stray rule, which compares seasons, never acts here: a stray that the
# fit drops still counts as an error (moneywort, 2026-12-24, in VALIDATION.md).
# With WEST_SET=2 to 5 the site-years are those of west_fit.py (same sites, season end and stray rule), and SEED, marks and sheets are unchanged.
# "sample" needs Pillow (the labelling environment). LABEL_DIR names the folder with this species' labelled/ and lists/, as for the other scripts here.
import os, sys, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import species_fit as spf  # noqa: E402
from phenocast.validate import observed_onsets  # noqa: E402

from scale_lists import SPEC  # noqa: E402
SEED, PER_SHEET, CELL = 20261223, 20, 300


WEST = os.environ.get("WEST_SET") in ("2", "3", "4", "5")


def west_photos(key, lookup=None):
    """Processed photos at the sites of west_fit.py: each goes to the first site, in the order they were built, within 50 km and 200 m of elevation.
    ``lookup``: site-years whose photos' missing elevations are fetched first."""
    import west_data as wd
    import west_fit as wf

    d = pd.read_csv(wd.LABELS / f"{key}.csv", parse_dates=["observed_on"])
    d = d[(d.model_label >= 0) & (d.accuracy_m.isna() | (d.accuracy_m <= 2000))].drop_duplicates("id").reset_index(drop=True)
    d["season"], d["cell"] = d.observed_on.dt.year, [f"{a:.2f},{b:.2f}" for a, b in zip(d.lat, d.lng)]
    sites = pd.read_csv(wd.OUT / "sites_labelled.csv")
    path = wd.OUT / "elevation.csv"
    known = pd.read_csv(path, dtype={"cell": str}).set_index("cell").elevation_m.to_dict()
    if lookup is not None:
        want = set()
        for r in lookup.merge(sites, on="site").itertuples():
            want |= set(d.cell[(d.season == r.season) & (wf.km(d.lat, d.lng, r.lat, r.lon) <= wf.RADIUS_KM + 1)])
        todo = sorted(want - set(known))
        for i in range(0, len(todo), 100):
            got = wd._get("https://api.opentopodata.org/v1/mapzen", {"locations": "|".join(todo[i:i + 100])}, 1.1)
            known |= {c: x["elevation"] for c, x in zip(todo[i:i + 100], got["results"])}
        if todo:
            pd.Series(known, name="elevation_m").rename_axis("cell").to_csv(path)
    elev, name = d.cell.map(known), np.full(len(d), None, dtype=object)
    for r in sites.itertuples():
        here = (wf.km(d.lat, d.lng, r.lat, r.lon) <= wf.RADIUS_KM) & ((elev - r.elev).abs() <= wf.BAND_M) & pd.isna(name)
        name[here.to_numpy()] = r.site
    urls = pd.read_csv(wd.LABELS.parent / "lists" / f"{key}.csv").drop_duplicates("id").set_index("id").photo
    return d.assign(site=name, photo=d.id.map(urls)).dropna(subset=["site"])


def photos(key, lookup=None):
    """Processed photos of the species (the classifier gave them a label), one row per site-season-photo."""
    if WEST:
        return west_photos(key, lookup)
    lab = pd.read_csv(spf.LABELS_DIR / f"{key}.csv", parse_dates=["observed_on"])
    lab = lab[lab.model_label >= 0].drop_duplicates(["site", "id"])
    urls = pd.read_csv(spf.LABELS_DIR.parent / "lists" / f"{key}.csv").drop_duplicates("id").set_index("id").photo
    return lab.assign(season=lab.observed_on.dt.year, photo=lab.id.map(urls))


def fetch(url, f):
    for i in range(3):
        if f.exists():
            return
        try:
            part = f.with_suffix(".part")
            part.write_bytes(urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "phenocast-research/0.1"}), timeout=30).read())
            part.rename(f)  # never a half-written photo under the final name
        except Exception:
            time.sleep(3 * (i + 1))


def sample(key, out, n_sy, earlier=None):
    from PIL import Image, ImageDraw
    rng = np.random.default_rng(SEED)
    if WEST:
        from west_data import OUT
        sy = pd.read_csv(OUT / f"{key}_labelled_onsets.csv").sort_values(["site", "season"])[["site", "season"]]
    else:
        sy = spf.labelled_onsets(key, SPEC[key][5]).sort_values(["site", "season"])[["site", "season"]]
    if earlier:  # more site-years, none of them drawn before
        old = pd.read_csv(earlier / "site_years.csv").assign(old=1)
        sy = sy.merge(old, how="left", on=["site", "season"]); sy = sy[sy.old.isna()].drop(columns="old")
    sy = sy.iloc[rng.choice(len(sy), min(n_sy, len(sy)), replace=False)]
    s = photos(key, sy).merge(sy, on=["site", "season"])
    pick = s.drop_duplicates("id").sample(frac=1, random_state=SEED).reset_index(drop=True)
    (out / "sheets").mkdir(parents=True, exist_ok=True)
    sy.to_csv(out / "site_years.csv", index=False)
    pick.rename_axis("n").reset_index()[["n", "id", "photo"]].to_csv(out / "sample.csv", index=False)
    print(key, len(sy), "site-years,", len(pick), "photos", flush=True)
    with ThreadPoolExecutor(6) as ex:
        list(ex.map(lambda r: fetch(r.photo, out / f"{r.id}.jpg"), pick.itertuples()))
    for start in range(0, len(pick), PER_SHEET):
        sheet = Image.new("RGB", (5 * CELL, 4 * CELL), "white"); d = ImageDraw.Draw(sheet)
        for k, r in enumerate(pick.iloc[start:start + PER_SHEET].itertuples()):
            f = out / f"{r.id}.jpg"
            x, y = (k % 5) * CELL, (k // 5) * CELL
            if f.exists():
                im = Image.open(f).convert("RGB"); im.thumbnail((CELL - 6, CELL - 30)); sheet.paste(im, (x + 3, y + 26))
            d.rectangle([x, y, x + 50, y + 22], fill="black"); d.text((x + 4, y + 4), str(start + k), fill="yellow")
        sheet.save(out / "sheets" / f"sheet_{start // PER_SHEET:02d}.jpg", quality=88)
    print("done", key)


def onset(g, col, window_end, season):
    if WEST:
        import west_fit as wf
        days = np.sort(g[g[col] == 1].observed_on.dt.day_of_year.to_numpy())
        days = wf.without_strays(days[days <= wf.WINDOW_END])
        day = np.quantile(days, 0.05, method="lower") if len(days) >= wf.MIN_OBS else 0
        return pd.Timestamp(season, 1, 1) + pd.Timedelta(days=int(day) - 1) if day > 7 else pd.NaT
    counts = g[g[col] == 1].observed_on.value_counts().sort_index()
    if counts.empty:
        return pd.NaT
    o = observed_onsets(counts, q=0.05, window_end=window_end, min_obs=10, max_gap_days=spf.STRAY_GAP_DAYS)
    return o.loc[season, "onset"] if season in o.index else pd.NaT


def score(key, outs):
    eye = pd.read_csv(HERE.parent / "data" / "eye_check" / f"{key}.csv").set_index("id").stage
    s = photos(key).merge(pd.concat([pd.read_csv(o / "site_years.csv") for o in outs]), on=["site", "season"])
    s = s.assign(stage=s.id.map(eye)); s = s[s.stage.isin(["F", "N"])].assign(eye=lambda d: (d.stage == "F").astype(int))
    u = s.drop_duplicates("id"); tp = ((u.eye == 1) & (u.model_label == 1)).sum()
    end = None if WEST else SPEC[key][5]
    rows = [{"site": a, "season": b, "photos": len(g), "in_flower_by_eye": int(g.eye.sum()),
             "eye": onset(g, "eye", end, b), "classifier": onset(g, "model_label", end, b)}
            for (a, b), g in s.groupby(["site", "season"])]
    t = pd.DataFrame(rows); t["error"] = (t.classifier - t.eye).dt.days
    e = t.error.dropna(); rmse = float(np.sqrt((e ** 2).mean()))
    print(t.to_string(index=False))
    ok = len(e) >= 6 and abs(e.mean()) <= 3 and rmse <= 5
    print(f"{key}: {len(u)} photos, precision {tp / (u.model_label == 1).sum():.3f}, recall {tp / (u.eye == 1).sum():.3f}; "
          f"{len(e)} site-years, mean error {e.mean():+.1f} d, RMSE {rmse:.1f} d -> {'pass' if ok else 'FAIL'}")


if __name__ == "__main__":
    what, key, folder = sys.argv[1:4]
    if what == "sample":
        sample(key, Path(folder), int(sys.argv[4]) if len(sys.argv) > 4 else 8, Path(sys.argv[5]) if len(sys.argv) > 5 else None)
    else:
        score(key, [Path(f) for f in sys.argv[3:]])
