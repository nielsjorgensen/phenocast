"""Score a season's published forecasts against first flowering in people's photos. Rules: docs/SCORE_2027_PROTOCOL.md.

In order, from examples/, for the season given (2027 not before the dates in rule 6):
  ../.venv/bin/python score_season.py lists 2027                   # this season's photos (metadata, about a request a second)
  LABEL_DIR=output/label_flowers/score2027 <labelling environment> label_flowers/scale_embed.py      # streams the photos, keeps none
  <labelling environment> score_season.py label 2027               # the classifiers frozen in data/classifiers_2027.npz
  ../.venv/bin/python score_season.py onsets 2027                  # first-flowering dates -> output/score/2027/onsets.csv
  ../.venv/bin/python score_season.py score 2027 <archive folder>  # a checkout of the forecast-archive branch -> places.csv and summary.csv

Rehearsal on spring 2026, already seen, with an archive rebuilt from cached weather (city weather, and a perfect 15-day weather forecast):
  ../.venv/bin/python score_season.py rehearse
"""

from __future__ import annotations

import gzip
import io
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from forecast_species import DATA, SPECIES

HERE = Path(__file__).parent
OUT = HERE / "output" / "score"
LEADS, MIN_PLACES, MIN_RANGE, MIN_PHOTOS, MIN_PRECISION = (28, 7), 10, 0.70, 10, 0.90
GAP_DAYS = 21
CLOSES = {"garlic_mustard": "07-15", "autumn_olive": "07-15", "amur_honeysuckle": "07-15", "morrows_honeysuckle": "07-15", "tatarian_honeysuckle": "07-15",
          "yellow_flag_iris": "08-31", "st_johns_wort": "10-15"}
LIST_FROM = {"st_johns_wort": "10-16"}  # the others: 1 September
TAXA = {"garlic_mustard": 56061, "autumn_olive": 64697, "amur_honeysuckle": 82342, "morrows_honeysuckle": 59773, "tatarian_honeysuckle": 77836,
        "yellow_flag_iris": 47779, "st_johns_wort": 56077}
TAGS_ONLY = ("garlic_mustard",)
BY_SLUG = {s.slug: s for s in SPECIES}


def places(slug: str | None = None) -> pd.DataFrame:
    p = pd.read_csv(DATA / "score_places_2027.csv", dtype={"geoid": str, "place": str})
    return p if slug is None else p[p.species == slug].reset_index(drop=True)


def folder(season: int) -> Path:
    return HERE / "output" / "label_flowers" / f"score{season}"


# ------------------------------------------------------------------ the forecasts as published


class Archive:
    """Reads the forecast-archive branch: the forecast for a day is the latest file on or before it."""

    def __init__(self, root: Path, season: int):
        self.root, self.season = Path(root) / str(season), season
        self.runs = pd.read_csv(self.root / "runs.csv", parse_dates=["date"], dtype={"commit": str})
        self._tables: dict[Path, pd.DataFrame] = {}

    def on(self, slug: str, day: pd.Timestamp) -> tuple[pd.DataFrame, pd.Timestamp]:
        """The table in force on a day, and the date of the last run recorded by then."""
        files = [f for f in sorted((self.root / slug).glob("*.csv.gz")) if pd.Timestamp(f.name[:10]) <= day]
        runs = self.runs.date[(self.runs.species == slug) & (self.runs.date <= day)]
        if not files or runs.empty:
            raise LookupError(f"no forecast for {slug} on or before {day:%Y-%m-%d}")
        if files[-1] not in self._tables:
            t = pd.read_csv(io.BytesIO(gzip.decompress(files[-1].read_bytes())), dtype={"geoid": str}).set_index("geoid")
            for c in ("p10", "p25", "median", "p75", "p90"):
                t[c] = pd.to_datetime(t[c]).fillna(pd.Timestamp(self.season, 12, 31))  # not reached in enough years: later than everything
            self._tables[files[-1]] = t
        return self._tables[files[-1]], runs.max()

    def settings(self, slug: str) -> pd.DataFrame:
        """The model settings used from the baseline day on, one row per version (rule 1)."""
        r = self.runs[(self.runs.species == slug) & (self.runs.date >= baseline_day(self.season))]
        return r.drop_duplicates(["threshold_F", "base_F", "start", "model_sd_days"])


def baseline_day(season: int) -> pd.Timestamp:
    return pd.Timestamp(season - 1, 12, 31)


# ------------------------------------------------------------------ scores


def interval_score(day, lo, hi) -> int:
    """Width of the 10-90 % range plus 10 days for every day outside it."""
    return (hi - lo).days + 10 * max((lo - day).days, (day - hi).days, 0)


def score_places(archive: Archive, onsets: pd.DataFrame, where: pd.DataFrame) -> pd.DataFrame:
    """One row per species and place with a first-flowering date."""
    rows = []
    for r in onsets.merge(where, on=["species", "place"], validate="one_to_one").itertuples():
        base, _ = archive.on(r.species, baseline_day(archive.season))
        if base.accumulated.max() > 0:
            raise ValueError(f"{r.species}: the baseline already counts this season's weather")
        u = base.loc[r.geoid]
        row = {"species": r.species, "place": r.place, "county": r.county, "region": r.region, "photos": r.photos, "onset": r.onset, "usual": u["median"],
               "usual_lo": u.p10, "usual_hi": u.p90, "usual_err": (u["median"] - r.onset).days, "usual_in": u.p10 <= r.onset <= u.p90,
               "usual_score": interval_score(r.onset, u.p10, u.p90)}
        for lead in LEADS:
            day = u["median"] - pd.Timedelta(days=lead)
            table, run = archive.on(r.species, day)
            f = table.loc[r.geoid]
            row |= {f"made{lead}": day, f"run_age{lead}": (day - run).days, f"date{lead}": f["median"], f"lo{lead}": f.p10, f"hi{lead}": f.p90,
                    f"err{lead}": (f["median"] - r.onset).days, f"in{lead}": f.p10 <= r.onset <= f.p90, f"score{lead}": interval_score(r.onset, f.p10, f.p90)}
        rows.append(row)
    return pd.DataFrame(rows)


def rms(e) -> float:
    return float(np.sqrt(np.mean(np.square(np.asarray(e, float)))))


def gain_interval(g: pd.DataFrame, n: int = 2000) -> tuple[float, float]:
    """95 % interval for (usual date's miss - the 28-day forecast's), resampling places."""
    a, b = g.usual_err.to_numpy(float) ** 2, g.err28.to_numpy(float) ** 2
    i = np.random.default_rng(0).integers(0, len(g), (n, len(g)))
    return tuple(np.percentile(np.sqrt(a[i].mean(1)) - np.sqrt(b[i].mean(1)), [2.5, 97.5]))


def summarise(d: pd.DataFrame) -> pd.DataFrame:
    """One row per live species, with places or without, then the average of those with enough places."""
    rows = []
    for sp in SPECIES:
        g = d[d.species == sp.slug]
        row = {"species": sp.slug, "places": len(g)}
        if len(g):
            row |= {"usual": rms(g.usual_err), "usual_bias": g.usual_err.mean(), "usual_in": g.usual_in.mean(), "usual_score": g.usual_score.mean()}
            for lead in LEADS:
                row |= {f"miss{lead}": rms(g[f"err{lead}"]), f"bias{lead}": g[f"err{lead}"].mean(), f"in{lead}": g[f"in{lead}"].mean(), f"score{lead}": g[f"score{lead}"].mean()}
            row["gain_lo"], row["gain_hi"] = gain_interval(g)
        enough = len(g) >= MIN_PLACES
        row["helped"] = ("yes" if row["miss28"] < row["usual"] else "no") if enough else "too few places"
        row["range_held"] = ("yes" if row["in28"] >= MIN_RANGE else "no") if enough else "too few places"
        rows.append(row)
    s = pd.DataFrame(rows)
    mean = s[s.places >= MIN_PLACES].select_dtypes("number").mean().drop(["gain_lo", "gain_hi"], errors="ignore")
    return pd.concat([s, pd.DataFrame([{"species": "average", **mean, "places": int((s.places >= MIN_PLACES).sum())}])], ignore_index=True)


# ------------------------------------------------------------------ what was seen


def allowed(season: int, key: str, today: pd.Timestamp | None = None) -> bool:
    """Rule 6: no listing before the season is over."""
    return (today or pd.Timestamp.today()) >= pd.Timestamp(f"{season}-{LIST_FROM.get(key, '09-01')}")


def lists(season: int, keys: list[str]):
    sys.path.insert(0, str(HERE / "label_flowers"))
    import scale_lists as sl
    from west_data import BOX
    sl.FIELDS_V2 += ",positional_accuracy"
    sl.FIELDS = [*sl.FIELDS, "accuracy_m"]
    (folder(season) / "lists").mkdir(parents=True, exist_ok=True)
    for key in keys:
        path = folder(season) / "lists" / f"{key}.csv"
        if path.exists() or not allowed(season, key):
            print(f"{key}: " + ("already listed, and photos are listed once" if path.exists() else "too early (rule 6)"))
            continue
        rows = []
        for o in sl.paged({"taxon_id": TAXA[key], **(BOX if key == "st_johns_wort" else sl.EAST), "quality_grade": "research,needs_id", "photos": "true",
                           "d1": f"{season}-01-01", "d2": f"{season}-{CLOSES[key]}"}):
            r = sl.row(o)
            if r:
                rows.append(r | {"accuracy_m": o.get("positional_accuracy")})
        sl.save(rows, str(path))
        openly = sum("inaturalist-open-data" in r["photo"] for r in rows)
        print(f"{key}: {len(rows)} photos, {openly} openly licensed (about {openly * 46e3 / 1e9:.2f} GB to stream), {sum(r['tagged'] for r in rows)} tagged", flush=True)


def label(season: int, keys: list[str]):
    """Tags where there are any, the frozen classifier elsewhere; tags alone if it is right on too few of this season's tags (rule 7)."""
    sys.path.insert(0, str(HERE / "label_flowers"))
    from freeze_2027 import load, probability
    from label_2026 import embeddings
    frozen = load()
    for key in keys:
        d = pd.read_csv(folder(season) / "lists" / f"{key}.csv").drop_duplicates("id").drop(columns="photo")
        d["label"] = np.where(d.tagged == 1, d.flowering, 0)
        if key not in TAGS_ONLY:
            w, b, cut = frozen[key]
            emb = embeddings(str(folder(season)), d.id)
            has = d.id.isin(emb).to_numpy()
            p = np.zeros(len(d))
            p[has] = probability(np.stack([emb[i] for i in d.id[has]]), w, b)
            called = (d.tagged == 1) & (p >= cut)
            right = d.flowering[called].mean() if called.any() else 0.0
            use = right >= MIN_PRECISION
            if use:
                d["label"] = np.where(d.tagged == 1, d.flowering, (p >= cut).astype(int))
            print(f"{key}: right on {right:.1%} of {int(called.sum())} tagged photos called flowering -> {'classifier used' if use else 'tags alone'}")
        d.to_csv(folder(season) / f"{key}_labelled.csv", index=False)


def other_seasons(key: str, city: str, lat: float, lon: float) -> pd.Series:
    """Flowering photos per day at a city in 2017-2025, as in the species' fit; used only to recognise early strays."""
    import calibrate_plants as cp
    import range_fit as rf
    import species_fit as spf
    from phenocast.sources import inaturalist
    if key in ("morrows_honeysuckle", "tatarian_honeysuckle", "yellow_flag_iris"):
        d = _labels(spf.LABELS_DIR / f"{key}.csv")
        return d[(d.site == city) & (d.label == 1)].drop_duplicates("id").observed_on.value_counts().sort_index()
    c = inaturalist.daily_counts(TAXA[key], lat=lat, lng=lon, radius_km=rf.RADIUS_KM, start=f"{rf.YEARS[0]}-01-01", end="2026-12-10", annotation="flowers",
                                 quality_grade="research,needs_id", cache_dir=cp.CACHE)
    return c[c.index.year <= 2025]


_LABELS: dict[Path, pd.DataFrame] = {}


def _labels(path: Path) -> pd.DataFrame:
    if path not in _LABELS:
        _LABELS[path] = pd.read_csv(path, parse_dates=["observed_on"])
    return _LABELS[path]


def eastern_onsets(key: str, photos: pd.DataFrame, where: pd.DataFrame, season: int) -> pd.DataFrame:
    from label_flowers.label_2026 import near
    from phenocast.validate import observed_onsets
    rows = []
    for c in where.itertuples():
        now = near(photos, c.lat, c.lon).observed_on.value_counts()
        if now[now.index.strftime("%m-%d") <= CLOSES[key]].sum() < MIN_PHOTOS:
            continue
        counts = pd.concat([other_seasons(key, c.place, c.lat, c.lon), now]).sort_index()
        o = observed_onsets(counts, q=0.05, window_end=CLOSES[key], min_obs=MIN_PHOTOS, max_gap_days=GAP_DAYS)
        if season in o.index and o.onset[season].day_of_year > 7:
            rows.append({"species": c.species, "place": c.place, "onset": o.onset[season], "photos": int(o.n_obs[season])})
    return pd.DataFrame(rows, columns=["species", "place", "onset", "photos"])


def western_onsets(photos: pd.DataFrame, where: pd.DataFrame, season: int) -> pd.DataFrame:
    """St. John's wort (rule 5): each photo to the nearest place within 50 km and 200 m of elevation; ``photos`` carry ``elev``."""
    import west_fit as wf
    d = photos[photos.accuracy_m.isna() | (photos.accuracy_m <= 2000)].reset_index(drop=True)
    dist = np.stack([np.where((d.elev - p.elev_m).abs() <= 200, wf.km(d.lat, d.lng, p.lat, p.lon), np.inf) for p in where.itertuples()], axis=1)
    d["place"] = np.where(dist.min(1) <= 50, where.place.to_numpy()[dist.argmin(1)], None)
    rows = []
    for place, g in d.dropna(subset=["place"]).groupby("place"):
        days = np.sort(g.observed_on.dt.day_of_year.to_numpy())
        days = wf.without_strays(days[days <= wf.WINDOW_END])
        if len(days) < MIN_PHOTOS:
            continue
        day = int(np.quantile(days, 0.05, method="lower"))
        if day > 7:
            rows.append({"species": where.species.iloc[0], "place": place, "onset": pd.Timestamp(season, 1, 1) + pd.Timedelta(days=day - 1), "photos": len(days)})
    return pd.DataFrame(rows, columns=["species", "place", "onset", "photos"])


def onsets(season: int, keys: list[str]) -> pd.DataFrame:
    parts = []
    for sp in (s for s in SPECIES if s.key in keys):
        d = pd.read_csv(folder(season) / f"{sp.key}_labelled.csv", parse_dates=["observed_on"]).query("label == 1")
        if sp.points:
            parts.append(western_onsets(d.assign(elev=elevations(d)), places(sp.slug), season))
        else:
            parts.append(eastern_onsets(sp.key, d, places(sp.slug), season))
        print(f"{sp.key}: {len(d)} photos in flower, {len(parts[-1])} places with a date")
    out = pd.concat(parts, ignore_index=True)
    (OUT / str(season)).mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT / str(season) / "onsets.csv", index=False)
    return out


def elevations(d: pd.DataFrame) -> list[float]:
    """Metres at each photo, to 0.01 degrees, looked up once (as in west_2026.py)."""
    from west_data import _get
    path = HERE / "output" / "west" / "elevation.csv"
    known = pd.read_csv(path, dtype={"cell": str}).set_index("cell").elevation_m.to_dict()
    cell = [f"{a:.2f},{b:.2f}" for a, b in zip(d.lat, d.lng)]
    todo = sorted(set(cell) - set(known))
    for i in range(0, len(todo), 100):
        got = _get("https://api.opentopodata.org/v1/mapzen", {"locations": "|".join(todo[i:i + 100])}, 1.1)
        known |= {c: x["elevation"] for c, x in zip(todo[i:i + 100], got["results"])}
    pd.Series(known, name="elevation_m").rename_axis("cell").to_csv(path)
    return [known[c] for c in cell]


def score(season: int, archive: str | Path, out: Path | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    out = out or OUT / str(season)
    a = Archive(archive, season)
    d = score_places(a, pd.read_csv(out / "onsets.csv", parse_dates=["onset"], dtype={"place": str}), places())
    s = summarise(d)
    d.to_csv(out / "places.csv", index=False)
    s.to_csv(out / "summary.csv", index=False)
    show = s.assign(**{c: (s[c] * 100).round() for c in ("usual_in", "in28", "in7") if c in s})
    print(show.round(1).to_string(index=False))
    for sp in SPECIES:
        v = a.settings(sp.slug) if (a.runs.species == sp.slug).any() else []
        if len(v) > 1:
            print(f"NOTE {sp.slug}: settings changed during the season\n{v.to_string(index=False)}")
    late = d[[f"run_age{x}" for x in LEADS]].max(axis=1) > 3
    if late.any():
        print(f"NOTE {int(late.sum())} places used a forecast more than 3 days older than the day scored")
    return d, s


# ------------------------------------------------------------------ rehearsal on 2026


def _rehearse_species(slug: str) -> tuple[str, dict[str, pd.DataFrame], pd.DataFrame]:
    """Tables a daily archive would have held for 2026, every second day, at cities with cached 2026 weather; and 2026's first-flowering dates."""
    import calibrate_plants as cp
    import range_check as rc
    import range_fit as rf
    import phenocast as pc
    from phenocast.sources import inaturalist
    from season_forecast import harmonize
    from spring_2026_test import WEATHER
    sp, where = BY_SLUG[slug], places(slug)
    ev, start_day = sp.event, pd.Timestamp(f"2026-{sp.event.start}").day_of_year
    file = lambda c, p: cp.CACHE / f"openmeteo_test_{c.lat:.3f}_{c.lon:.3f}_{WEATHER[p][0]}_{WEATHER[p][1]}.csv"  # noqa: E731
    where = where[[all(file(c, p).exists() for p in WEATHER) for c in where.itertuples()]]
    if sp.key in TAGS_ONLY:  # tags near every city, cached for the fit
        rows = []
        from phenocast.validate import observed_onsets
        for c in where.itertuples():
            n = inaturalist.daily_counts(TAXA[sp.key], lat=c.lat, lng=c.lon, radius_km=rf.RADIUS_KM, start=f"{rf.YEARS[0]}-01-01", end="2026-12-10", annotation="flowers",
                                         quality_grade="research,needs_id", cache_dir=cp.CACHE)
            o = observed_onsets(n, q=0.05, window_end=CLOSES[sp.key], min_obs=MIN_PHOTOS, max_gap_days=GAP_DAYS)
            if 2026 in o.index:
                rows.append({"species": slug, "place": c.place, "onset": o.onset[2026], "photos": int(o.n_obs[2026])})
        seen = pd.DataFrame(rows)
    else:
        photos = pd.read_csv(HERE / "output" / "label_flowers" / "east2026" / f"{sp.key}_labelled.csv", parse_dates=["observed_on"]).query("label == 1")
        seen = eastern_onsets(sp.key, photos, where, 2026)
    where = where[where.place.isin(seen.place)]
    tables = {}
    for c in where.itertuples():
        years, cum = rc.daily(c.lat, c.lon, ev.base, ev.start)
        dd = lambda t: pd.Series(np.asarray(pc.degree_days(t.tmin.to_numpy(), t.tmax.to_numpy(), base=ev.base, method="simple"), float), index=t.index)  # noqa: E731
        wx = {p: dd(pd.read_csv(file(c, p), index_col=0, parse_dates=True)) for p in WEATHER}
        now = wx["2026"] / harmonize(dd(rf.daymet_near(c.lat, c.lon, (2001, 2025)).to_dataframe()), wx["2025"])
        now[now.index.strftime("%m-%d") < ev.start] = 0.0
        now = np.r_[now.to_numpy().cumsum(), np.full(cum.shape[1] - len(now), now.sum())]
        past = years <= 2024
        both, ys = np.vstack([cum[past], now]), np.r_[years[past], 2026]
        for day in pd.date_range("2025-12-31", "2026-06-29", freq="2D"):
            doy = (day - pd.Timestamp("2025-12-31")).days
            known = doy + 15 if doy >= start_day else 0  # before the count starts, an outlook from past years
            centre, n = rc.centres(both, ys, 2026, ev.threshold, known, start_day)
            p = rc.CDF((GRID[:, None] - centre[None, :] + 0.5) / sp.model_sd_days).sum(1) / n
            q = [pd.Timestamp("2025-12-31") + pd.Timedelta(days=int(GRID[np.argmax(p >= x)])) for x in (0.1, 0.25, 0.5, 0.75, 0.9)]
            tables.setdefault(f"{day:%Y-%m-%d}", []).append([c.geoid, now[known - 1] if known else 0.0, *q])
    cols = ["geoid", "accumulated", "p10", "p25", "median", "p75", "p90"]
    return slug, {k: pd.DataFrame(v, columns=cols) for k, v in tables.items()}, seen


GRID = np.arange(20, 260)


def rehearse():
    from concurrent.futures import ProcessPoolExecutor
    out = OUT / "rehearsal_2026"
    archive = out / "archive"
    slugs = ["garlic-mustard", "autumn-olive", "amur-honeysuckle", "tatarian-honeysuckle", "yellow-flag-iris"]  # the others lack cached 2026 weather or labels
    seen, runs = [], []
    with ProcessPoolExecutor(4) as ex:
        for slug, tables, s in ex.map(_rehearse_species, slugs):
            (archive / "2026" / slug).mkdir(parents=True, exist_ok=True)
            ev, sd = BY_SLUG[slug].event, BY_SLUG[slug].model_sd_days
            for date, t in tables.items():
                (archive / "2026" / slug / f"{date}.csv.gz").write_bytes(gzip.compress(t.to_csv(index=False).encode(), mtime=0))
                runs.append({"date": date, "species": slug, "saved": 1, "places": len(t), "threshold_F": ev.threshold, "base_F": ev.base, "start": ev.start, "model_sd_days": sd, "commit": "rehearsal"})
            seen.append(s)
    pd.DataFrame(runs).to_csv(archive / "2026" / "runs.csv", index=False)
    pd.concat(seen).to_csv(out / "onsets.csv", index=False)
    score(2026, archive, out)


if __name__ == "__main__":
    step, rest = (sys.argv[1] if len(sys.argv) > 1 else ""), sys.argv[2:]
    if step == "rehearse":
        rehearse()
    elif step == "score" and len(rest) == 2:
        score(int(rest[0]), rest[1])
    elif step in ("lists", "label", "onsets") and rest:
        {"lists": lists, "label": label, "onsets": onsets}[step](int(rest[0]), rest[1:] or [s.key for s in SPECIES])
    else:
        sys.exit(__doc__)
