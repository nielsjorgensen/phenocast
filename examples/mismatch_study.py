"""How much spring light do woodland wildflowers lose under Amur honeysuckle?

Three questions, for cities from Missouri to the East Coast:

1. Head start: how many days before nearby trees does the honeysuckle leaf out? Observed on marked plants
   (Nature's Notebook), same spring, within 25 km. Known since Maynard-Bean et al. (2020); repeated here.
2. Light lost: what share of each wildflower's bloom falls before the maples leaf out, and what share
   before the honeysuckle does? Bloom is observed (iNaturalist photos, by city and year); leaf-out in that city
   and year is modelled for the maples (mismatch_leaf_model.py), carrying the model's tested error. The
   same model does not work for the honeysuckle (no better than a latitude line), so its leaf-out is the
   maples' date less an observed head start, which shrinks northward (a line on latitude through the
   places' medians, never below zero). Two head starts are used, because they measure different moments:
   "photos", when city photos first show the shrub in leaf (later, so cautious), and "plants", the
   first unfolded leaf on marked shrubs (question 1).
3. Warm springs: how many days earlier does each plant move per degree Fahrenheit? Observed dates only: a
   warmth model would build the answer in.

Intervals resample whole places (their years together), 95 %.

Run:  cd examples && ../.venv/bin/python mismatch_study.py      (after mismatch_data.py and mismatch_leaf_model.py)
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

import calibrate_plants as cp
import mismatch_leaf_model as lm
import range_fit as rf
from mismatch_data import OUT, WILDFLOWERS, cities
from mismatch_leaf_model import rmse
from phenocast.sources import inaturalist

CANOPY = ["Red maple", "Sugar maple"]
TREES = ["Red maple", "Sugar maple", "Northern red oak", "Flowering dogwood", "Spicebush"]
RNG = np.random.default_rng(0)
DRAWS = 2000
PAGE_DATA = Path(__file__).parent / "data" / "honeysuckle_study.json"
LAT = (35.0, 42.8)  # where the honeysuckle's leaf-out has been observed


def interval(groups: list[np.ndarray], stat=np.median, draws: int = DRAWS) -> list[float]:
    out = [stat(np.concatenate([groups[i] for i in RNG.integers(0, len(groups), len(groups))])) for _ in range(draws)]
    return [round(float(v), 1) for v in np.percentile(out, [2.5, 97.5])]


def pairs(trees: list[str], phase: str = "leaves", km: float = 25.0) -> pd.DataFrame:
    """Days the honeysuckle was ahead of nearby trees, one row per honeysuckle place and spring."""
    d = pd.read_csv(OUT / "leafout.csv")
    d = d[d.phase == phase]
    a = d[d.species == "Amur honeysuckle"].assign(cell=lambda x: x.lat.round(1).astype(str) + "," + x.lon.round(1).astype(str))
    a = a.groupby(["cell", "year"]).agg(lat=("lat", "mean"), lon=("lon", "mean"), doy=("doy", "median")).reset_index()
    b, out = d[d.species.isin(trees)], []
    for r in a.itertuples():
        near = b[(b.year == r.year) & (111.2 * np.hypot(b.lat - r.lat, (b.lon - r.lon) * np.cos(np.radians(r.lat))) <= km)]
        if len(near):
            out.append((r.cell, r.year, r.lat, near.doy.median() - r.doy))
    return pd.DataFrame(out, columns=["cell", "year", "lat", "days"])


def head_start(phase: str = "leaves") -> pd.DataFrame:
    rows = []
    for name, trees in ({t: [t] for t in TREES} | {"Maples": CANOPY}).items():
        p = pairs(trees, phase)
        lo, hi = interval([g.days.to_numpy() for _, g in p.groupby("cell")])
        rows.append({"tree": name, "phase": phase, "springs": len(p), "places": p.cell.nunique(), "days": float(p.days.median()), "lo": lo, "hi": hi,
                     "honeysuckle_first": round(float((p.days > 0).mean()), 2)})
    return pd.DataFrame(rows).sort_values("tree")


def light(models: pd.DataFrame) -> pd.DataFrame:
    """For each flower, city and year: the days of its bloom photos and the maples' modelled leaf-out."""
    m = models[models.phase == "leaves"].set_index("group").loc["Maples"]
    rows = []
    for city, (lat, lon, _) in cities().items():
        if not LAT[0] <= lat <= LAT[1]:
            continue
        lat_, lon_ = round(lat, 2), round(lon, 2)
        cum = lm.cumulative(lat_, lon_, m.start, float(m.base_F))
        maples = {y: lm.day_reached(c, float(m.threshold)) for y, c in cum.items()}
        for flower, (_, taxon, end) in WILDFLOWERS.items():
            c = inaturalist.daily_counts(taxon, lat=lat, lng=lon, radius_km=rf.RADIUS_KM, start="2017-01-01", end="2026-12-10", annotation="flowers",
                                         quality_grade="research,needs_id", cache_dir=cp.CACHE)
            for year in range(2017, lm.YEARS[1] + 1):
                g = c[(c.index >= f"{year}-01-15") & (c.index <= f"{year}-{end}")]
                if g.sum() >= 10:
                    rows.append({"flower": flower, "city": city, "lat": lat, "lon": lon, "year": year, "photos": int(g.sum()),
                                 "maples": maples[year],
                                 "days": json.dumps(np.repeat(g.index.day_of_year, g.to_numpy(int)).tolist())})
    return pd.DataFrame(rows)


def lead_line(places: pd.DataFrame) -> tuple[float, float]:
    """Head start in days as a line on latitude, each place counting once."""
    b, a = np.polyfit(places.lat, places.days, 1)
    return float(a), float(b)


def lead_places(source: str, models: pd.DataFrame) -> pd.DataFrame:
    """Median head start over the maples at each place, from marked plants or from photos."""
    if source == "plants":
        return pairs(CANOPY).groupby("cell").agg(lat=("lat", "first"), days=("days", "median")).reset_index()
    h = pd.read_csv(OUT / "honeysuckle_leaf_photos.csv")
    h = h[h.lat.between(*LAT) & (h.year <= lm.YEARS[1])]
    m = models[models.phase == "leaves"].set_index("group").loc["Maples"]
    maples = [lm.day_reached(lm.cumulative(round(r.lat, 2), round(r.lon, 2), m.start, float(m.base_F))[r.year], float(m.threshold)) for r in h.itertuples()]
    return h.assign(days=np.array(maples) - h["first"]).groupby("city").agg(lat=("lat", "first"), days=("days", "median")).reset_index()


def share_table(days: list[np.ndarray]) -> np.ndarray:
    """Row i, column c: share of city-year i's bloom photos taken on day c or earlier."""
    return np.array([np.cumsum(np.bincount(d, minlength=367)) / len(d) for d in days])


def share_before(table: np.ndarray, rows: np.ndarray, day: np.ndarray) -> np.ndarray:
    """Share of photos strictly before a (fractional) day of year."""
    return table[rows, np.clip(np.ceil(day).astype(int) - 1, 0, 366)]


def light_summary(d: pd.DataFrame, sd: float, lead: pd.DataFrame, draws: int = DRAWS) -> pd.DataFrame:
    """Shares averaged over city-years. Each draw resamples cities, moves the maples by the model's error and
    refits the head start's line to resampled places."""
    a0, b0 = lead_line(lead)
    lines = []
    while len(lines) < draws:
        pick = lead.iloc[RNG.integers(0, len(lead), len(lead))]
        if np.ptp(pick.lat) >= 2:  # a line needs some spread in latitude
            lines.append(lead_line(pick))
    rows = []
    for flower, g in d.groupby("flower"):
        days = [np.array(json.loads(x)) for x in g.days]
        table = share_table(days)
        m, lat = g.maples.to_numpy(), g.lat.to_numpy()
        where = [np.flatnonzero(g.city.to_numpy() == c) for c in g.city.unique()]
        out = []
        for a, b in lines:
            i = np.concatenate([where[k] for k in RNG.integers(0, len(where), len(where))])
            maples = m[i] + RNG.normal(0, sd, len(i))
            honeysuckle = maples - np.maximum(a + b * lat[i], 0)
            x, y = share_before(table, i, honeysuckle).mean(), share_before(table, i, maples).mean()
            out.append([x, y, y - x])
        q, mid = np.percentile(out, [2.5, 97.5], axis=0), np.mean(out, axis=0)  # the estimate carries the errors too
        first = np.array([np.quantile(x, 0.05, method="lower") for x in days])
        ahead = np.maximum(a0 + b0 * lat, 0)
        rows.append({"flower": flower, "city_years": len(g), "cities": len(where), "first_bloom": float(np.median(first)),
                     "open_until_maples": mid[1], "open_lo": q[0, 1], "open_hi": q[1, 1],
                     "open_until_honeysuckle": mid[0], "honeysuckle_lo": q[0, 0], "honeysuckle_hi": q[1, 0],
                     "lost": mid[2], "lost_lo": q[0, 2], "lost_hi": q[1, 2],
                     "days_first_bloom_to_maples": float(np.median(m - first)), "days_first_bloom_to_honeysuckle": float(np.median(m - ahead - first))})
    return pd.DataFrame(rows).sort_values("first_bloom").round(3)


def spring_temp(lat: float, lon: float, year: int, months: tuple[int, int]) -> float:
    tmin, tmax, idx = lm.weather(lat, lon)
    k = (idx.year == year) & (idx.month >= months[0]) & (idx.month <= months[1])
    return float((tmin[k] + tmax[k]).mean() / 2)


def slopes(d: pd.DataFrame, months: tuple[int, int]) -> tuple[float, np.ndarray, int, int] | None:
    """Days per degree F within places (each place's own average removed), with resampled-place draws."""
    d = d[(d.year <= lm.YEARS[1]) & d.lat.between(*LAT)]
    d = d[d.groupby("place").year.transform("nunique") >= 3]
    if d.place.nunique() < 5:
        return None  # too few places to say anything
    d = d.assign(temp=[spring_temp(round(r.lat, 2), round(r.lon, 2), r.year, months) for r in d.itertuples()])
    x, y = (d[c] - d.groupby("place")[c].transform("mean") for c in ("temp", "doy"))
    g = pd.DataFrame({"p": d.place, "xy": x * y, "xx": x * x}).groupby("p").sum().to_numpy()
    pick = RNG.integers(0, len(g), (DRAWS, len(g)))
    t = g[pick].sum(1)
    return float(g[:, 0].sum() / g[:, 1].sum()), t[:, 0] / t[:, 1], len(d), len(g)


def warm_springs(months: tuple[int, int] = (2, 4)) -> pd.DataFrame:
    """How far each plant moves per degree F of spring warmth, and how that differs from the maples.

    Observed dates only, all plants from the same latitudes."""
    series = {(n, "leaf-out, marked plants"): lm.observations(lm.GROUPS[n]) for n in ("Maples", "Spicebush", "Bush honeysuckles")}
    h = pd.read_csv(OUT / "honeysuckle_leaf_photos.csv").rename(columns={"city": "place", "first": "doy"})
    series[("Amur honeysuckle", "first leaf photos")] = h
    b = pd.read_csv(OUT / "blooms.csv").rename(columns={"city": "place", "first": "doy"})
    series |= {(f, "first bloom photos"): g for f, g in b.groupby("flower", sort=False)}
    rows, maples = [], None
    for (plant, kind), d in series.items():
        if (r := slopes(d, months)) is None:
            continue
        slope, draws, n, places = r
        maples = (slope, draws) if plant == "Maples" else maples
        gap = draws - maples[1]
        rows.append({"plant": plant, "kind": kind, "place_years": n, "places": places, "days_per_F": slope, "lo": np.percentile(draws, 2.5), "hi": np.percentile(draws, 97.5),
                     "vs_maples": slope - maples[0], "vs_lo": np.percentile(gap, 2.5), "vs_hi": np.percentile(gap, 97.5)})
    return pd.DataFrame(rows).round(2)


def map_xy(lat: float, lon: float) -> list[float]:
    """Position on the site's map (data/map_shapes.json); scale and offset recovered from its county shapes."""
    import pyproj

    x, y = pyproj.Transformer.from_crs(4326, "+proj=aea +lat_1=37 +lat_2=45 +lat_0=40 +lon_0=-83 +datum=NAD83", always_xy=True).transform(lon, lat)
    return [round(513.5 + x * 3.544e-4, 1), round(383.4 - y * 3.544e-4, 1)]


def write_page_data(models: pd.DataFrame) -> None:
    """Everything the page shows, as summaries: no individual records."""
    read = lambda n: json.loads(pd.read_csv(OUT / f"{n}.csv").to_json(orient="records"))  # noqa: E731  NaN becomes null
    photo = pd.read_csv(OUT / "honeysuckle_leaf_photos.csv")
    years = photo[photo.year <= lm.YEARS[1]].groupby("city").agg(lon=("lon", "first"), springs=("year", "size"))
    dots = []
    for r in lead_places("photos", models).itertuples():
        dots.append({"kind": "photos", "name": r.city, "days": round(r.days, 1), "springs": int(years.springs[r.city]), "lat": round(r.lat, 1), "xy": map_xy(r.lat, years.lon[r.city])})
    for cell, g in pairs(CANOPY).groupby("cell"):
        lat, lon = (float(v) for v in cell.split(","))
        dots.append({"kind": "plants", "name": f"{lat:.1f}\u00b0N, {-lon:.1f}\u00b0W", "days": round(g.days.median(), 1), "springs": len(g), "lat": lat, "xy": map_xy(lat, lon)})
    lines = read("lead_lines")
    for r in lines:
        r |= {k: json.loads(r[k]) for k in r if k.startswith("ci_")}
    data = {"head_start": read("head_start"), "lead_lines": lines, "light": read("light"), "warm": read("warm_springs"), "dots": dots,
            "maple_error_days": round(float(models[models.phase == "leaves"].set_index("group").loro["Maples"]), 1)}
    PAGE_DATA.write_text(json.dumps(data, indent=0, ensure_ascii=False))


if __name__ == "__main__":
    pd.set_option("display.width", 230, "display.max_columns", 30)
    hs = pd.concat([head_start("leaves"), head_start("breaking leaf buds")])
    hs.to_csv(OUT / "head_start.csv", index=False)
    print(hs.to_string(index=False), "\n", flush=True)
    models = pd.read_csv(OUT / "leaf_models.csv")
    d = light(models)
    d.to_csv(OUT / "light_city_years.csv", index=False)
    sd = float(models[models.phase == "leaves"].set_index("group").loro["Maples"])
    out, leads = [], []
    bands = {"all": d, "south (below 38.5 N)": d[d.lat < 38.5], "middle": d[d.lat.between(38.5, 41)], "north (above 41 N)": d[d.lat > 41]}
    for source in ("photos", "plants"):
        lead = lead_places(source, models)
        a, b = lead_line(lead)
        line = [lead_line(x) for x in (lead.iloc[RNG.integers(0, len(lead), len(lead))] for _ in range(DRAWS)) if np.ptp(x.lat) >= 2]
        row = {"source": source, "places": len(lead), "median": lead.days.median(), "per_degree": round(b, 1)}
        for lat in (36, 39, 42):
            row |= {f"at_{lat}": round(max(a + b * lat, 0), 1), f"ci_{lat}": np.percentile([x + y * lat for x, y in line], [2.5, 97.5]).round(0).tolist()}
        leads.append(row)
        out += [light_summary(g, sd, lead).assign(band=k, source=source) for k, g in bands.items()]
    leads = pd.DataFrame(leads)
    leads.to_csv(OUT / "lead_lines.csv", index=False)
    print(leads.to_string(index=False), "\n", flush=True)
    ls = pd.concat(out)
    ls.to_csv(OUT / "light.csv", index=False)
    show = ls[(ls.city_years >= 20)]
    print(show[["source", "band", "flower", "city_years", "cities", "open_until_maples", "open_until_honeysuckle", "lost", "lost_lo", "lost_hi"]].to_string(index=False), "\n", flush=True)
    ws = pd.concat([warm_springs(m).assign(months=k) for k, m in {"Feb-Apr": (2, 4), "Mar-Apr": (3, 4)}.items()])
    ws.to_csv(OUT / "warm_springs.csv", index=False)
    print(ws.to_string(index=False))
    write_page_data(models)
