"""Data for the honeysuckle and spring wildflower study (mismatch_study.py).

- blooms: first and middle flowering dates of ten native spring wildflowers by city and year, from
  iNaturalist photos tagged "flowers" within 50 km (2017-2026);
- leaf-out: first "breaking leaf buds", "leaves" and "increasing leaf size" dates of Amur honeysuckle, spicebush and four canopy trees on marked
  plants in Nature's Notebook (2009-2026), kept only when the same plant was reported
  not at that stage in the 14 days before.

- leaf photos: first spring photos of Amur honeysuckle in leaf, by city and year.

Run:  cd examples && ../.venv/bin/python mismatch_data.py        (cached; about 40 minutes the first time)
"""

from __future__ import annotations

import pandas as pd

import calibrate_plants as cp
import range_fit as rf
import species_fit as spf
from phenocast.sources import inaturalist, npn

OUT = cp.OUT / "mismatch"
WILDFLOWERS = {  # common name: (scientific name, iNaturalist taxon, last day of the bloom window)
    "Bloodroot": ("Sanguinaria canadensis", 51044, "05-31"), "Spring beauty": ("Claytonia virginica", 117434, "06-15"),
    "Dutchman's breeches": ("Dicentra cucullaria", 51053, "05-31"), "Sharp-lobed hepatica": ("Hepatica acutiloba", 179786, "05-31"),
    "Yellow trout lily": ("Erythronium americanum", 48240, "06-15"), "Virginia bluebells": ("Mertensia virginica", 59771, "06-15"),
    "Large-flowered trillium": ("Trillium grandiflorum", 55402, "06-30"), "Wild ginger": ("Asarum canadense", 56325, "06-30"),
    "Mayapple": ("Podophyllum peltatum", 49288, "06-30"), "Wild geranium": ("Geranium maculatum", 47699, "07-15"),
}
WOODY = {"Amur honeysuckle": 1246, "Morrow's honeysuckle": 1471, "Spicebush": 915, "Sugar maple": 61, "Red maple": 3,
         "Northern red oak": 102, "Flowering dogwood": 12}
STATES = {"ME", "NH", "VT", "MA", "RI", "CT", "NY", "NJ", "PA", "DE", "MD", "DC", "VA", "WV", "NC", "TN", "KY", "OH", "IN", "IL", "MI", "WI",
          "MN", "IA", "MO", "AR"}
MIN_PHOTOS = 10
PHASES = ("breaking leaf buds", "leaves", "increasing leaf size")


def cities() -> dict:
    return {n: v for n, v in spf.sites("base").items() if v[2] != "West" and 35 <= v[0] <= 47.2}


def blooms() -> pd.DataFrame:
    rows = []
    for flower, (_, taxon, end) in WILDFLOWERS.items():
        for city, (lat, lon, region) in cities().items():
            c = inaturalist.daily_counts(taxon, lat=lat, lng=lon, radius_km=rf.RADIUS_KM, start="2017-01-01", end="2026-12-10",
                                         annotation="flowers", quality_grade="research,needs_id", cache_dir=cp.CACHE).sort_index()
            for year, g in c.groupby(c.index.year):
                g = g[(g.index >= f"{year}-01-15") & (g.index <= f"{year}-{end}")]
                n = int(g.sum())
                if n < MIN_PHOTOS:
                    continue
                share = g.cumsum() / n
                at = {q: int(share.index[(share >= q).to_numpy()][0].day_of_year) for q in (0.05, 0.5, 0.95)}
                rows.append({"flower": flower, "city": city, "lat": lat, "lon": lon, "region": region, "year": year, "photos": n,
                             "first": at[0.05], "middle": at[0.5], "last": at[0.95]})
        print(f"{flower}: {sum(r['flower'] == flower for r in rows)} city-years", flush=True)
    return pd.DataFrame(rows)


def honeysuckle_leaves(min_photos: int = 15) -> pd.DataFrame:
    """First spring photos of Amur honeysuckle in leaf, by city and year (5th percentile, February to May)."""
    rows = []
    for city, (lat, lon, _) in cities().items():
        c = inaturalist.daily_counts(82342, lat=lat, lng=lon, radius_km=rf.RADIUS_KM, start="2017-01-01", end="2026-12-10",
                                     annotation="green_leaves", quality_grade="research,needs_id", cache_dir=cp.CACHE).sort_index()
        for year in range(2017, 2027):
            g = c[(c.index >= f"{year}-02-01") & (c.index <= f"{year}-05-31")]
            if (n := int(g.sum())) >= min_photos:
                first = g.index[(g.cumsum() >= 0.05 * n).to_numpy()][0].day_of_year
                rows.append({"city": city, "lat": lat, "lon": lon, "year": year, "photos": n, "first": int(first)})
    return pd.DataFrame(rows)


def leafout() -> pd.DataFrame:
    rows = []
    for name, sid in WOODY.items():
        d = npn.individual_phenometrics([sid], "2009-01-01", "2026-12-10", cache_dir=cp.CACHE)
        d = d[d.state.isin(STATES) & d.first_yes.dt.month.between(1, 6) & d.numdays_since_prior_no.between(0, 14)]
        d = d.assign(year=d.first_yes.dt.year, doy=d.first_yes.dt.day_of_year, phase=d.phenophase_description.str.lower())
        for phase in PHASES:
            g = d[d.phase.str.startswith(phase)].sort_values("doy").drop_duplicates(["individual_id", "year"])  # first of that year
            rows.append(pd.DataFrame({"species": name, "phase": phase, "plant": g.individual_id, "lat": g.latitude, "lon": g.longitude,
                                      "state": g.state, "year": g.year, "doy": g.doy, "gap": g.numdays_since_prior_no}))
    return pd.concat([plausible(r) for r in rows if len(r) >= 20], ignore_index=True)


def plausible(d: pd.DataFrame, limit: float = 3.0) -> pd.DataFrame:
    """Drop records far from the species' usual date for the latitude: more than ``limit`` robust standard
    deviations (1.48 x median absolute deviation) from a line fitted by medians, twice. A honeysuckle
    reported leafing out in June is regrowth or a slip, not spring. The rule is the same for every species."""
    for _ in range(2):
        third = pd.qcut(d.lat.rank(method="first"), 3, labels=False)  # resistant line through the medians of thirds
        x, y = d.lat.groupby(third).median(), d.doy.groupby(third).median()
        b = (y[2] - y[0]) / max(x[2] - x[0], 0.5)
        r = d.doy - (y + b * (d.lat.median() - x)).mean() - b * (d.lat - d.lat.median())
        r = r - r.median()
        d = d[r.abs() <= limit * max(1.48 * r.abs().median(), 3.0)]
    return d


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    leaf = leafout()
    leaf.to_csv(OUT / "leafout.csv", index=False)
    print(leaf.groupby(["species", "phase"]).agg(records=("doy", "size"), plants=("plant", "nunique"), median=("doy", "median")).to_string(), flush=True)
    h = honeysuckle_leaves()
    h.to_csv(OUT / "honeysuckle_leaf_photos.csv", index=False)
    print(len(h), "honeysuckle leaf city-years at", h.city.nunique(), "cities", flush=True)
    b = blooms()
    b.to_csv(OUT / "blooms.csv", index=False)
    print(len(b), "bloom city-years")
