"""What is fixed before spring 2027: the places the published forecasts are scored at, and the ten models waiting for their one test.

Rules: docs/SCORE_2027_PROTOCOL.md (published forecasts) and docs/RANGE_PROTOCOL.md, rules 10-14 (the ten species).

Run once, before the season:  cd examples && ../.venv/bin/python spring_2027.py <cb_2024_us_county_500k.shp> <lcd_000b21a_e.shp>
Writes data/score_places_2027.csv and data/test_models_2027.csv; it refuses to replace either.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

from forecast_species import DATA, SPECIES

PLACES, MODELS = DATA / "score_places_2027.csv", DATA / "test_models_2027.csv"
# key: (common name, scientific name, iNaturalist id, closing date, fit file under output/, its key there, photos)
TEN = {
    "garden_valerian": ("Garden valerian", "Valeriana officinalis", 56160, "08-31", "north_fit_summary.csv", "garden_valerian", "east"),
    "goutweed": ("Goutweed", "Aegopodium podagraria", 51741, "08-31", "north_fit_summary.csv", "goutweed", "east"),
    "chinese_wisteria": ("Chinese wisteria", "Wisteria sinensis", 127306, "06-30", "north_fit_summary.csv", "chinese_wisteria", "east"),
    "chinese_privet": ("Chinese privet", "Ligustrum sinense", 128769, "07-15", "south_fit/summary.csv", "LISI", "south"),
    "japanese_spiraea": ("Japanese spiraea", "Spiraea japonica", 125790, "08-15", "south_fit/summary.csv", "SPJA", "south"),
    "spreading_hedge_parsley": ("Spreading hedge parsley", "Torilis arvensis", 56846, "07-31", "south_fit/summary.csv", "TOAR", "south"),
    "chinaberry": ("Chinaberry", "Melia azedarach", 53720, "06-30", "texas_fit/summary.csv", "MEAZ", "texas"),
    "leafy_spurge_virgata": ("Leafy spurge", "Euphorbia virgata", 77120, "08-31", None, None, "east"),
    "west_houndstongue": ("Houndstongue", "Cynoglossum officinale", 48152, "10-15", "west2/summary_labelled.csv", "houndstongue", "west"),
    "west_orange_hawkweed": ("Orange hawkweed", "Pilosella aurantiaca", 711103, "10-15", "west2/summary_labelled.csv", "orange_hawkweed", "west"),
}


def shapes(us: Path, ca: Path):
    """(outline, forecast place id) of every US county and every census division of Ontario and Quebec."""
    import pyproj
    import shapefile
    from shapely.geometry import shape
    from shapely.ops import transform  # as in build_west_points.py
    out = []
    r = shapefile.Reader(str(us))
    for i, rec in enumerate(r.iterRecords()):
        out.append((shape(r.shape(i).__geo_interface__), rec["GEOID"], rec["NAMELSAD"]))
    r = shapefile.Reader(str(ca), encoding="latin-1")
    ll = pyproj.Transformer.from_crs(pyproj.CRS.from_wkt(ca.with_suffix(".prj").read_text()), "EPSG:4326", always_xy=True).transform
    for i, rec in enumerate(r.iterRecords()):
        if rec["PRUID"] in ("35", "24"):
            out.append((transform(ll, shape(r.shape(i).__geo_interface__).simplify(200)), f"CA{rec['CDUID']}", rec["CDNAME"]))
    return out


def places(us: Path, ca: Path) -> pd.DataFrame:
    """Species, city and the county whose published forecast is scored there."""
    import species_fit as spf
    from shapely.geometry import Point
    from shapely.strtree import STRtree
    polys = shapes(us, ca)
    tree, rows = STRtree([p[0] for p in polys]), []
    county = {}
    for city, (lat, lon, _) in spf.sites("dense").items():
        i = int(tree.nearest(Point(lon, lat)))  # the county it lies in; the nearest one for a point just offshore
        county[city] = polys[i][1:]
    for sp in SPECIES:
        table = pd.read_csv(sp.counties_file, dtype={"geoid": str}).set_index("geoid")
        if sp.points:
            rows += [{"species": sp.slug, "place": g, "geoid": g, "county": r["name"], "region": sp.area, "lat": r.lat, "lon": r.lon, "elev_m": round(r.elev_ft / 3.281)}
                     for g, r in table.iterrows()]
            continue
        for city, (lat, lon, region) in spf.sites("dense").items():
            geoid, name = county[city]
            if geoid in table.index:
                rows.append({"species": sp.slug, "place": city, "geoid": geoid, "county": name, "region": region, "lat": lat, "lon": lon, "elev_m": pd.NA})
    return pd.DataFrame(rows)


def models() -> pd.DataFrame:
    """The ten models as they stood on 2026-12-26, with the range error in use then (range_check.py, column ``now``)."""
    import calibrate_plants as cp
    import phenocast as pc
    errors = pd.read_csv(cp.OUT / "range_check.csv").set_index("key").now
    rows = []
    for key, (common, sci, inat, closes, file, name, photos) in TEN.items():
        if file is None:
            e = pc.catalog.get(key, "flowering_onset_range")
            base, start, threshold = e.base, e.start, e.threshold
        else:
            r = pd.read_csv(cp.OUT / file).set_index("key").loc[name]
            base, start, threshold = r["base"] if "base" in r else r.base_F, r.start, r.threshold
        rows.append({"key": key, "common_name": common, "scientific_name": sci, "inaturalist_taxon_id": inat, "area": photos, "closes": closes, "start": start,
                     "base_F": float(base), "threshold_F_days": float(threshold), "model_sd_days": float(errors[key])})
    return pd.DataFrame(rows)


def main(us: str, ca: str):
    for file, make in ((PLACES, lambda: places(Path(us), Path(ca))), (MODELS, models)):
        if file.exists():
            print(f"{file.name} is already fixed: left as it is")
            continue
        d = make()
        d.to_csv(file, index=False)
        print(f"{file.name}: {len(d)} rows")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
