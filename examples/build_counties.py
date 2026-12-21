"""Build a forecast species' county list (run when a species is added or its area changes).

Counties whose Census interior point lies inside the area the species' threshold was tested
in (forecast_species.py), with whether the species is recorded there and the year of the
first record, read from an invasive-plant-registry database (GBIF and USGS records by
county).

With a Statistics Canada census division file, Ontario and Quebec divisions inside the same
span are added (keyed "CA" + CDUID); the registry has no Canadian records, so they are
marked "no records available".

Writes examples/data/counties_<species>.csv:
    state, geoid, name, lat, lon, recorded (1 yes, 0 no, -1 not matched: Connecticut
    planning regions, -2 no records available: Canada), first_year

Run:  cd examples && ../.venv/bin/python build_counties.py <species key> <2024_Gaz_counties_national.txt> <registry.db> [lcd_000b21a_e.shp]
"""

from __future__ import annotations

import sqlite3
import sys
from pathlib import Path

import pandas as pd

from forecast_species import BY_KEY, ForecastSpecies


# Counties whose Census interior point lies far out in a lake, where the live weather service returns
# lake temperatures: a point on land in the same county instead.
LAND_POINTS = {
    "26029": (45.27, -85.15),  # Charlevoix County, MI (Lake Michigan)
    "26089": (44.90, -85.80),  # Leelanau County, MI (Lake Michigan)
    "50013": (44.97, -73.29),  # Grand Isle County, VT (Lake Champlain)
}


def canada(shp: Path, sp: ForecastSpecies) -> pd.DataFrame:
    from canada_divisions import load  # needs the [maps] extra

    rows = []
    for geoid, name, prov, geom in load(shp):
        pt = geom.representative_point()
        rows.append({"state": prov, "geoid": geoid, "name": name, "lat": round(pt.y, 6), "lon": round(pt.x, 6),
                     "recorded": -2, "first_year": pd.NA})
    df = pd.DataFrame(rows)
    return df[df.lat.between(*sp.lat) & df.lon.between(*sp.lon)]


def main(sp: ForecastSpecies, gazetteer: Path, registry: Path, canada_shp: Path | None = None):
    gaz = pd.read_csv(gazetteer, sep="\t", dtype={"GEOID": str})
    gaz.columns = [c.strip() for c in gaz.columns]
    gaz = gaz.rename(columns={"USPS": "state", "GEOID": "geoid", "NAME": "name", "INTPTLAT": "lat", "INTPTLONG": "lon"})
    for geoid, (lat, lon) in LAND_POINTS.items():
        gaz.loc[gaz.geoid == geoid, ["lat", "lon"]] = lat, lon
    dom = gaz[gaz.lat.between(*sp.lat) & gaz.lon.between(*sp.lon)][["state", "geoid", "name", "lat", "lon"]].copy()

    db = sqlite3.connect(f"file:{registry}?mode=ro", uri=True)
    present = {cid[-5:] for (cid,) in db.execute(
        "SELECT DISTINCT county_id FROM county_status WHERE taxon_id = ? AND status IN ('present', 'pioneer')", (sp.registry_taxon,))}
    first = {cid[-5:]: y for cid, y in db.execute(
        "SELECT county_id, min(first_year) FROM v_county_first_record WHERE taxon_id = ? GROUP BY 1", (sp.registry_taxon,))}
    dom["recorded"] = dom.geoid.isin(present).astype(int)
    dom["first_year"] = dom.geoid.map(first).astype("Int64")
    # Connecticut switched to planning regions in 2022; the county records do not match their ids
    dom.loc[dom.state == "CT", "recorded"] = -1
    if canada_shp is not None:
        dom = pd.concat([dom, canada(canada_shp, sp)], ignore_index=True)
        dom["first_year"] = dom["first_year"].astype("Int64")
    dom = dom.sort_values("geoid")
    dom.to_csv(sp.counties_file, index=False)
    print(f"{len(dom)} counties in {dom.state.nunique()} states "
          f"({(dom.recorded == 1).sum()} with {sp.name} recorded) -> {sp.counties_file}")
    print(dom.groupby("state").agg(n=("geoid", "size"), recorded=("recorded", "sum")).T.to_string())


if __name__ == "__main__":
    if len(sys.argv) not in (4, 5) or sys.argv[1] not in BY_KEY:
        sys.exit(__doc__)
    main(BY_KEY[sys.argv[1]], *(Path(a) for a in sys.argv[2:]))
