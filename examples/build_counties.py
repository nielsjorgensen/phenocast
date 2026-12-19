"""Build the county list for the range-wide garlic mustard forecast (run when the domain changes).

Counties whose Census interior point lies inside the span the range-wide threshold was
fitted on (about 35-47 N, east of 97 W), with whether garlic mustard is recorded there and
the year of the first record, read from an invasive-plant-registry database (GBIF and USGS
records by county).

With a Statistics Canada census division file, Ontario and Quebec divisions inside the same
span are added (keyed "CA" + CDUID); the registry has no Canadian records, so they are
marked "no records available".

Writes examples/data/counties_garlic_mustard.csv:
    state, geoid, name, lat, lon, recorded (1 yes, 0 no, -1 not matched: Connecticut
    planning regions, -2 no records available: Canada), first_year

Run:  cd examples && ../.venv/bin/python build_counties.py <2024_Gaz_counties_national.txt> <registry.db> [lcd_000b21a_e.shp]
"""

from __future__ import annotations

import sqlite3
import sys
from pathlib import Path

import pandas as pd

LAT = (35.0, 47.0)
LON = (-97.0, -66.0)
TAXON = "tx:ALPE4"  # registry id for Alliaria petiolata
OUT = Path(__file__).parent / "data" / "counties_garlic_mustard.csv"


def canada(shp: Path) -> pd.DataFrame:
    from canada_divisions import load  # needs the [maps] extra

    rows = []
    for geoid, name, prov, geom in load(shp):
        pt = geom.representative_point()
        rows.append({"state": prov, "geoid": geoid, "name": name, "lat": round(pt.y, 6), "lon": round(pt.x, 6),
                     "recorded": -2, "first_year": pd.NA})
    df = pd.DataFrame(rows)
    return df[df.lat.between(*LAT) & df.lon.between(*LON)]


def main(gazetteer: Path, registry: Path, canada_shp: Path | None = None):
    gaz = pd.read_csv(gazetteer, sep="\t", dtype={"GEOID": str})
    gaz.columns = [c.strip() for c in gaz.columns]
    gaz = gaz.rename(columns={"USPS": "state", "GEOID": "geoid", "NAME": "name", "INTPTLAT": "lat", "INTPTLONG": "lon"})
    dom = gaz[gaz.lat.between(*LAT) & gaz.lon.between(*LON)][["state", "geoid", "name", "lat", "lon"]].copy()

    db = sqlite3.connect(f"file:{registry}?mode=ro", uri=True)
    present = {cid[-5:] for (cid,) in db.execute(
        "SELECT DISTINCT county_id FROM county_status WHERE taxon_id = ? AND status IN ('present', 'pioneer')", (TAXON,))}
    first = {cid[-5:]: y for cid, y in db.execute(
        "SELECT county_id, min(first_year) FROM v_county_first_record WHERE taxon_id = ? GROUP BY 1", (TAXON,))}
    dom["recorded"] = dom.geoid.isin(present).astype(int)
    dom["first_year"] = dom.geoid.map(first).astype("Int64")
    # Connecticut switched to planning regions in 2022; the county records do not match their ids
    dom.loc[dom.state == "CT", "recorded"] = -1
    if canada_shp is not None:
        dom = pd.concat([dom, canada(canada_shp)], ignore_index=True)
        dom["first_year"] = dom["first_year"].astype("Int64")
    dom = dom.sort_values("geoid")
    dom.to_csv(OUT, index=False)
    print(f"{len(dom)} counties in {dom.state.nunique()} states "
          f"({(dom.recorded == 1).sum()} with garlic mustard recorded) -> {OUT}")
    print(dom.groupby("state").agg(n=("geoid", "size"), recorded=("recorded", "sum")).T.to_string())


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    main(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]) if len(sys.argv) == 4 else None)
