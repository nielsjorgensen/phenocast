"""Ontario and Quebec census divisions (Statistics Canada, 2021), as county-like units.

Reads Statistics Canada's census division boundary file (lcd_000b21a_e.shp; Open
Government Licence - Canada; NAD83 Statistics Canada Lambert, Latin-1 attributes), keeps
Ontario (PRUID 35) and Quebec (24), simplifies in the file's metre-based projection and
converts to longitude/latitude.

Units are keyed "CA" + CDUID (e.g. "CA3520" for Toronto) so they never collide with US
county FIPS codes. Needs the optional tools pyshp, shapely and pyproj ([maps] extra).
"""

from __future__ import annotations

from pathlib import Path

import pyproj
import shapefile
from shapely.geometry import shape
from shapely.ops import transform

PROVINCES = {"35": "ON", "24": "QC"}
CD_TYPES = {  # Statistics Canada census division types, as shown to readers
    "CTY": "County", "CDR": "Census division", "TÉ": "Equivalent territory", "DIS": "District",
    "RM": "Regional municipality", "UC": "United counties", "DM": "District municipality",
    "MRC": "Regional county municipality",
}
SIMPLIFY_M = 250.0  # before projection; the map builder simplifies further


def load(shp: Path):
    """Yield (geoid, name, province, geometry in lon/lat) for Ontario and Quebec."""
    reader = shapefile.Reader(str(shp), encoding="latin-1")
    crs = pyproj.CRS.from_wkt(Path(shp).with_suffix(".prj").read_text())
    to_lonlat = pyproj.Transformer.from_crs(crs, "EPSG:4326", always_xy=True).transform
    for i, rec in enumerate(reader.iterRecords()):
        if rec["PRUID"] not in PROVINCES:
            continue
        geom = shape(reader.shape(i).__geo_interface__).simplify(SIMPLIFY_M, preserve_topology=True)
        name = f"{rec['CDNAME']} ({CD_TYPES.get(rec['CDTYPE'], rec['CDTYPE'])})"
        yield f"CA{rec['CDUID']}", name, PROVINCES[rec["PRUID"]], transform(to_lonlat, geom)
