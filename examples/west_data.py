"""Flowering-tagged iNaturalist observations in the West, for western thresholds (west_fit.py).

In the East, photos within 50 km of a city are matched to weather at one point. In the West such
a circle can span thousands of feet of elevation, so this keeps every observation with its own
coordinates and elevation, and west_fit.py only uses those near the weather point's elevation.

Species: plants under strict rules in at least four of the eleven western states (from the
invasive-plant registry) with 200 or more flowering-tagged observations west of 104 W.

Run:  cd examples && ../.venv/bin/python west_data.py observations     # iNaturalist, resumes per species
      cd examples && ../.venv/bin/python west_data.py elevation        # Open Topo Data elevation, resumes
WEST_SET=2 does the same for the ten species of docs/WEST_TEXAS_PROTOCOL.md, in output/west2, WEST_SET=3 for the ten of docs/WEST_PROTOCOL_2.md, in output/west3,
and WEST_SET=4 for the seven of docs/WEST_SOUTH_PROTOCOL_3.md, in output/west4;
WEST_SET=5 is the three of docs/EAST_WEST_PROTOCOL_4.md, in output/west5.
"""

from __future__ import annotations

import csv
import json
import os
import sys
import time
import urllib.parse
import urllib.request

import pandas as pd

import calibrate_plants as cp

OUT = cp.OUT / "west"
LABELS = cp.OUT / "label_flowers" / "west" / "labelled"  # examples/label_flowers/west_label.py
BOX = {"swlat": 31, "swlng": -125.5, "nelat": 51.5, "nelng": -104}
YEARS = (2017, 2025)
SPECIES = [  # key, common name, scientific name, iNaturalist taxon
    ("field_bindweed", "Field bindweed", "Convolvulus arvensis", 53021),
    ("poison_hemlock", "Poison hemlock", "Conium maculatum", 52998),
    ("spotted_knapweed", "Spotted knapweed", "Centaurea stoebe", 76214),
    ("oxeye_daisy", "Oxeye daisy", "Leucanthemum vulgare", 56057),
    ("scotch_broom", "Scotch broom", "Cytisus scoparius", 48538),
    ("canada_thistle", "Canada thistle", "Cirsium arvense", 60132),
    ("st_johns_wort", "Common St. John's wort", "Hypericum perforatum", 56077),
    ("dalmatian_toadflax", "Dalmatian toadflax", "Linaria dalmatica", 77776),
    ("yellow_star_thistle", "Yellow star-thistle", "Centaurea solstitialis", 52588),
    ("common_tansy", "Common tansy", "Tanacetum vulgare", 55971),
    ("puncturevine", "Puncturevine", "Tribulus terrestris", 64238),
    ("purple_loosestrife", "Purple loosestrife", "Lythrum salicaria", 61321),
    ("yellow_flag_iris", "Yellow flag iris", "Iris pseudacorus", 47779),
    ("musk_thistle", "Musk thistle", "Carduus nutans", 76007),
    ("perennial_pepperweed", "Perennial pepperweed", "Lepidium latifolium", 60153),
    ("butter_and_eggs", "Butter-and-eggs", "Linaria vulgaris", 50790),
    ("houndstongue", "Houndstongue", "Cynoglossum officinale", 48152),
    ("hoary_alyssum", "Hoary alyssum", "Berteroa incana", 75762),
    ("saltcedar", "Saltcedar", "Tamarix ramosissima", 56015),
    ("diffuse_knapweed", "Diffuse knapweed", "Centaurea diffusa", 76210),
    ("rush_skeletonweed", "Rush skeletonweed", "Chondrilla juncea", 76300),
    ("black_henbane", "Black henbane", "Hyoscyamus niger", 163951),
    ("sulphur_cinquefoil", "Sulphur cinquefoil", "Potentilla recta", 62211),
    ("scotch_thistle", "Scotch thistle", "Onopordum acanthium", 78259),
]
SET = os.environ.get("WEST_SET", "1")
if SET == "2":  # the ten species of docs/WEST_TEXAS_PROTOCOL.md, on sites built from their own sightings
    TEN = {"musk_thistle", "houndstongue", "puncturevine", "perennial_pepperweed", "butter_and_eggs", "scotch_thistle", "purple_loosestrife", "sulphur_cinquefoil"}
    SPECIES = [s for s in SPECIES if s[0] in TEN] + [("tansy_ragwort", "Tansy ragwort", "Jacobaea vulgaris", 62498),
                                                     ("orange_hawkweed", "Orange hawkweed", "Pilosella aurantiaca", 711103)]
elif SET == "3":  # the ten species of docs/WEST_PROTOCOL_2.md, on sites built from their own sightings
    AGAIN = {"diffuse_knapweed", "rush_skeletonweed", "black_henbane", "yellow_flag_iris", "hoary_alyssum", "common_tansy"}  # tried on tags alone
    SPECIES = [s for s in SPECIES if s[0] in AGAIN] + [
        ("russian_knapweed", "Russian knapweed", "Rhaponticum repens", 339502),
        ("dyers_woad", "Dyer's woad", "Isatis tinctoria", 77509),
        ("whitetop", "Whitetop", "Lepidium draba", 63352),
        ("japanese_knotweed", "Japanese knotweed", "Reynoutria japonica", 914922),
    ]
elif SET == "4":  # the seven western species of docs/WEST_SOUTH_PROTOCOL_3.md, on sites built from their own sightings
    SPECIES = [
        ("sticky_snakeroot", "Sticky snakeroot", "Ageratina adenophora", 64114),
        ("maltese_star_thistle", "Maltese star-thistle", "Centaurea melitensis", 57922),
        ("shining_geranium", "Shining geranium", "Geranium lucidum", 77255),
        ("french_broom", "French broom", "Genista monspessulana", 53403),
        ("italian_thistle", "Italian plumeless thistle", "Carduus pycnocephalus", 52990),
        ("sahara_mustard", "Sahara mustard", "Brassica tournefortii", 75870),
        ("yellow_archangel", "Yellow archangel", "Lamium galeobdolon", 204339),
    ]
elif SET == "5":  # the three western species of docs/EAST_WEST_PROTOCOL_4.md, on sites built from their own sightings
    SPECIES = [
        ("himalayan_blackberry", "Himalayan blackberry", "Rubus armeniacus", 61317),
        ("russian_olive", "Russian olive", "Elaeagnus angustifolia", 64694),
        ("silverleaf_nightshade", "Silverleaf nightshade", "Solanum elaeagnifolium", 79137),
    ]
if SET != "1":
    OUT, LABELS = cp.OUT / f"west{SET}", cp.OUT / "label_flowers" / f"west{SET}" / "labelled"
UA = {"User-Agent": "phenocast/0.1 (open-source phenology research)"}


def _get(url: str, params: dict, gap: float) -> dict:
    for attempt in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(url + "?" + urllib.parse.urlencode(params), headers=UA), timeout=40) as r:
                out = json.load(r)
            time.sleep(gap)
            return out
        except Exception as e:  # rate limits and timeouts: back off
            err = e
            time.sleep(15 * (attempt + 1))
    raise RuntimeError(f"{url}: {err}")


def observations(gap: float = 3.0):
    OUT.mkdir(parents=True, exist_ok=True)
    for key, _, _, taxon in SPECIES:
        path = OUT / f"{key}_observations.csv"
        if path.exists():
            continue
        rows, last = [], 0
        while True:
            d = _get("https://api.inaturalist.org/v2/observations", {
                "taxon_id": taxon, **BOX, "term_id": 12, "term_value_id": 13, "quality_grade": "research,needs_id",
                "d1": f"{YEARS[0]}-01-01", "d2": f"{YEARS[1]}-12-31", "order_by": "id", "order": "asc", "id_above": last,
                "per_page": 200, "fields": "id,observed_on,location,positional_accuracy"}, gap)
            for o in d["results"]:
                if o.get("location") and o.get("observed_on"):
                    lat, lon = o["location"].split(",")
                    rows.append([o["id"], o["observed_on"], lat, lon, o.get("positional_accuracy")])
            if len(d["results"]) < 200:
                break
            last = d["results"][-1]["id"]
        with open(f"{path}.tmp", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["id", "observed_on", "lat", "lon", "accuracy_m"])
            w.writerows(rows)
        os.replace(f"{path}.tmp", path)
        print(f"{key}: {len(rows)}", flush=True)


def elevation(gap: float = 1.1):
    """Elevation of every observation, rounded to 0.01 degree (about 1 km) to share requests."""
    path = OUT / "elevation.csv"
    known = pd.read_csv(path, dtype={"cell": str}).set_index("cell").elevation_m.to_dict() if path.exists() else {}
    points = [pd.read_csv(OUT / f"{key}_observations.csv")[["lat", "lon"]] for key, *_ in SPECIES if (OUT / f"{key}_observations.csv").exists()]
    points += [pd.read_csv(f).query("label == 1")[["lat", "lng"]] for f in LABELS.glob("*.csv")]  # photos labelled in flower
    cells = sorted({f"{la:.2f},{lo:.2f}" for d in points for la, lo in d.itertuples(index=False)} - set(known))
    print(f"{len(cells)} cells to look up, {len(known)} known", flush=True)
    for i in range(0, len(cells), 100):
        chunk = [c.split(",") for c in cells[i:i + 100]]
        # public service: at most one request a second, 100 points each, 1,000 requests a day
        d = _get("https://api.opentopodata.org/v1/mapzen", {"locations": "|".join(",".join(c) for c in chunk)}, gap)
        known |= {",".join(c): x["elevation"] for c, x in zip(chunk, d["results"])}
        if i // 100 % 10 == 9 or i + 100 >= len(cells):
            pd.Series(known, name="elevation_m").rename_axis("cell").to_csv(path)
    print(f"{len(known)} elevations", flush=True)


if __name__ == "__main__":
    {"observations": observations, "elevation": elevation}[sys.argv[1]]()
