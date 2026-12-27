"""Range-wide first-flowering thresholds for many invasive plants, with an acceptance test.

For each species, the same method as range_fit.py (garlic mustard):
- onsets: 5th percentile of the year's iNaturalist photos annotated "flowers" (research +
  needs-ID) within 50 km of the range_fit sites (West excluded), 2017-2025, >= 10 photos;
- weather: Daymet at each site; simple degree-days;
- scan: start date (1 Jan, 1 Feb, 1 Mar, 1 Apr) x base (32-50 F), one threshold per config;
- scores: leave-one-year-out (LOYO) and leave-one-region-out (LORO) RMSE, against each
  site's own mean onset day in its other years (local calendar);
- confirmation: Nature's Notebook "Open flowers" onsets (prior "no" within 14 days) with the
  chosen config, where there are enough;
- forecast calibration (accepted species): model error that gives ~80 % coverage of
  10-90 % ranges for forecasts made 15 Mar / 1 Apr / 15 Apr.

A species is accepted when it has >= 30 site-years over >= 5 seasons, its best LOYO RMSE is
below the local calendar's, and its LORO RMSE is within 1.5 days of its LOYO RMSE.

Run:  cd examples && ../.venv/bin/python species_fit.py            # all species
      ../.venv/bin/python species_fit.py wild_parsnip purple_loosestrife
Writes examples/output/species_fit_summary.csv and species_fit/<key>_scan.csv.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import calibrate_plants as cp
import phenocast as pc
import range_fit as rf
from phenocast.sources import inaturalist, npn
from phenocast.validate import observed_onsets

# key, common name, scientific name, iNaturalist id (registry), Nature's Notebook id, window end
SPECIES = [
    ("callery_pear", "Callery pear", "Pyrus calleryana", 119793, 1632, "06-30"),
    ("amur_honeysuckle", "Amur honeysuckle", "Lonicera maackii", 82342, 1246, "07-15"),
    ("tatarian_honeysuckle", "Tatarian honeysuckle", "Lonicera tatarica", 77836, 770, "07-15"),
    ("autumn_olive", "Autumn olive", "Elaeagnus umbellata", 64697, 1857, "07-15"),
    ("japanese_barberry", "Japanese barberry", "Berberis thunbergii", 58727, 1438, "07-15"),
    ("dames_rocket", "Dame's rocket", "Hesperis matronalis", 47697, 1742, "07-31"),
    ("multiflora_rose", "Multiflora rose", "Rosa multiflora", 78882, 1248, "07-31"),
    ("oriental_bittersweet", "Oriental bittersweet", "Celastrus orbiculatus", 64540, 1854, "07-31"),
    ("leafy_spurge", "Leafy spurge", "Euphorbia esula", 162821, 163, "08-31"),
    ("yellow_flag_iris", "Yellow flag iris", "Iris pseudacorus", 47779, None, "08-31"),
    ("japanese_honeysuckle", "Japanese honeysuckle", "Lonicera japonica", 77835, 1247, "08-31"),
    ("tree_of_heaven", "Tree of heaven", "Ailanthus altissima", 57278, 1719, "08-31"),
    ("wild_parsnip", "Wild parsnip", "Pastinaca sativa", 59778, 1827, "09-30"),
    ("musk_thistle", "Musk thistle", "Carduus nutans", 76007, 1726, "09-30"),
    ("canada_thistle", "Canada thistle", "Cirsium arvense", 60132, 156, "09-30"),
    ("crown_vetch", "Crown vetch", "Securigera varia", 127186, None, "09-30"),
    ("spotted_knapweed", "Spotted knapweed", "Centaurea stoebe", 76214, 155, "10-15"),
    ("purple_loosestrife", "Purple loosestrife", "Lythrum salicaria", 61321, 172, "10-15"),
    ("common_teasel", "Common teasel", "Dipsacus fullonum", 56002, None, "10-15"),
    ("common_tansy", "Common tansy", "Tanacetum vulgare", 55971, 2183, "10-15"),
]
# A denser network for species short of data (batch 2): eastern cities spaced so their 50 km
# circles barely overlap each other or the range_fit sites.
EXTRA_SITES = {
    "Eau Claire WI": (44.81, -91.50, "Upper Midwest"), "Wausau WI": (44.96, -89.63, "Upper Midwest"),
    "La Crosse WI": (43.80, -91.24, "Upper Midwest"), "Rochester MN": (44.02, -92.46, "Upper Midwest"),
    "St. Cloud MN": (45.56, -94.16, "Upper Midwest"), "Mankato MN": (44.16, -94.00, "Upper Midwest"),
    "Lansing MI": (42.73, -84.56, "Upper Midwest"), "Saginaw MI": (43.42, -83.95, "Upper Midwest"),
    "Kalamazoo MI": (42.29, -85.59, "Upper Midwest"), "South Bend IN": (41.68, -86.25, "Upper Midwest"),
    "Rockford IL": (42.27, -89.09, "Upper Midwest"), "Peoria IL": (40.69, -89.59, "Upper Midwest"),
    "Champaign IL": (40.12, -88.24, "Upper Midwest"), "Springfield IL": (39.80, -89.65, "Upper Midwest"),
    "Fort Wayne IN": (41.08, -85.14, "Ohio Valley"), "Toledo OH": (41.65, -83.54, "Ohio Valley"),
    "Youngstown OH": (41.10, -80.65, "Ohio Valley"), "Athens OH": (39.33, -82.10, "Ohio Valley"),
    "Huntington WV": (38.42, -82.45, "Southeast"), "Morgantown WV": (39.63, -79.96, "Southeast"),
    "Terre Haute IN": (39.47, -87.41, "Ohio Valley"), "Bowling Green KY": (36.99, -86.44, "Ohio Valley"),
    "Greensboro NC": (36.07, -79.79, "Southeast"), "Raleigh NC": (35.78, -78.64, "Southeast"),
    "Charlotte NC": (35.23, -80.84, "Southeast"), "Lynchburg VA": (37.41, -79.14, "Southeast"),
    "Norfolk VA": (36.85, -76.29, "Southeast"), "Johnson City TN": (36.31, -82.35, "Southeast"),
    "Memphis TN": (35.15, -90.05, "Southeast"), "Jackson TN": (35.61, -88.81, "Southeast"),
    "Winchester VA": (39.19, -78.16, "Southeast"), "Harrisonburg VA": (38.45, -78.87, "Southeast"),
    "Hagerstown MD": (39.64, -77.72, "Southeast"),
    "Scranton PA": (41.41, -75.66, "Northeast"), "Allentown PA": (40.60, -75.49, "Northeast"),
    "Erie PA": (42.13, -80.09, "Northeast"), "Binghamton NY": (42.10, -75.92, "Northeast"),
    "Utica NY": (43.10, -75.23, "Northeast"), "Poughkeepsie NY": (41.70, -73.92, "Northeast"),
    "Concord NH": (43.21, -71.54, "Northeast"),
    "Bangor ME": (44.80, -68.77, "Northeast"), "Watertown NY": (43.97, -75.91, "Northeast"),
    "Topeka KS": (39.05, -95.68, "Plains"), "Springfield MO": (37.21, -93.29, "Plains"),
    "Joplin MO": (37.08, -94.51, "Plains"), "Fayetteville AR": (36.06, -94.16, "Plains"),
    "Davenport IA": (41.52, -90.58, "Plains"), "Waterloo IA": (42.49, -92.34, "Plains"),
    "Sioux City IA": (42.50, -96.40, "Plains"), "Fargo ND": (46.88, -96.79, "Plains"),
    "Sherbrooke QC": (45.40, -71.89, "Canada"), "Trois-Rivieres QC": (46.35, -72.55, "Canada"),
    "Kitchener ON": (43.45, -80.49, "Canada"), "Barrie ON": (44.39, -79.69, "Canada"),
    "Windsor ON": (42.31, -83.04, "Canada"), "Peterborough ON": (44.30, -78.32, "Canada"),
    "Sudbury ON": (46.49, -80.99, "Canada"),
}

STARTS = ("01-01", "02-01", "03-01", "04-01")
BASES = (32, 35, 38, 41, 44, 47, 50)
MIN_SITE_YEARS, MIN_SEASONS, LORO_SLACK = 30, 5, 1.5
# Batch-1 species short of data are re-tried on the dense network; batch 2 is added from the
# data ranking (see VALIDATION.md). Each entry: key -> settings.
DEFAULT = {"annotation": "flowers", "stage": "flowering_onset_range", "npn_phenophase": "Open flowers", "network": "base"}
SETTINGS = {k: dict(DEFAULT) for k, *_ in SPECIES}
RESCUE = ["callery_pear", "tatarian_honeysuckle", "japanese_barberry", "oriental_bittersweet", "yellow_flag_iris",
          "tree_of_heaven", "wild_parsnip", "musk_thistle", "common_teasel", "leafy_spurge"]
for k in RESCUE:
    SETTINGS[k]["network"] = "dense"
# Batch 2 (2026-12-19): regulated species with the most flowering-annotated iNaturalist photos in
# the eastern domain. Horsenettle is native to the southeast but regulated as a weed in 33 states.
# Dense network throughout.
BATCH2 = [
    ("lesser_celandine", "Lesser celandine", "Ficaria verna", 204321, 1249, "05-31"),
    ("coltsfoot", "Coltsfoot", "Tussilago farfara", 56222, None, "05-15"),
    ("yellow_rocket", "Yellow rocket", "Barbarea vulgaris", 56126, 807, "06-30"),
    ("norway_maple", "Norway maple", "Acer platanoides", 54763, 779, "05-31"),
    ("wild_chervil", "Wild chervil", "Anthriscus sylvestris", 124544, None, "07-15"),
    ("oxeye_daisy", "Oxeye daisy", "Leucanthemum vulgare", 56057, 908, "08-31"),
    ("poison_hemlock", "Poison hemlock", "Conium maculatum", 52998, None, "08-31"),
    ("morrows_honeysuckle", "Morrow's honeysuckle", "Lonicera morrowii", 59773, 1471, "07-15"),
    ("glossy_buckthorn", "Glossy buckthorn", "Frangula alnus", 55972, 1871, "08-31"),
    ("border_privet", "Border privet", "Ligustrum obtusifolium", 204160, None, "07-31"),
    ("orange_hawkweed", "Orange hawkweed", "Pilosella aurantiaca", 711103, 892, "08-31"),
    ("sulphur_cinquefoil", "Sulphur cinquefoil", "Potentilla recta", 62211, None, "08-31"),
    ("st_johns_wort", "Common St. John's wort", "Hypericum perforatum", 56077, None, "09-15"),
    ("pale_swallowwort", "Pale swallow-wort", "Vincetoxicum rossicum", 632667, None, "08-31"),
    ("wild_carrot", "Wild carrot", "Daucus carota", 76610, 847, "10-15"),
    ("butter_and_eggs", "Butter-and-eggs", "Linaria vulgaris", 50790, None, "10-15"),
    ("bull_thistle", "Bull thistle", "Cirsium vulgare", 52989, 714, "10-15"),
    ("horsenettle", "Horsenettle", "Solanum carolinense", 52899, 2174, "10-15"),
    ("field_bindweed", "Field bindweed", "Convolvulus arvensis", 53021, None, "10-15"),
    ("japanese_knotweed", "Japanese knotweed", "Reynoutria japonica", 914922, 184, "10-31"),
    # leaf-out trials (iNaturalist "breaking leaf buds"; Nature's Notebook "Breaking leaf buds")
    ("norway_maple_leafout", "Norway maple", "Acer platanoides", 54763, 779, "06-15"),
    ("common_buckthorn_leafout", "Common buckthorn", "Rhamnus cathartica", 54811, 89, "06-15"),
]
for k, *_ in BATCH2:
    SETTINGS[k] = dict(DEFAULT, network="dense")
# Batch 3 (2026-12-20): only with labelled photos (see examples/label_flowers).
BATCH3 = [("bells_honeysuckle", "Bell's honeysuckle", "Lonicera x bella", 170851, None, "07-15")]
SETTINGS["bells_honeysuckle"] = dict(DEFAULT, network="dense")
# Batch 4 (2026-12-23): heavily regulated species not tried before; too few tagged photos so far.
BATCH4 = [
    ("flowering_rush", "Flowering rush", "Butomus umbellatus", 60462, None, "09-30"),
    ("plumeless_thistle", "Plumeless thistle", "Carduus acanthoides", 76006, None, "10-15"),
    ("kudzu", "Kudzu", "Pueraria montana", 62671, None, "10-31"),
    ("common_reed", "Common reed", "Phragmites australis", 64237, None, "10-31"),
]
# Batch 5 (2026-12-23): the next most regulated species with visible flowers, from labelled photos. iNaturalist
# files North American leafy spurge under Euphorbia virgata (the registry and USDA use E. esula).
BATCH5 = [
    ("leafy_spurge_virgata", "Leafy spurge", "Euphorbia virgata", 77120, None, "08-31"),
    ("european_frogbit", "European frog-bit", "Hydrocharis morsus-ranae", 81600, None, "09-30"),
    ("houndstongue", "Hound's-tongue", "Cynoglossum officinale", 48152, None, "08-31"),
    ("black_swallowwort", "Black swallow-wort", "Vincetoxicum nigrum", 208963, None, "08-31"),
    ("cutleaf_teasel", "Cutleaf teasel", "Dipsacus laciniatus", 117438, None, "10-15"),
    ("perennial_sowthistle", "Perennial sow-thistle", "Sonchus arvensis", 79156, None, "10-15"),
    ("cypress_spurge", "Cypress spurge", "Euphorbia cyparissias", 55766, None, "07-31"),
    ("himalayan_balsam", "Himalayan balsam", "Impatiens glandulifera", 47892, None, "10-15"),
]
# Batch 6 (2026-12-23): the next most regulated species with visible flowers and at least 40 flowering and 40 other
# tags in the East (common tansy, in SPECIES above, is run again from labelled photos). Giant hogweed has 28 other tags; hoary alyssum was the reserve.
BATCH6 = [
    ("common_buckthorn", "Common buckthorn", "Rhamnus cathartica", 54811, 89, "07-15"),
    ("burning_bush", "Burning bush", "Euonymus alatus", 117433, None, "07-15"),
    ("common_barberry", "Common barberry", "Berberis vulgaris", 75758, None, "07-15"),
    ("vipers_bugloss", "Viper's bugloss", "Echium vulgare", 56174, None, "09-30"),
    ("sericea_lespedeza", "Sericea lespedeza", "Lespedeza cuneata", 164566, None, "10-31"),
    ("garden_loosestrife", "Garden loosestrife", "Lysimachia vulgaris", 62338, None, "08-31"),
    ("narrowleaf_bittercress", "Narrowleaf bittercress", "Cardamine impatiens", 159836, None, "07-15"),
    ("wine_raspberry", "Wine raspberry", "Rubus phoenicolasius", 84227, None, "07-31"),
    ("giant_hogweed", "Giant hogweed", "Heracleum mantegazzianum", 130228, None, "08-31"),
    ("hoary_alyssum", "Hoary alyssum", "Berteroa incana", 75762, None, "10-15"),
]
# Batch 7 (2026-12-23): untried species under strict rules in at least three states with 300 or more flowering-tagged photos in the East.
# Coatbuttons, water hyacinth and alligatorweed also qualify but flower most of the year, so a first date means little.
BATCH7 = [
    ("puncturevine", "Puncturevine", "Tribulus terrestris", 64238, None, "10-31"),
    ("chinese_wisteria", "Chinese wisteria", "Wisteria sinensis", 127306, None, "06-30"),
    ("goutweed", "Goutweed", "Aegopodium podagraria", 51741, None, "08-31"),
    ("reed_canarygrass", "Reed canary grass", "Phalaris arundinacea", 63337, None, "08-31"),
    ("black_locust", "Black locust", "Robinia pseudoacacia", 56088, None, "07-15"),
    ("horseweed", "Horseweed", "Erigeron canadensis", 76907, None, "10-31"),
    ("water_forgetmenot", "Water forget-me-not", "Myosotis scorpioides", 49130, None, "09-30"),
    ("meadow_hawkweed", "Meadow hawkweed", "Pilosella caespitosa", 711086, None, "08-31"),
    ("false_indigo", "False indigo-bush", "Amorpha fruticosa", 57356, None, "07-31"),
    ("chinese_tallow", "Chinese tallow", "Triadica sebifera", 79388, None, "07-31"),
    ("moneywort", "Moneywort", "Lysimachia nummularia", 51809, None, "08-31"),
    ("brown_knapweed", "Brown knapweed", "Centaurea jacea", 55713, None, "10-15"),
    ("floating_primrose", "Floating primrose-willow", "Ludwigia peploides", 60220, None, "10-15"),
    ("european_privet", "European privet", "Ligustrum vulgare", 119805, None, "07-31"),
]
# Batch 8 (2026-12-26): docs/EAST_WEST_PROTOCOL_4.md.
BATCH8 = [
    ("giant_knotweed", "Giant knotweed", "Reynoutria sachalinensis", 593040, None, "10-15"),
    ("japanese_angelica_tree", "Japanese angelica tree", "Aralia elata", 158549, None, "10-15"),
    ("hairy_willowherb", "Hairy willowherb", "Epilobium hirsutum", 84517, None, "10-15"),
    ("garden_valerian", "Garden valerian", "Valeriana officinalis", 56160, None, "08-31"),
    ("incised_fumewort", "Incised fumewort", "Corydalis incisa", 447077, None, "05-31"),
    ("velvetleaf", "Velvetleaf", "Abutilon theophrasti", 60214, None, "10-31"),
    ("amur_maple", "Amur maple", "Acer ginnala", 123638, None, "06-30"),
]
# Chosen for the South by county records rather than by regulation (south_fit.py); too few people's tags to fit or test without classified photos.
SOUTH = [
    ("chinese_privet", "Chinese privet", "Ligustrum sinense", 128769, None, "07-15"),
    ("chinaberry", "Chinaberry", "Melia azedarach", 53720, None, "06-30"),
    ("nandina", "Nandina", "Nandina domestica", 127010, None, "07-31"),
    ("princess_tree", "Princess tree", "Paulownia tomentosa", 119792, None, "06-30"),
]
for k, *_ in BATCH4 + BATCH5 + BATCH6 + BATCH7 + BATCH8 + SOUTH:
    SETTINGS[k] = dict(DEFAULT, network="dense")
LABELS_DIR = Path(os.environ.get("LABEL_DIR", cp.OUT / "label_flowers" / "scale")) / "labelled"
# drop early strays: records more than this many days ahead of the rest (as in west_fit.py)
STRAY_GAP_DAYS = 21
# classified photos left out after viewing every isolated first photo (rule 3 of docs/SOUTH_PROTOCOL.md; reasons in VALIDATION.md)
EXCLUDE: set[int] = {42898726, 76728283, 204449577, 146903538, 217181765}
for k in ("norway_maple_leafout", "common_buckthorn_leafout"):
    SETTINGS[k].update(annotation="breaking_leaf_buds", stage="leafout_onset_range", npn_phenophase="Breaking leaf buds")
OUT = cp.OUT / "species_fit"


# Cities of about 100,000 or more in Texas and Oklahoma, largest first; sites() keeps those 70 km or more from the others (docs/WEST_TEXAS_PROTOCOL.md)
TEXAS_CITIES = {
    "Houston TX": (29.76, -95.37), "San Antonio TX": (29.42, -98.49), "Dallas TX": (32.78, -96.80), "Austin TX": (30.27, -97.74), "Fort Worth TX": (32.76, -97.33),
    "Oklahoma City OK": (35.47, -97.52), "El Paso TX": (31.76, -106.49), "Tulsa OK": (36.15, -95.99), "Corpus Christi TX": (27.80, -97.40),
    "Lubbock TX": (33.58, -101.86), "Laredo TX": (27.51, -99.51), "Amarillo TX": (35.20, -101.83), "Brownsville TX": (25.90, -97.50),
    "Killeen TX": (31.12, -97.73), "McAllen TX": (26.20, -98.23), "Waco TX": (31.55, -97.15), "Midland TX": (32.00, -102.08), "Abilene TX": (32.45, -99.73),
    "Beaumont TX": (30.08, -94.13), "Odessa TX": (31.85, -102.37), "Wichita Falls TX": (33.91, -98.49), "San Angelo TX": (31.46, -100.44)}


def _km(lat, lon, lat2, lon2):
    a = np.sin(np.radians(lat2 - lat) / 2) ** 2 + np.cos(np.radians(lat)) * np.cos(np.radians(lat2)) * np.sin(np.radians(lon2 - lon) / 2) ** 2
    return 2 * 6371 * np.arcsin(np.sqrt(a))


def sites(network: str) -> dict:
    base = {k: v for k, v in rf.SITES.items() if v[2] != "West"}
    if network == "dense":  # SITES=south or texas: the labelling scripts, for southern and Texas species
        network = os.environ.get("SITES", "dense")
    out = {**base, **EXTRA_SITES} if network in ("dense", "south", "texas") else base
    if network in ("south", "texas"):
        from south_check import CITIES
        for city, (lat, lon) in CITIES.items():
            if min(_km(lat, lon, a, b) for a, b, _ in out.values()) >= 70:
                out[city] = (lat, lon, "Gulf South" if city[-2:] in {"AL", "MS", "LA", "AR", "TX"} else "Atlantic South")
    if network == "texas":
        for city, (lat, lon) in TEXAS_CITIES.items():
            if min(_km(lat, lon, a, b) for a, b, _ in out.values()) >= 70:
                out[city] = (lat, lon, "Texas and Oklahoma")
    return out


def inat_onsets(inat_id: int, window_end: str, annotation: str = "flowers", network: str = "base") -> pd.DataFrame:
    rows = []
    for name, (lat, lon, region) in sites(network).items():
        counts = inaturalist.daily_counts(inat_id, lat=lat, lng=lon, radius_km=rf.RADIUS_KM, start=f"{rf.YEARS[0]}-01-01",
                                          end="2026-12-10", annotation=annotation, quality_grade="research,needs_id",
                                          cache_dir=cp.CACHE)
        for season, r in observed_onsets(counts, q=0.05, window_end=window_end, min_obs=10, max_gap_days=STRAY_GAP_DAYS).iterrows():
            # An onset in the window's first week is censored (plants already in flower on 1 January,
            # as lesser celandine sometimes is in the Carolinas): it is not a first-flowering date.
            if rf.YEARS[0] <= season <= rf.YEARS[1] and r.onset.day_of_year > 7:
                rows.append({"site": name, "lat": lat, "lon": lon, "region": region, "season": int(season),
                             "onset": r.onset})
    return pd.DataFrame(rows)


def labelled_onsets(key: str, window_end: str, col: str = "label") -> pd.DataFrame:
    """Onsets from photos labelled in flower by examples/label_flowers (``col``: "label" = people's
    tags where present and the classifier elsewhere; "flowering" = tags only; "model_label" = classifier only)."""
    lab = pd.read_csv(LABELS_DIR / f"{key}.csv", parse_dates=["observed_on"])
    lab = lab[~lab.id.isin(EXCLUDE)]
    rows = []
    for name, (lat, lon, region) in sites("dense").items():
        g = lab[(lab.site == name) & (lab[col] == 1)].drop_duplicates("id")
        if g.empty:
            continue
        counts = g.observed_on.value_counts().sort_index()
        for season, r in observed_onsets(counts, q=0.05, window_end=window_end, min_obs=10, max_gap_days=STRAY_GAP_DAYS).iterrows():
            if rf.YEARS[0] <= season <= rf.YEARS[1] and r.onset.day_of_year > 7:
                rows.append({"site": name, "lat": lat, "lon": lon, "region": region, "season": int(season),
                             "onset": r.onset, "n_obs": int(r.n_obs)})
    return pd.DataFrame(rows)


def npn_onsets(npn_id: int, phenophase: str = "Open flowers") -> pd.DataFrame:
    records = npn.individual_phenometrics([npn_id], f"{rf.YEARS[0]}-01-01", f"{rf.YEARS[1]}-12-31", cache_dir=cp.CACHE)
    if records.empty:
        return pd.DataFrame()
    spring = records[records["first_yes"].dt.month <= 9]
    on = npn.site_onsets(spring, phenophase, max_prior_no_days=14)
    if on.empty:
        return on
    state = records.drop_duplicates("site_id").set_index("site_id")["state"]
    rows = []
    for r in on.itertuples():
        region = rf.STATE_REGION.get(state.get(r.site_id))
        if region and region != "West" and rf.YEARS[0] <= r.season <= rf.YEARS[1]:
            key, la, lo = cp.cell_key(r.latitude, r.longitude)
            rows.append({"site": key, "lat": la, "lon": lo, "region": region, "season": int(r.season), "onset": r.onset})
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    df = df.groupby(["site", "season"], as_index=False).agg(lat=("lat", "first"), lon=("lon", "first"),
                                                              region=("region", "first"), onset=("onset", "median"))
    df["onset"] = pd.to_datetime(df["onset"]).dt.normalize()
    return df


def evaluate(d0: pd.DataFrame, start: str, base: float, loro: bool = True) -> dict:
    if (d0.onset.dt.strftime("%m-%d") <= start).any():  # some plants flowered before this count would start
        return {"start": start, "base_F": base, "usable": 0, "threshold": np.nan, "loyo": np.nan, "loro": np.nan, "lat_r": np.nan}
    d, cums = rf.add_weather(d0, base, start)
    if len(d) < len(d0):  # an onset before the count starts cannot be fitted with this start
        return {"start": start, "base_F": base, "usable": len(d), "threshold": np.nan, "loyo": np.nan, "loro": np.nan, "lat_r": np.nan}
    loyo = rf.score(d, cums, "single", "season")
    out = {"start": start, "base_F": base, "usable": len(d), "threshold": round(float(d.dd_at_onset.mean()), 1),
           "loyo": round(rf.rmse(loyo), 2), "lat_r": round(float(np.corrcoef(d.lat, d.dd_at_onset)[0, 1]), 2),
           "bias": round(float(loyo.mean()), 2)}
    out["loro"] = round(rf.rmse(rf.score(d, cums, "single", "region")), 2) if loro else np.nan
    return out


def fit_species(spec) -> dict:
    key, common, sci, inat_id, npn_id, window_end = spec
    cfg = SETTINGS[key]
    labels = cfg.get("source") == "labels"
    d0 = labelled_onsets(key, window_end) if labels else inat_onsets(inat_id, window_end, cfg["annotation"], cfg["network"])
    if labels:
        key = f"{key}_labelled"  # keep these files apart from the tags-only fit
    row = {"key": key, "source": "labels" if labels else "tags", "common_name": common, "scientific_name": sci, "inaturalist_taxon_id": inat_id,
           "npn_species_id": npn_id, "window_end": window_end, "stage": cfg["stage"], "annotation": cfg["annotation"],
           "network": cfg["network"], "site_years": len(d0),
           "sites": d0.site.nunique() if len(d0) else 0, "seasons": d0.season.nunique() if len(d0) else 0}
    if len(d0) < 15 or row["seasons"] < 3:
        row["verdict"] = "too little data"
        print(f"{common}: {len(d0)} site-years, too little data")
        return row
    d0.to_csv(OUT / f"{key}_onsets.csv", index=False)
    row["calendar_rmse"] = round(rf.rmse(rf.local_calendar(d0)), 2)
    scan = pd.DataFrame([evaluate(d0, s, b, loro=False) for s in STARTS for b in BASES])
    best = scan.dropna(subset=["loyo"]).sort_values(["loyo", "lat_r"], key=lambda c: c.abs() if c.name == "lat_r" else c).iloc[0]
    final = evaluate(d0, best.start, float(best.base_F), loro=True)
    near = scan[scan.loyo <= best.loyo + 0.5]
    scan.to_csv(OUT / f"{key}_scan.csv", index=False)
    row.update({"start": final["start"], "base_F": final["base_F"], "threshold": final["threshold"],
                "loyo_rmse": final["loyo"], "loro_rmse": final["loro"], "lat_r": final["lat_r"], "bias": final["bias"],
                "near_starts": ",".join(sorted(near.start.unique())), "near_bases": f"{near.base_F.min():.0f}-{near.base_F.max():.0f}",
                "median_onset": (pd.Timestamp("2025-01-01") + pd.Timedelta(days=int(d0.onset.dt.day_of_year.median()) - 1)).strftime("%d %b")})
    if npn_id:
        n0 = npn_onsets(npn_id, cfg["npn_phenophase"])
        if len(n0) >= 10 and n0.season.nunique() >= 3:
            ev = evaluate(n0, final["start"], final["base_F"], loro=False)
            row.update({"npn_site_years": len(n0), "npn_loyo_rmse": ev["loyo"], "npn_threshold": ev["threshold"],
                        "npn_calendar_rmse": round(rf.rmse(rf.local_calendar(n0)), 2)})
        else:
            row["npn_site_years"] = len(n0)
    ok = (row["site_years"] >= MIN_SITE_YEARS and row["seasons"] >= MIN_SEASONS
          and row["loyo_rmse"] < row["calendar_rmse"] and row["loro_rmse"] <= row["loyo_rmse"] + LORO_SLACK)
    row["verdict"] = "accepted" if ok else "rejected"
    if ok:
        sk = rf.forecast_skill(d0, final["start"], sds=(0, 3, 4, 5, 6, 7), base=final["base_F"])
        cov = {sd: float(sk[f"in_{sd}"].mean()) for sd in (0, 3, 4, 5, 6, 7)}
        sd = min(cov, key=lambda s: abs(cov[s] - 0.8) + (0.01 if cov[s] < 0.8 else 0))
        row.update({"forecast_n": len(sk), "forecast_rmse": round(rf.rmse(sk.err), 2), "model_sd_days": sd,
                    "coverage_at_sd": round(cov[sd], 2)})
    print(f"{common}: {row['site_years']} site-years; best from {row['start']} base {row['base_F']:.0f} F, "
          f"{row['threshold']:.0f} F-days; LOYO {row['loyo_rmse']} d, LORO {row['loro_rmse']} d vs calendar "
          f"{row['calendar_rmse']} d (lat r {row['lat_r']}) -> {row['verdict']}")
    return row


def main(keys, labels=False):
    OUT.mkdir(parents=True, exist_ok=True)
    todo = [s for s in SPECIES + BATCH2 + BATCH3 + BATCH4 + BATCH5 + BATCH6 + BATCH7 + BATCH8 if not keys or s[0] in keys]
    if labels:
        todo = [s for s in todo if (LABELS_DIR / f"{s[0]}.csv").exists()]
        for s in todo:
            SETTINGS[s[0]]["source"] = "labels"
    rows = []
    for spec in todo:
        try:
            rows.append(fit_species(spec))
        except Exception as e:  # one species' failure should not stop the batch
            print(f"{spec[1]}: failed ({type(e).__name__}: {str(e)[:120]})")
            rows.append({"key": spec[0], "common_name": spec[1], "scientific_name": spec[2], "verdict": f"failed: {e}"[:200]})
    summary = pd.DataFrame(rows)
    file = cp.OUT / ("species_fit_labelled_summary.csv" if labels else "species_fit_summary.csv")
    if keys and file.exists():  # merge with earlier results
        old = pd.read_csv(file)
        summary = pd.concat([old[~old.key.isin(summary.key)], summary], ignore_index=True)
    summary.to_csv(file, index=False)
    cols = ["common_name", "site_years", "seasons", "start", "base_F", "threshold", "loyo_rmse", "loro_rmse",
            "calendar_rmse", "lat_r", "npn_loyo_rmse", "npn_calendar_rmse", "model_sd_days", "verdict"]
    pd.set_option("display.width", 220, "display.max_columns", 30)
    print("\n" + summary[[c for c in cols if c in summary]].to_string(index=False))


if __name__ == "__main__":
    args = set(sys.argv[1:])
    main(args - {"--labels"}, labels="--labels" in args)
