"""First-flowering models for plants that matter in the South, fitted on people's flowering tags only.

The species are chosen by how many southern counties have them on record, not by how many states regulate them (several
southern states only regulate weed seed). The site network is the dense eastern one plus the southern cities of south_check.py that lie at least
70 km from it, as two new regions. Everything else is as in species_fit.py: the same first-flowering rule, scan, cross-validation and
acceptance rule (30 site-years over 5 seasons, better than each site's usual date, regions left out within 1.5 days of years left out).
Those that fail are scored for typical dates: 20 site-years over 5 seasons, regions left out within 15 days and no worse than a
latitude line by more than half a day.

Accepted species are then tested on spring 2026, which no fit has used, with the marks of spring_2026_test.py. The forecast date, four weeks before
the median date in the fit and three later, was set before any 2026 photo was fetched; no 2026 record is left out by hand.
Chinese privet had too few 2026 tags to test (two cities), so it is repeated with "labelled" on photos classified by label_flowers/south_label.py.
Set before those results were seen: same dates and marks, and the classifier must be right on 95 % or more of the 2026 tags it calls flowering.

Run:  cd examples && ../.venv/bin/python south_fit.py fetch  # tags from iNaturalist, one request a second
      cd examples && ../.venv/bin/python south_fit.py        # reads output/south_fit/tags/<key>.csv
      cd examples && ../.venv/bin/python south_fit.py 2026 LISI ORUM
      cd examples && ../.venv/bin/python south_fit.py 2026 labelled LISI
      cd examples && ../.venv/bin/python south_fit.py labelled <key ...>          # fits on photos classified by label_flowers/
      cd examples && ../.venv/bin/python south_fit.py 2026 classified <key ...>
SITES=texas adds the Texas and Oklahoma cities (docs/WEST_TEXAS_PROTOCOL.md): photos from label_flowers/texas, results in output/texas_fit.
"""

from __future__ import annotations

import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

import calibrate_plants as cp
import range_fit as rf
import species_fit as spf
from phenocast.validate import observed_onsets

NETWORK = os.environ.get("SITES", "south")
OUT = cp.OUT / f"{NETWORK}_fit"
(OUT / "tags").mkdir(parents=True, exist_ok=True)
# key: common name, scientific name, last day of the window for first flowers
SPECIES = {
    "LISI": ("Chinese privet", "Ligustrum sinense", "07-15"), "ORUM": ("Star-of-Bethlehem", "Ornithogalum umbellatum", "06-30"),
    "MEAZ": ("Chinaberry", "Melia azedarach", "06-30"), "PATO2": ("Princess tree", "Paulownia tomentosa", "06-30"),
    "CLTE4": ("Sweet autumn clematis", "Clematis terniflora", "11-15"), "TOAR": ("Spreading hedge parsley", "Torilis arvensis", "07-31"),
    "TRSE6": ("Chinese tallow", "Triadica sebifera", "07-31"), "NADO": ("Nandina", "Nandina domestica", "07-31"),
    # second wave; not tried: natives, plants flowering most of the year, and winter bloomers whose season spans New Year
    "ALJU": ("Mimosa tree", "Albizia julibrissin", "08-31"), "LECU": ("Sericea lespedeza", "Lespedeza cuneata", "10-31"),
    "PUMO": ("Kudzu", "Pueraria montana", "10-15"), "PYCA80": ("Callery pear", "Pyrus calleryana", "06-30"),
    "GLHE2": ("Ground ivy", "Glechoma hederacea", "06-30"), "VIMI2": ("Common periwinkle", "Vinca minor", "06-15"),
    "HEFU": ("Orange daylily", "Hemerocallis fulva", "08-15"), "BRPA4": ("Paper mulberry", "Broussonetia papyrifera", "06-15"),
    "IMCY": ("Cogongrass", "Imperata cylindrica", "06-30"), "CRSP2": ("Showy rattlebox", "Crotalaria spectabilis", "10-31"),
    "SEPU7": ("Rattlebush", "Sesbania punicea", "08-31"), "LEBI2": ("Shrub lespedeza", "Lespedeza bicolor", "10-15"),
    # third wave
    "VETH": ("Common mullein", "Verbascum thapsus", "09-30"),
    "SPJA": ("Japanese spiraea", "Spiraea japonica", "08-15"),
    "SAOF4": ("Bouncing bet", "Saponaria officinalis", "10-15"),
    "LALA4": ("Everlasting pea", "Lathyrus latifolius", "09-15"),
    "DAST": ("Jimsonweed", "Datura stramonium", "10-31"),
    "CIIN": ("Chicory", "Cichorium intybus", "10-15"),
    "BUDA2": ("Butterfly bush", "Buddleja davidii", "10-15"),
    "BUAR3": ("Corn gromwell", "Buglossoides arvensis", "06-30"),
    "ARIT": ("Italian arum", "Arum italicum", "07-15"),
    "IPPU2": ("Common morning glory", "Ipomoea purpurea", "10-31"),
    "VEBL": ("Moth mullein", "Verbascum blattaria", "09-30"),
    "EUFO5": ("Wintercreeper", "Euonymus fortunei", "08-31"),
    "WIFL": ("Japanese wisteria", "Wisteria floribunda", "06-30"),
    "LIJA": ("Japanese privet", "Ligustrum japonicum", "07-31"),
    "AKQU": ("Chocolate vine", "Akebia quinata", "06-15"),
    # docs/WEST_SOUTH_PROTOCOL_3.md, with SITES=texas
    "ALPH": ("Alligatorweed", "Alternanthera philoxeroides", "09-30"), "EICR": ("Common water hyacinth", "Pontederia crassipes", "10-31"),
}
WAVE2 = ["ALJU", "LECU", "PUMO", "PYCA80", "GLHE2", "VIMI2", "HEFU", "BRPA4", "IMCY", "CRSP2", "SEPU7", "LEBI2"]
WAVE3 = ["VETH", "SPJA", "SAOF4", "LALA4", "DAST", "CIIN", "BUDA2", "BUAR3",
         "ARIT", "IPPU2", "VEBL", "EUFO5", "WIFL", "LIJA", "AKQU"]
# Records left out after looking at the photos. Every first photo of a site-year more than 21 days ahead of the second was listed (nine, in three
# species); four had openly licensed photos and were viewed. One was wrong: a privet dated 2 March whose flowering photo is from another season.
# Species fitted on classified photos (2026-12-24): 23 first photos listed, all openly licensed and viewed, four left out: a bouncing bet without flowers
# (10001546), one dated 1 January in Maine but photographed in full leaf (174008394), a spiraea that is a screenshot of a two-year-old post
# (267470200) and a moth mullein dated 8 April in New York under trees in full leaf (112099489). Photos that look like another plant are kept: the
# rule does not cover them (WRONG_PLANT, used only for a side calculation reported in VALIDATION.md).
EXCLUDE = {150085156, 10001546, 174008394, 267470200, 112099489}
WRONG_PLANT = {24275875, 219354625, 79192032, 161877633, 213241279, 281526095, 74305842, 216692787, 162133360, 218217915, 154428401}
INAT = {"LISI": 128769, "ORUM": 56137, "MEAZ": 53720, "PATO2": 119792, "CLTE4": 62776, "TOAR": 56846, "TRSE6": 79388, "NADO":
        127010, "ALJU": 47443, "LECU": 164566, "PUMO": 62671, "PYCA80": 119793, "GLHE2": 55830, "VIMI2": 55844, "HEFU": 126583,
        "BRPA4": 128032, "IMCY": 164056, "CRSP2": 161150, "SEPU7": 79065, "LEBI2": 129677,
        "VETH": 59029, "SPJA": 125790, "SAOF4": 56154, "LALA4": 61009, "DAST": 55854, "CIIN": 52913, "BUDA2": 75916, "BUAR3": 135229,
        "ARIT": 61168, "IPPU2": 52344, "VEBL": 59028, "EUFO5": 130893, "WIFL": 170331, "LIJA": 77739, "AKQU": 126249, "ALPH": 75386, "EICR": 962637}


def _flowering(f) -> pd.DataFrame:
    d = pd.read_csv(f, parse_dates=["observed_on"])
    return d[d.label == 1] if "label" in d else d


def slug(key: str) -> str:
    """The name the labelling scripts use for a species."""
    return SPECIES[key][0].lower().replace(" ", "_").replace("-", "_")


km = spf._km


def network() -> dict:
    return spf.sites(NETWORK)


def onsets(key: str, last: int = 2025, new: str = "_2026", labelled: bool = False) -> pd.DataFrame:
    files = [OUT / "tags" / f"{key}.csv"] + ([OUT / "tags" / f"{key}{new}.csv"] if last == 2026 else [])
    if labelled:  # photos classified by label_flowers/, people's tags kept where they exist
        folder = cp.OUT / "label_flowers" / NETWORK
        files = [folder / "labelled" / f"{slug(key)}.csv"] + ([folder / f"{slug(key)}_2026_labelled.csv"] if last == 2026 else [])
    d, rows = pd.concat([_flowering(f) for f in files]).drop_duplicates("id"), []
    d = d[~d.id.isin(EXCLUDE)]
    for site, (lat, lon, region) in network().items():
        near = d[km(lat, lon, d.lat, d.lng) <= rf.RADIUS_KM]
        if len(near) < 10:
            continue
        counts = near.groupby("observed_on").size().reindex(pd.date_range("2017-01-01", f"{last}-12-31"), fill_value=0)
        for season, r in observed_onsets(counts, q=0.05, window_end=SPECIES[key][2], min_obs=10, max_gap_days=spf.STRAY_GAP_DAYS).iterrows():
            if r.onset.day_of_year > 7:
                rows.append({"site": site, "lat": lat, "lon": lon, "region": region, "season": int(season), "onset": r.onset, "n_obs": int(r.n_obs)})
    return pd.DataFrame(rows, columns=["site", "lat", "lon", "region", "season", "onset", "n_obs"])


def latitude_line(d: pd.DataFrame) -> float:
    err = []
    for region, test in d.groupby("region"):
        train = d[d.region != region]
        b, a = np.polyfit(train.lat, train.onset.dt.day_of_year, 1)
        err.extend(a + b * test.lat - test.onset.dt.day_of_year)
    return rf.rmse(err)


def fit(key: str, labelled: bool = False) -> dict:
    d = onsets(key, labelled=labelled)
    south = d.region.isin(["Gulf South", "Atlantic South", "Texas and Oklahoma"])
    row = {"key": key, "name": SPECIES[key][0], "source": "classified" if labelled else "tags", "site_years": len(d), "south": int(south.sum()), "sites": d.site.nunique(), "seasons": d.season.nunique()}
    if len(d) < 20 or row["seasons"] < 5 or d.region.nunique() < 2:
        return {**row, "verdict": "too little data"}
    d.to_csv(OUT / f"{key}_onsets.csv", index=False)
    scan = pd.DataFrame([spf.evaluate(d, s, b, loro=False) for s in spf.STARTS for b in spf.BASES])
    scan.to_csv(OUT / f"{key}_scan.csv", index=False)
    best = scan.dropna(subset=["loyo"]).sort_values("loyo").iloc[0]
    f = spf.evaluate(d, best.start, float(best.base_F))
    w, cums = rf.add_weather(d, float(best.base_F), best.start)
    w["error"] = np.asarray(rf.score(w, cums, "single", "region"))
    w.to_csv(OUT / f"{key}_errors.csv", index=False)
    row |= {"start": f["start"], "base": f["base_F"], "threshold": f["threshold"], "loyo": f["loyo"], "loro": f["loro"], "lat_r": f["lat_r"],
            "calendar": round(rf.rmse(rf.local_calendar(d)), 2), "lat_line": round(latitude_line(d), 2)}
    ok = len(d) >= spf.MIN_SITE_YEARS and f["loyo"] < row["calendar"] and f["loro"] <= f["loyo"] + spf.LORO_SLACK
    broad = f["loro"] <= 15 and f["loro"] <= row["lat_line"] + 0.5
    return {**row, "verdict": "accepted" if ok and f["loyo"] <= 10 else "typical dates" if broad else "rejected"}


def fetch(key: str, first: str = "2017-01-01", last: str = "2025-12-31", name: str = ""):
    """People's flowering tags across the East, from iNaturalist."""
    sys.path.insert(0, "label_flowers")
    from scale_lists import paged, row

    f = OUT / "tags" / f"{key}{name}.csv"
    if not f.exists():
        got = [row(o) for o in paged({"taxon_id": INAT[key], "term_id": 12, "term_value_id": 13, "quality_grade": "research,needs_id", "photos": "true",
                                      "d1": first, "d2": last, "swlat": 24, "swlng": -97, "nelat": 47, "nelng": -66})]
        pd.DataFrame([g for g in got if g], columns=["id", "observed_on", "lat", "lng"]).to_csv(f, index=False)
        print(SPECIES[key][0], len(got), "tags", flush=True)


def test_2026(keys):
    new = "_2026_labelled" if "labelled" in keys else "_2026"
    classified = "classified" in keys  # species fitted on classified photos
    keys = [k for k in keys if k not in ("labelled", "classified")]
    import spring_2026_test as st

    fits = pd.read_csv(OUT / "summary.csv").set_index("key")
    for key in keys:
        if new == "_2026" and not classified:
            fetch(key, "2026-01-01", "2026-12-10", new)
        d, fit = pd.read_csv(OUT / f"{key}_onsets.csv", parse_dates=["onset"]), fits.loc[key]
        sds = (0, 3, 4, 5, 6, 7)
        sk = rf.forecast_skill(d, fit.start, sds=sds, base=float(fit.base))
        cover = {s: float(sk[f"in_{s}"].mean()) for s in sds}
        sd = min(cover, key=lambda s: abs(cover[s] - 0.8) + (0.01 if cover[s] < 0.8 else 0))  # as in species_fit.py
        ahead = pd.Timestamp("2026-01-01") + pd.Timedelta(days=int(d.onset.dt.day_of_year.median()) - 1 - 28)
        st.run(key, {"fit": pd.Series({"base_F": fit.base, "threshold": fit.threshold, "start": fit.start, "model_sd_days": sd}), "fitted": d,
                     "every": onsets(key, 2026, new, labelled=classified).rename(columns={"site": "city", "n_obs": "n"}), "name": SPECIES[key][0],
                     "dates": (ahead.strftime("%m-%d"), (ahead + pd.Timedelta(days=21)).strftime("%m-%d"))})


def main(keys):
    labelled, keys = "labelled" in keys, [k for k in keys if k != "labelled"]
    with ProcessPoolExecutor(4) as ex:
        t = pd.DataFrame(ex.map(fit, keys, [labelled] * len(keys)))
    f = OUT / "summary.csv"
    if f.exists():  # keep the other species' results
        old = pd.read_csv(f)
        pd.concat([old[~old.key.isin(t.key)], t], ignore_index=True).to_csv(f, index=False)
    else:
        t.to_csv(f, index=False)
    print(t.to_string(index=False))


if __name__ == "__main__":
    if sys.argv[1:2] == ["2026"]:
        test_2026(sys.argv[2:])
    elif sys.argv[1:2] == ["fetch"]:
        for species in sys.argv[2:] or SPECIES:
            fetch(species)
    else:
        main(sys.argv[1:] or list(SPECIES))
