# Observation lists for labelling across the dense site network (metadata only).
#   lists/<key>.csv  - every photographed observation within 50 km of each dense site, 2017-2025,
#                      1 January to the species' window end (research + needs-ID)
#   train/<key>.csv  - tagged observations (term 12) across the eastern domain, ~60 per class and year,
#                      to add to the tagged ones already in lists/
# Resumable: a species whose file exists is skipped. usage: scale_lists.py [--train-only] [key ...]
#   --train-only: just the training photos, to screen classifiers (screen.py) before listing everything
import csv, json, os, sys, time, urllib.parse, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import species_fit as spf  # noqa: E402

WORK = os.environ.get("LABEL_DIR", os.path.join(HERE, "..", "output", "label_flowers", "scale"))
API = "https://api.inaturalist.org/v2/observations"   # v2 returns only the fields asked for: ~12x faster
FIELDS_V2 = ("id,observed_on,location,photos.url,annotations.controlled_attribute_id,"
             "annotations.controlled_value_id,annotations.vote_score")
UA = {"User-Agent": "phenocast-research/0.1"}
EAST = {"swlat": 24, "swlng": -105, "nelat": 50, "nelng": -60}
YEARS = range(2017, 2026)
KEYS = ["callery_pear", "tatarian_honeysuckle", "japanese_barberry", "oriental_bittersweet", "leafy_spurge",
        "tree_of_heaven", "musk_thistle", "common_teasel", "wild_chervil", "morrows_honeysuckle", "orange_hawkweed",
        "norway_maple", "glossy_buckthorn", "yellow_flag_iris", "wild_parsnip", "japanese_knotweed", "bells_honeysuckle"]
SPEC = {s[0]: s for s in spf.SPECIES + spf.BATCH2 + spf.BATCH4 + spf.BATCH5 + spf.BATCH6 + spf.BATCH7 + spf.BATCH8 + spf.SOUTH}
SPEC["bells_honeysuckle"] = ("bells_honeysuckle", "Bell's honeysuckle", "Lonicera x bella", 170851, None, "07-15")
import south_fit  # noqa: E402
for k, (common, sci, end) in south_fit.SPECIES.items():  # the southern species, unless an earlier batch has them
    SPEC.setdefault(south_fit.slug(k), (south_fit.slug(k), common, sci, south_fit.INAT[k], None, end))
FIELDS = ["id", "observed_on", "lat", "lng", "site", "region", "photo", "tagged", "flowering", "values"]


def get(params):
    for i in range(6):
        try:
            req = urllib.request.Request(API + "?" + urllib.parse.urlencode({**params, "fields": FIELDS_V2}), headers=UA)
            with urllib.request.urlopen(req, timeout=30) as r:
                time.sleep(1.05)
                return json.load(r)
        except Exception as e:
            print(f"  retry {i + 1}: {type(e).__name__} {str(e)[:80]}", flush=True)
            time.sleep(5 * (i + 1))
    raise RuntimeError(params)


def row(o, site="", region=""):
    if not o.get("photos") or not o.get("location") or not o.get("observed_on"):
        return None
    lat, lng = map(float, o["location"].split(","))
    vals = sorted({a["controlled_value_id"] for a in o.get("annotations", [])
                   if a["controlled_attribute_id"] == 12 and (a.get("vote_score") or 0) >= 0})
    return {"id": o["id"], "observed_on": o["observed_on"], "lat": lat, "lng": lng, "site": site, "region": region,
            "photo": o["photos"][0]["url"].replace("/square.", "/small."), "tagged": int(bool(vals)),
            "flowering": int(13 in vals), "values": "|".join(map(str, vals))}


def paged(params):
    last = 0
    while True:
        d = get({**params, "order_by": "id", "order": "asc", "id_above": last, "per_page": 200})
        yield from d["results"]
        if len(d["results"]) < 200:
            return
        last = d["results"][-1]["id"]


def save(rows, path):
    tmp = path + ".tmp"
    with open(tmp, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS)
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, path)


def lists(key):
    _, _, _, tid, _, wend = SPEC[key]
    out = []
    for site, (lat, lon, region) in spf.sites("dense").items():
        for o in paged({"taxon_id": tid, "lat": lat, "lng": lon, "radius": 50, "quality_grade": "research,needs_id",
                        "photos": "true", "d1": "2017-01-01", "d2": "2025-12-31",
                        "month": ",".join(map(str, range(1, int(wend[:2]) + 1)))}):
            r = row(o, site, region)
            if r and r["observed_on"][5:] <= wend:
                out.append(r)
        print(f"  {key} {site}: {len(out)} so far", flush=True)
    return out


def train(key):
    _, _, _, tid, _, wend = SPEC[key]
    out = {}
    for yr in YEARS:
        for extra in ({"term_value_id": 13}, {"without_term_value_id": 13}):
            d = get({"taxon_id": tid, "term_id": 12, "quality_grade": "research,needs_id", "photos": "true",
                     "d1": f"{yr}-01-01", "d2": f"{yr}-{wend}", "per_page": 60, **EAST, **extra})
            for o in d["results"]:
                r = row(o)
                if r:
                    out[r["id"]] = r
    return list(out.values())


if __name__ == "__main__":
    for sub in ("lists", "train"):
        os.makedirs(os.path.join(WORK, sub), exist_ok=True)
    only = "--train-only" in sys.argv
    for key in [a for a in sys.argv[1:] if a != "--train-only"] or KEYS:
        for sub, fn in (("train", train),) if only else (("train", train), ("lists", lists)):
            path = os.path.join(WORK, sub, f"{key}.csv")
            if not os.path.exists(path):
                t = time.time()
                rows = fn(key)
                save(rows, path)
                print(f"{sub} {key}: {len(rows)} rows in {time.time() - t:.0f} s", flush=True)
    open(os.path.join(WORK, "lists.done"), "w").close()
