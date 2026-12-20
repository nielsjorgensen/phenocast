# Observation lists for the labelling pilot (metadata only; photos are fetched separately).
#  train.csv  - photos people tagged (term 12), Apr-Jul 2017-2025, outside the Wisconsin/Chicago box
#  target.csv - every observation Jan 1 - Jul 15 within 50 km of Madison, Milwaukee, Chicago, 2017-2025
import csv, json, sys, time, urllib.parse, urllib.request
import os
WORK = os.environ.get("LABEL_DIR", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "output", "label_flowers"))
os.makedirs(WORK, exist_ok=True)
os.chdir(WORK)

API = "https://api.inaturalist.org/v1/observations"
UA = {"User-Agent": "phenocast-research/0.1"}
SP = {82342: "Lonicera maackii", 59773: "Lonicera morrowii", 77836: "Lonicera tatarica", 170851: "Lonicera x bella"}
SITES = {"Madison WI": (43.07, -89.40), "Milwaukee WI": (43.04, -87.91), "Chicago IL": (41.88, -87.63)}
YEARS = range(2017, 2026)
BOX = (40.9, 44.6, -90.9, -86.6)   # lat0, lat1, lng0, lng1 around the three sites (plus a margin)
FIELDS = ["id", "taxon_id", "species", "observed_on", "lat", "lng", "site", "photo", "n_photos", "flowering", "tagged", "values"]


def get(params):
    for i in range(5):
        try:
            req = urllib.request.Request(API + "?" + urllib.parse.urlencode(params), headers=UA)
            with urllib.request.urlopen(req, timeout=60) as r:
                time.sleep(1.05)
                return json.load(r)
        except Exception:
            time.sleep(4 * (i + 1))
    raise RuntimeError(params)


def row(o, tid, site=""):
    if not o.get("photos") or not o.get("location") or not o.get("observed_on"):
        return None
    lat, lng = map(float, o["location"].split(","))
    vals = sorted({a["controlled_value_id"] for a in o.get("annotations", [])
                   if a["controlled_attribute_id"] == 12 and (a.get("vote_score") or 0) >= 0})
    return {"id": o["id"], "taxon_id": tid, "species": SP[tid], "observed_on": o["observed_on"], "lat": lat, "lng": lng,
            "site": site, "photo": o["photos"][0]["url"].replace("/square.", "/small."), "n_photos": len(o["photos"]),
            "flowering": int(13 in vals), "tagged": int(bool(vals)), "values": "|".join(map(str, vals))}


def in_box(r):
    return BOX[0] <= r["lat"] <= BOX[1] and BOX[2] <= r["lng"] <= BOX[3]


def train():
    out = {}
    for tid in SP:
        for yr in YEARS:
            for cls, extra in (("pos", {"term_value_id": 13}), ("neg", {"without_term_value_id": 13})):
                d = get({"taxon_id": tid, "term_id": 12, "quality_grade": "research,needs_id", "photos": "true",
                         "d1": f"{yr}-04-01", "d2": f"{yr}-07-31", "per_page": 60, **extra})
                for o in d["results"]:
                    r = row(o, tid)
                    if r and not in_box(r):
                        out[r["id"]] = r
            print("train", SP[tid], yr, len(out), flush=True)
    return list(out.values())


def target():
    out = {}
    for tid in SP:
        for site, (lat, lng) in SITES.items():
            for yr in YEARS:
                page, n = 1, 0
                while True:
                    d = get({"taxon_id": tid, "lat": lat, "lng": lng, "radius": 50, "quality_grade": "research,needs_id",
                             "photos": "true", "d1": f"{yr}-01-01", "d2": f"{yr}-07-15", "per_page": 200, "page": page})
                    for o in d["results"]:
                        r = row(o, tid, site)
                        if r:
                            out[(r["id"], site)] = r
                            n += 1
                    if page * 200 >= d["total_results"]:
                        break
                    page += 1
                print("target", SP[tid], site, yr, n, flush=True)
    return list(out.values())


def save(rows, path):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS)
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    which = sys.argv[1]
    save(train() if which == "train" else target(), sys.argv[2])
