# Draw photos at random for labelling by eye (hand_label.py), and merge the labels with people's tags.
#   hand_sample.py sheets <key> <folder> [n, default 200]   numbered sheets of 20, in random order, showing no date, place, tag or score;
#                                                            run again with a larger n to add to the same sample
#   hand_sample.py merge <key> <folder> <labels.json> [<folder> <labels.json>]   writes ../data/<key>_hand_labels.csv; a second folder holds the "chosen" batch
#   hand_sample.py eye <key> <folder> <labels.json> [<folder> <labels.json>]   the same without people's tags, for a species whose
#                                                            tags are unreliable; a second folder holds the "chosen" batch
# labels.json gives the sample numbers for each stage, e.g. {"N": [3, 17], "X": [8]}; numbers not listed count as F.
#   F = open flower, N = none (leaves, buds, fruit, dead stems), X = can't tell or not this plant, left out
# Random photos are the "random" batch, from which precision is estimated; people's tags on other photos are the "tags" batch.
# Needs Pillow (the labelling environment). Reads LABEL_DIR/lists/<key>.csv, photos in the open-data store only.
import json, os, random, sys, time, urllib.request, zlib
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ["LABEL_DIR"]
C = 300


def fetch(r, folder):
    p = f"{folder}/{r['id']}.jpg"
    for i in range(3):
        if os.path.exists(p):
            return
        try:
            q = urllib.request.Request(r["photo"], headers={"User-Agent": "phenocast-research/0.1"})
            data = urllib.request.urlopen(q, timeout=30).read()
            with open(p, "wb") as f:
                f.write(data)
        except Exception:
            time.sleep(2 * (i + 1))


def sheets(key, folder, n=200):
    from PIL import Image, ImageDraw

    os.makedirs(f"{folder}/sheets", exist_ok=True)
    d = pd.read_csv(f"{WORK}/lists/{key}.csv").drop_duplicates("id")
    d = d[d.photo.str.contains("inaturalist-open-data")].sort_values("id")
    rows = d.to_dict("records")
    random.seed(zlib.crc32(key.encode()))
    had = pd.read_csv(f"{folder}/sample.csv").id.tolist() if os.path.exists(f"{folder}/sample.csv") else []
    if had:  # a larger n keeps the photos already drawn and adds more at random from the rest
        first, rows_by_id = set(had), {r["id"]: r for r in rows}
        rest = [r for r in rows if r["id"] not in first]
        pick = [rows_by_id[i] for i in had] + random.sample(rest, max(0, min(int(n) - len(had), len(rest))))
    else:
        pick = random.sample(rows, min(int(n), len(rows)))
    pd.DataFrame(pick).rename_axis("n").reset_index().to_csv(f"{folder}/sample.csv", index=False)
    with ThreadPoolExecutor(6) as ex:
        list(ex.map(lambda r: fetch(r, folder), pick))
    for s in range(0, len(pick), 20):
        sheet = Image.new("RGB", (5 * C, 4 * C), "white")
        draw = ImageDraw.Draw(sheet)
        for k, r in enumerate(pick[s:s + 20]):
            x, y = (k % 5) * C, (k // 5) * C
            try:
                im = Image.open(f"{folder}/{r['id']}.jpg").convert("RGB")
                im.thumbnail((C - 6, C - 30))
                sheet.paste(im, (x + 3, y + 26))
            except Exception as e:
                print("missing", s + k, e)
            draw.rectangle([x, y, x + 50, y + 22], fill="black")
            draw.text((x + 4, y + 4), str(s + k), fill="yellow")
        sheet.save(f"{folder}/sheets/sheet_{s // 20:02d}.jpg", quality=88)
    print(f"{key}: {len(rows)} open photos, {len(pick)} sampled", flush=True)


def merge(key, folder, labels, *chosen):
    stage = {n: k for k, v in json.load(open(labels)).items() for n in v}
    s = pd.read_csv(f"{folder}/sample.csv")
    s["stage"], s["batch"] = [stage.get(n, "F") for n in s.n], "random"
    both = s[(s.tagged == 1) & (s.stage != "X")]
    t = pd.concat([pd.read_csv(f) for f in (f"{WORK}/lists/{key}.csv", f"{WORK}/train/{key}.csv") if os.path.exists(f)])
    t = t[(t.tagged == 1) & ~t.id.isin(s.id)].drop_duplicates("id")
    t["stage"], t["batch"] = t.flowering.map({1: "F", 0: "N"}), "tags"
    parts = [s, t]
    if chosen:  # a folder and labels.json of photos picked by a model's score, for training only
        more = {n: k for k, v in json.load(open(chosen[1])).items() for n in v}
        c = pd.read_csv(f"{chosen[0]}/sample.csv")
        parts.append(c.assign(stage=[more.get(n, "F") for n in c.n], batch="chosen"))
        print(key, "chosen", parts[-1].stage.value_counts().to_dict())
    out = pd.concat(parts)[["id", "observed_on", "stage", "batch"]].drop_duplicates("id")
    out.to_csv(os.path.join(HERE, "..", "data", f"{key}_hand_labels.csv"), index=False)
    print(key, "by eye", s.stage.value_counts().to_dict(), "| tags added", t.stage.value_counts().to_dict(),
          f"| {len(both)} photos have both: {(both.flowering == (both.stage == 'F')).sum()} agree")


def eye(key, *pairs):
    out = []
    for batch, folder, labels in zip(("random", "chosen"), pairs[::2], pairs[1::2]):
        stage = {n: k for k, v in json.load(open(labels)).items() for n in v}
        s = pd.read_csv(f"{folder}/sample.csv")
        out.append(s.assign(stage=[stage.get(n, "F") for n in s.n], batch=batch))
        print(key, batch, out[-1].stage.value_counts().to_dict(), flush=True)
    out = pd.concat(out)[["id", "observed_on", "stage", "batch"]].drop_duplicates("id")
    out.to_csv(os.path.join(HERE, "..", "data", f"{key}_hand_labels.csv"), index=False)


if __name__ == "__main__":
    {"sheets": sheets, "merge": merge, "eye": eye}[sys.argv[1]](*sys.argv[2:])
