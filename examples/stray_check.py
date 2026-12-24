"""List and show every isolated first photo behind a southern species' dates (rule 3 of docs/SOUTH_PROTOCOL.md).

An isolated first photo is the first flowering record of a site-year, more than 21 days ahead of the second. All of them are listed, for every
accepted species, and those with open licences are put on numbered sheets that show no site, date or model error. A record is left out (EXCLUDE in south_fit.py)
only if its photos show it cannot have been flowering on its date; that comparison is made after the photos have been described.

Run (labelling environment, needs Pillow):  cd examples && python stray_check.py <folder> <tags|labelled|north> <key ...>   (north: the species of north_fit.py, with LABEL_DIR set; SITES=texas: the Texas photos)
Writes <folder>/strays.csv and <folder>/sheet_*.jpg
"""

from __future__ import annotations

import json
import sys
import time
import urllib.request
from io import BytesIO
from pathlib import Path

import pandas as pd

import south_fit as sf

GAP, CELL = 21, 420
UA = {"User-Agent": "phenocast-research/0.1"}


def isolated(key: str, labelled: bool) -> pd.DataFrame:
    files = [sf.cp.OUT / "label_flowers" / sf.NETWORK / "labelled" / f"{sf.slug(key)}.csv"] if labelled else [sf.OUT / "tags" / f"{key}.csv"]
    d = pd.concat([sf._flowering(f) for f in files]).drop_duplicates("id")
    d = d[~d.id.isin(sf.EXCLUDE)]
    rows = []
    for r in sf.onsets(key, labelled=labelled).itertuples():
        near = d[(sf.km(r.lat, r.lon, d.lat, d.lng) <= sf.rf.RADIUS_KM) & (d.observed_on.dt.year == r.season)]
        near = near[near.observed_on.dt.strftime("%m-%d") <= sf.SPECIES[key][2]].sort_values("observed_on")
        gap = (near.observed_on.iloc[1] - near.observed_on.iloc[0]).days
        if gap > GAP:
            rows.append({"key": key, "id": int(near.id.iloc[0]), "site": r.site, "observed_on": near.observed_on.iloc[0].date(), "gap": gap})
    return pd.DataFrame(rows)


def main(folder: str, source: str, keys: list[str]):
    from PIL import Image, ImageDraw

    import north_fit as nf

    out = Path(folder)
    out.mkdir(parents=True, exist_ok=True)
    d = pd.concat([nf.isolated(k) if source == "north" else isolated(k, source == "labelled") for k in keys], ignore_index=True)
    if d.empty:
        print("no isolated first photos")
        return
    d = d.drop_duplicates("id").sample(frac=1, random_state=0).reset_index(drop=True)
    tiles, n_open = [], []
    for r in d.itertuples():
        time.sleep(1.2)
        with urllib.request.urlopen(urllib.request.Request(f"https://api.inaturalist.org/v1/observations/{r.id}", headers=UA), timeout=60) as f:
            obs = json.load(f)["results"][0]
        urls = [p["url"].replace("/square.", "/medium.") for p in obs["photos"] if "inaturalist-open-data" in p["url"]]
        n_open.append(len(urls))
        for u in urls[:4]:
            with urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=60) as f:
                tiles.append((r.Index, Image.open(BytesIO(f.read())).convert("RGB")))
    d["open_photos"] = n_open
    d.to_csv(out / "strays.csv", index_label="n")
    for s in range(0, len(tiles), 12):
        sheet = Image.new("RGB", (4 * CELL, 3 * CELL), "white")
        draw = ImageDraw.Draw(sheet)
        for k, (n, im) in enumerate(tiles[s:s + 12]):
            x, y = (k % 4) * CELL, (k // 4) * CELL
            im.thumbnail((CELL - 6, CELL - 30))
            sheet.paste(im, (x + 3, y + 26))
            draw.text((x + 4, y + 4), str(n), fill="black")
        sheet.save(out / f"sheet_{s // 12}.jpg", quality=88)
    print(len(d), "isolated first photos;", sum(n > 0 for n in n_open), "with open licences")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
