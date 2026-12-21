"""The typical date cheatgrass dries out, by place in the West: a study page built with the daily site.

Reads output/label_flowers/cheatgrass/dried_dates.csv (cheatgrass_dates.py), writes the summary to
data/cheatgrass_drying.json and the page to output/cheatgrass-drying.html, or to the path given.

Run:  cd examples && ../.venv/bin/python cheatgrass_page.py [out.html]
"""

from __future__ import annotations

import html
import json
import sys
from pathlib import Path

import pandas as pd

from forecast_page import DATA

FILE = "cheatgrass-drying.html"
SUMMARY = DATA / "cheatgrass_drying.json"
# nearest town to each place's centre, checked against its coordinates and elevation
NAMES = {
    "W000": "Oliver BC", "W001": "Vernon BC", "W002": "Flagstaff AZ", "W003": "Gallup NM", "W004": "Osoyoos BC, uplands",
    "W005": "Aurora CO", "W006": "Okanagan Falls BC", "W007": "Boise ID", "W008": "Albuquerque NM", "W009": "Boulder CO",
    "W011": "Dubois WY", "W012": "Reno NV", "W013": "Los Padres NF, CA", "W014": "Salt Lake City UT", "W015": "Fort Collins CO",
    "W017": "Logan UT", "W018": "Big Bear CA", "W019": "Antelope Valley CA", "W020": "Anza CA", "W021": "Spences Bridge BC",
    "W024": "San Gabriel Mountains CA", "W025": "Delta BC", "W026": "Yucca Valley CA", "W028": "Bend OR", "W029": "Savona BC",
}
EDGES = [166, 182, 196]  # 15 June, 1 July, 15 July (days of a non-leap year)
BIN_LABELS = ["before 15 June", "15–30 June", "1–14 July", "15 July or later"]
# the validated blue ramp, turned round so the earliest drying stands out most against the page
LIGHT = ["#0e3d7e", "#1757ac", "#338ced", "#84b9f3"]
DARK = ["#cce3fd", "#84b9f3", "#338ced", "#1757ac"]
MIN_YEARS = 2
MAP_K = 0.0003510190936506187  # map units per metre of the western map (build_west_points.py outlines)
RADIUS_KM = 50  # photos come from within this distance of a place (west_fit.py)
FIRE_SOURCE = "https://news.ucsb.edu/2012/013410/invasive-grass-fuels-fire-activity-west"


def _day(doy: float) -> str:
    return f"{pd.Timestamp('2025-01-01') + pd.Timedelta(days=round(doy) - 1):%-d %B}"


def summary(dates: pd.DataFrame) -> list[dict]:
    from west_page import PROJ  # map projection; only needed to rebuild the summary

    geo = json.loads((Path(__file__).parent / "output" / "west" / "outlines.json").read_text())
    rows = []
    for site, g in dates.groupby("site"):
        x, y = PROJ.transform(g.lon.iloc[0], g.lat.iloc[0])
        rows.append({"site": site, "name": NAMES[site], "region": g.region.iloc[0], "elev_ft": int(round(g.elev.iloc[0] * 3.281, -1)),
                     "years": int(len(g)), "typical": round(float(g.dried.median()), 1), "earliest": round(float(g.dried.min()), 1),
                     "latest": round(float(g.dried.max()), 1), "photos": int(g.photos.sum()),
                     "xy": [round((x - geo["x0"]) * geo["k"], 1), round((geo["y1"] - y) * geo["k"], 1)]})
    return sorted(rows, key=lambda r: r["typical"])


def render(every: list[dict]) -> str:
    shapes = json.loads((DATA / "map_shapes_west.json").read_text())
    places = [p for p in every if p["years"] >= MIN_YEARS]
    left_out = len(every) - len(places)
    b = lambda d: sum(d >= e for e in EDGES)  # noqa: E731
    view = shapes["viewBox"]  # the whole West, so the blank areas show
    states = "".join(f'<path class="st" d="{d}"/>' for d in shapes["states"].values())
    labels = "".join(f'<text class="stl" x="{x}" y="{y}">{s}</text>' for s, (x, y) in shapes["labels"].items())
    reach = "".join(f'<circle class="reach" cx="{p["xy"][0]}" cy="{p["xy"][1]}" r="{RADIUS_KM * 1000 * MAP_K:.1f}"/>' for p in places)
    dots = "".join(
        f'<circle class="d b{b(p["typical"])}" cx="{p["xy"][0]}" cy="{p["xy"][1]}" r="7" tabindex="0">'
        f'<title>{html.escape(p["name"])} ({p["elev_ft"]:,} ft): typically dry by {_day(p["typical"])}, '
        f'{_day(p["earliest"])} to {_day(p["latest"])} over {p["years"]} years</title></circle>' for p in places)
    legend = "".join(f'<span><i class="sw b{i}"></i>{t}</span>' for i, t in enumerate(BIN_LABELS))
    rows = "".join(
        f'<tr><td>{html.escape(p["name"])}</td><td>{p["elev_ft"]:,}</td><td>{_day(p["typical"])}</td>'
        f'<td>{_day(p["earliest"])} – {_day(p["latest"])}</td><td>{p["years"]}</td><td>{p["photos"]}</td></tr>'
        for p in places)
    typical = pd.Series([p["typical"] for p in places])
    steps = lambda c, pre="": "".join(f"{pre} .b{i}{{fill:{x};background:{x}}}" for i, x in enumerate(c))  # noqa: E731
    dark = "color-scheme:dark;--bg:#141517;--panel:#202226;--ink:#eceef1;--ink2:#a7adb6;--line:#30333a;--land:#24262b;--accent:#84b9f3"
    css = (steps(LIGHT) + steps(DARK, ":root[data-theme=dark]") + "@media (prefers-color-scheme:dark){" + steps(DARK, ":root:not([data-theme=light])") + "}")
    fill = {"DARK": dark, "STEPS": css, "VIEW": view, "STATES": states, "LABELS": labels, "REACH": reach, "DOTS": dots, "LEGEND": legend, "ROWS": rows,
            "N": str(len(places)), "LEFT": str(left_out), "FIRST": _day(typical.min()), "LAST": _day(typical.max()), "MEDIAN": _day(float(typical.median())),
            "KM": str(RADIUS_KM), "FIRE": FIRE_SOURCE}
    page = TEMPLATE
    for k, v in fill.items():
        page = page.replace(f"@@{k}@@", v)
    return page


TEMPLATE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>When cheatgrass dries out</title>
<script>try{const t=localStorage.getItem('phenocast-theme');if(t==='light'||t==='dark')document.documentElement.dataset.theme=t}catch(e){}</script>
<style>
:root{color-scheme:light;--bg:#fff;--panel:#f6f7f9;--ink:#1d1f23;--ink2:#5b616b;--line:#e3e6ea;--land:#eef0f3;--accent:#1757ac}
:root[data-theme=dark]{@@DARK@@}
@media (prefers-color-scheme:dark){:root:not([data-theme=light]){@@DARK@@}}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--ink);font:16px/1.55 system-ui,-apple-system,"Segoe UI",sans-serif}
main{max-width:860px;margin:0 auto;padding:28px 20px 56px}a{color:var(--accent)}
.top{display:flex;justify-content:space-between;align-items:center;gap:12px}.top p{color:var(--ink2);font-size:13px;margin:0}
.seg{display:inline-flex;border:1px solid var(--line);border-radius:999px;padding:2px;background:var(--panel)}.seg button{font:inherit;font-size:13px;border:0;background:transparent;color:var(--ink2);padding:3px 11px;border-radius:999px;cursor:pointer}.seg button[aria-pressed=true]{background:var(--bg);color:var(--ink)}
h1{font-size:32px;line-height:1.15;margin:22px 0 14px;letter-spacing:-.01em;text-wrap:balance}h2{font-size:21px;margin:40px 0 6px}p{max-width:68ch;margin:0 0 12px}.lede{font-size:18px}
.note{color:var(--ink2);font-size:13.5px}.key{display:flex;flex-wrap:wrap;gap:4px 16px;color:var(--ink2);font-size:13px;margin:8px 0}.key span{display:inline-flex;align-items:center;gap:6px}.sw{display:inline-block;width:12px;height:12px;border-radius:50%}.ring{border:2px solid var(--ink2);background:transparent}
svg{width:100%;height:auto;display:block;max-height:640px}.st{fill:var(--land);stroke:var(--bg);stroke-width:1.5}.stl{font-size:18px;fill:var(--ink2);text-anchor:middle;pointer-events:none}.d{stroke:var(--bg);stroke-width:2}.reach{fill:var(--ink2);fill-opacity:.08;stroke:var(--ink2);stroke-opacity:.35;stroke-width:1}.d:focus-visible{outline:none;stroke:var(--ink)}
.scroll{overflow-x:auto}table{border-collapse:collapse;font-size:14px;margin:8px 0 12px;font-variant-numeric:tabular-nums}th,td{text-align:left;padding:6px 18px 6px 0;border-top:1px solid var(--line);white-space:nowrap}th{color:var(--ink2);font-weight:500;border-top:0}
li{max-width:66ch;margin:0 0 8px}ul{padding-left:20px}footer{color:var(--ink2);font-size:13px;margin-top:40px;border-top:1px solid var(--line);padding-top:12px}
@@STEPS@@
</style></head><body><main>
<div class="top"><p><a href="index.html">Invasive plant forecast</a></p><div class="seg" id="theme" role="group" aria-label="Colour theme"><button type="button" data-t="auto">Auto</button><button type="button" data-t="light">Light</button><button type="button" data-t="dark">Dark</button></div></div>
<h1>When cheatgrass dries out, and turns into fire fuel</h1>
<p class="lede">Cheatgrass turns from green to purple to straw in late spring, and once it is straw it burns easily. At @@N@@ places in the West with at least two years of photos, it is typically mostly dry between @@FIRST@@ and @@LAST@@, and by @@MEDIAN@@ at half of them.</p>
<p>Why it matters: in the Great Basin, land dominated by cheatgrass burned at more than twice the rate of any other vegetation in the 2000s (<a href="@@FIRE@@">Balch and colleagues, 2013</a>). These are typical dates, not a forecast for this year: photos can’t yet tell an early year from a late one (see below).</p>
<svg viewBox="@@VIEW@@" role="img" aria-label="Map of the typical date cheatgrass dries out, by place"><g>@@STATES@@</g><g>@@LABELS@@</g><g>@@REACH@@</g><g>@@DOTS@@</g></svg>
<div class="key">@@LEGEND@@</div><div class="key"><span><i class="sw ring"></i>Where each place’s photos come from (within @@KM@@ km)</span></div>
<p class="note">Blank areas mean too few photos to say, not that there is no cheatgrass: it grows across most of this map. @@LEFT@@ more places had photos from a single year only and are left out.</p>
<div class="scroll"><table><thead><tr><th>Place</th><th>Feet</th><th>Typically dry by</th><th>Range over the years</th><th>Years</th><th>Photos</th></tr></thead><tbody>@@ROWS@@</tbody></table></div>
<p class="note">Earliest first. “Dry by” is the day straw-coloured plants become the majority of photos in that place and year; the typical date is the middle of those years.</p>

<h2>How reliable this is</h2>
<ul>
<li><b>Stages come from photos, labelled by a model.</b> It was trained on 299 photos labelled by eye (by Claude, the AI that built this page, not by a person). On regions it never saw, it gets 88% of stages right, and straw is 90% precise.</li>
<li><b>Each year’s date carries about 10 days of photo noise,</b> because a place has tens of photos a year, not hundreds. That is why places with one year are left out, and why the years swing widely at some places.</li>
<li><b>Checked against field records near Boise:</b> the photo date falls within a day of people’s records of seed drop on marked plants, on average. Elsewhere there were too few records to check.</li>
<li><b>No forecast yet.</b> Neither spring warmth nor rain predicted the year-to-year swings better than each place’s usual date.</li>
</ul>
<footer>Data: iNaturalist (openly licensed photos), USA National Phenology Network (Nature’s Notebook). Method and checks: VALIDATION.md in the phenocast repository.</footer>
</main><script>
(()=>{const r=document.documentElement,b=document.querySelectorAll('#theme button'),s=()=>b.forEach(x=>x.setAttribute('aria-pressed',String(x.dataset.t===(r.dataset.theme||'auto'))));b.forEach(x=>x.addEventListener('click',()=>{const t=x.dataset.t;t==='auto'?delete r.dataset.theme:r.dataset.theme=t;try{t==='auto'?localStorage.removeItem('phenocast-theme'):localStorage.setItem('phenocast-theme',t)}catch(e){}s()}));s()})();
</script></body></html>
"""


def write(out: Path) -> None:
    out.write_text(render(json.loads(SUMMARY.read_text())))


if __name__ == "__main__":
    src = Path(__file__).parent / "output" / "label_flowers" / "cheatgrass" / "dried_dates.csv"
    if src.exists():
        SUMMARY.write_text(json.dumps(summary(pd.read_csv(src)), indent=0))
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent / "output" / FILE
    write(out)
    print(out.name, f"{out.stat().st_size / 1e3:.0f} kB")
