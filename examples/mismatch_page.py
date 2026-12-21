"""The honeysuckle and wildflower study as one self-contained page, from data/honeysuckle_study.json.

Run:  cd examples && ../.venv/bin/python mismatch_page.py [out.html]
"""

from __future__ import annotations

import html
import json
import sys
from pathlib import Path

from forecast_page import DARK_STEPS, DATA, LIGHT_STEPS

FILE = "honeysuckle-wildflowers.html"
MIN_CITY_YEARS = 20
BINS = [0, 10, 20, 30]  # days; below 0 is its own class
BIN_LABELS = ["no head start", "0–10 days", "10–20", "20–30", "over 30"]


def _bin(days: float) -> int:
    return sum(days > b for b in BINS)


def _span(lo: float, hi: float) -> str:
    return f"{lo:.0f} to {hi:.0f}".replace("-", "−")


def render(d: dict, repo_url: str = "https://github.com/nielsjorgensen/phenocast") -> str:
    shapes = json.loads((DATA / "map_shapes.json").read_text())
    maples = next(r for r in d["head_start"] if r["tree"] == "Maples" and r["phase"] == "leaves")
    line = {r["source"]: r for r in d["lead_lines"]}
    flower = {(r["source"], r["band"], r["flower"]): r for r in d["light"]}
    blood = [flower[(s, "all", "Bloodroot")]["lost"] for s in ("photos", "plants")]
    states = "".join(f'<path class="st" d="{p}"/>' for p in shapes["states"].values())
    labels = "".join(f'<text class="stl" x="{x}" y="{y}">{s}</text>' for s, (x, y) in shapes["labels"].items() if s not in ("ON", "QC", "ME")
                     and all(abs(x - r["xy"][0]) > 24 or abs(y - 5 - r["xy"][1]) > 18 for r in d["dots"]))
    dots = "".join(
        (f'<circle cx="{r["xy"][0]}" cy="{r["xy"][1]}" r="9"' if r["kind"] == "photos" else
         f'<rect x="{r["xy"][0] - 8}" y="{r["xy"][1] - 8}" width="16" height="16" transform="rotate(45 {r["xy"][0]} {r["xy"][1]})"')
        + f' class="d b{_bin(r["days"])}" data-k="{r["kind"]}" tabindex="0"><title>{html.escape(r["name"])}: {r["days"]:.0f} days ahead of the maples '
        f'({r["springs"]} spring{"s" * (r["springs"] > 1)})</title>{"</circle>" if r["kind"] == "photos" else "</rect>"}'
        for r in sorted(d["dots"], key=lambda r: r["kind"]))
    legend = "".join(f'<span><i class="sw b{i}"></i>{t}</span>' for i, t in enumerate(BIN_LABELS))
    trees = "".join(f'<tr><td>{r["tree"].replace("Maples", "Red or sugar maple")}</td><td>{r["days"]:.0f}</td><td>{_span(r["lo"], r["hi"])}</td><td>{r["springs"]}</td><td>{r["places"]}</td></tr>'
                    for r in d["head_start"] if r["phase"] == "leaves")
    lead_rows = "".join(f'<tr><td>{t}</td>' + "".join(f'<td>{r[f"at_{x}"]:.0f} <small>({_span(*r[f"ci_{x}"])})</small></td>' for x in (36, 39, 42)) + f'<td>{r["places"]}</td></tr>'
                        for t, r in (("City photos", line["photos"]), ("Marked plants", line["plants"])))
    warm = {(r["plant"], r["months"]): r for r in d["warm"]}
    warm_rows = "".join(
        f'<tr><td>{p}</td>' + "".join(f'<td>{warm[(p, m)]["days_per_F"]:.1f} <small>({warm[(p, m)]["lo"]:.1f} to {warm[(p, m)]["hi"]:.1f})</small></td>' for m in ("Feb-Apr", "Mar-Apr"))
        + f'<td>{warm[(p, "Feb-Apr")]["places"]}</td></tr>' for p in dict.fromkeys(r["plant"] for r in d["warm"])).replace("-", "−").replace("Large−", "Large-")
    light = [r for r in d["light"] if r["city_years"] >= MIN_CITY_YEARS]
    keep = ("source", "band", "flower", "city_years", "cities", "open_until_maples", "open_until_honeysuckle", "lost", "lost_lo", "lost_hi")
    steps = lambda c, pre="": "".join(f"{pre} .b{i}{{fill:{x};background:{x}}}" for i, x in enumerate(["var(--none)", *c[:4]]))  # noqa: E731
    dark = "color-scheme:dark;--bg:#141517;--panel:#202226;--ink:#eceef1;--ink2:#a7adb6;--line:#30333a;--land:#24262b;--none:#6d737c;--open:#338ced;--lost:#e76624;--after:#3a3e46;--accent:#84b9f3"
    fill = {
        "STEPS": steps(LIGHT_STEPS[1:]) + steps(list(reversed(DARK_STEPS))[1:], ":root[data-theme=dark]")
        + "@media (prefers-color-scheme:dark){" + steps(list(reversed(DARK_STEPS))[1:], ":root:not([data-theme=light])") + "}",
        "DARK": dark, "VIEW": "112 165 813 450", "STATES": states, "LABELS": labels, "DOTS": dots, "LEGEND": legend, "TREES": trees, "LEADS": lead_rows, "WARM": warm_rows,
        "SPRINGS": str(maples["springs"]), "PLACES": str(maples["places"]), "HEAD": f'{maples["days"]:.0f}', "HEADCI": _span(maples["lo"], maples["hi"]),
        "BLOOD0": f"{100 * blood[0]:.0f}", "BLOOD1": f"{100 * blood[1]:.0f}", "MAPLEERR": f'{d["maple_error_days"]:.0f}', "REPO": html.escape(repo_url),
        "NCITIES": str(line["photos"]["places"]), "DATA": json.dumps([{k: r[k] for k in keep} for r in light], separators=(",", ":")),
    }
    page = TEMPLATE
    for k, v in fill.items():
        page = page.replace(f"@@{k}@@", v)
    return page


TEMPLATE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Amur honeysuckle and spring wildflowers</title>
<script>try{const t=localStorage.getItem('phenocast-theme');if(t==='light'||t==='dark')document.documentElement.dataset.theme=t}catch(e){}</script>
<style>
:root{color-scheme:light;--bg:#fff;--panel:#f6f7f9;--ink:#1d1f23;--ink2:#5b616b;--line:#e3e6ea;--land:#eef0f3;--none:#9aa1ab;--open:#257de0;--lost:#f47230;--after:#d5d9df;--accent:#1757ac}
:root[data-theme=dark]{@@DARK@@}
@media (prefers-color-scheme:dark){:root:not([data-theme=light]){@@DARK@@}}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--ink);font:16px/1.55 system-ui,-apple-system,"Segoe UI",sans-serif}
main{max-width:860px;margin:0 auto;padding:28px 20px 56px}a{color:var(--accent)}
.top{display:flex;justify-content:space-between;align-items:center;gap:12px}.top p{color:var(--ink2);font-size:13px;margin:0}
.seg{display:inline-flex;border:1px solid var(--line);border-radius:999px;padding:2px;background:var(--panel)}.seg button{font:inherit;font-size:13px;border:0;background:transparent;color:var(--ink2);padding:3px 11px;border-radius:999px;cursor:pointer}.seg button[aria-pressed=true]{background:var(--bg);color:var(--ink)}
h1{font-size:32px;line-height:1.15;margin:22px 0 14px;letter-spacing:-.01em;text-wrap:balance}h2{font-size:21px;margin:44px 0 6px}p{max-width:68ch;margin:0 0 12px}.lede{font-size:18px}
.note{color:var(--ink2);font-size:13.5px}.ctl{display:flex;flex-wrap:wrap;gap:8px 14px;margin:14px 0}
.key{display:flex;flex-wrap:wrap;gap:4px 16px;color:var(--ink2);font-size:13px;margin:8px 0}.key span{display:inline-flex;align-items:center;gap:6px}.sw{display:inline-block;width:14px;height:12px;border-radius:3px}.sq{width:10px;height:10px;transform:rotate(45deg);background:var(--ink2)}.rd{width:12px;height:12px;border-radius:50%;background:var(--ink2)}
svg{width:100%;height:auto;display:block}.st{fill:var(--land);stroke:var(--bg);stroke-width:1.5}.stl{font-size:15px;fill:var(--ink2);text-anchor:middle;pointer-events:none}.d{stroke:var(--bg);stroke-width:2}.d:focus-visible{outline:none;stroke:var(--ink)}
.fl{display:grid;grid-template-columns:172px minmax(0,1fr);gap:12px;align-items:center;padding:7px 0;border-top:1px solid var(--line)}.fl b{font-weight:600;font-size:14.5px;line-height:1.25}.fl small{display:block;color:var(--ink2);font-size:12.5px;font-weight:400}
.bar{display:flex;gap:2px;height:22px}.bar i{display:block;min-width:0;font:600 12.5px/22px system-ui,sans-serif;text-align:center;color:#0b0b0b;overflow:hidden}.bar i:first-child{border-radius:4px 0 0 4px}.bar i:last-child{border-radius:0 4px 4px 0}
.o{background:var(--open)}.l{background:var(--lost)}.a{background:var(--after)}
.scroll{overflow-x:auto}table{border-collapse:collapse;font-size:14px;margin:8px 0 12px;font-variant-numeric:tabular-nums}th,td{text-align:left;padding:6px 18px 6px 0;border-top:1px solid var(--line);white-space:nowrap}th{color:var(--ink2);font-weight:500;border-top:0}td small{color:var(--ink2)}
summary{cursor:pointer;color:var(--accent);font-size:14px;margin:12px 0}li{max-width:66ch;margin:0 0 8px}ul{padding-left:20px}footer{color:var(--ink2);font-size:13px;margin-top:40px;border-top:1px solid var(--line);padding-top:12px}
@media (max-width:560px){.fl{grid-template-columns:1fr;gap:4px}h1{font-size:27px}}
@@STEPS@@
</style></head><body><main>
<div class="top"><p><a href="index.html">Invasive plant forecast</a></p><div class="seg" id="theme" role="group" aria-label="Colour theme"><button type="button" data-t="auto">Auto</button><button type="button" data-t="light">Light</button><button type="button" data-t="dark">Dark</button></div></div>
<h1>Amur honeysuckle leafs out weeks before the maples, while spring wildflowers are in bloom</h1>
<p class="lede">Woodland wildflowers bloom in the few sunny weeks before the trees leaf out. We compared Amur honeysuckle with red and sugar maples near it in the same spring. Setting aside a few implausible dates, the honeysuckle was first in all @@SPRINGS@@ comparisons, at @@PLACES@@ places, by a median of @@HEAD@@ days (95% interval @@HEADCI@@).</p>
<p>For bloodroot, we estimate that @@BLOOD0@@% to @@BLOOD1@@% of bloom photos fall after the honeysuckle has leaves but before the maples do. Those are days a flower in open woods has sun and one under honeysuckle is losing it. The two figures come from two ways of dating the honeysuckle, explained below.</p>

<h2>The head start shrinks northward</h2>
<p>On average it is longest in the south, though places differ a lot. Near 42°N the city photos can’t rule out no head start at all.</p>
<svg viewBox="@@VIEW@@" role="img" aria-label="Map of the honeysuckle's head start over maples, in days, by place"><g>@@STATES@@</g><g>@@LABELS@@</g><g>@@DOTS@@</g></svg>
<div class="key">@@LEGEND@@</div><div class="key"><span><i class="sw rd"></i>City photos</span><span><i class="sw sq"></i>Marked plants</span></div>
<div class="scroll"><table><thead><tr><th>Days ahead of the maples</th><th>36°N</th><th>39°N</th><th>42°N</th><th>Places</th></tr></thead><tbody>@@LEADS@@</tbody></table></div>
<p class="note">Lines fitted through each place’s median; 95% intervals in brackets. Marked plants record the first unfolded leaf. City photos show when people first photograph the shrub in leaf, which is later, so that estimate is the cautious one.</p>
<details><summary>Head start over each tree, marked plants</summary><div class="scroll"><table><thead><tr><th>Compared with</th><th>Median days</th><th>95% interval</th><th>Comparisons</th><th>Places</th></tr></thead><tbody>@@TREES@@</tbody></table></div></details>

<h2>Early bloomers lose the most</h2>
<p>Each bar is all of a wildflower’s bloom photos, split by what was in leaf when they were taken. Orange is the part lost under honeysuckle. The intervals are wide (see the table), and north of 41°N the cautious estimate can’t rule out no loss.</p>
<div class="ctl"><div class="seg" id="band" role="group" aria-label="Region"></div><div class="seg" id="src" role="group" aria-label="How the honeysuckle was dated"><button type="button" data-v="photos">City photos (cautious)</button><button type="button" data-v="plants">Marked plants</button></div></div>
<div class="key"><span><i class="sw o"></i>Before the honeysuckle leafs out</span><span><i class="sw l"></i>Honeysuckle in leaf, maples bare</span><span><i class="sw a"></i>After the maples leaf out</span></div>
<div id="bars"></div>
<details><summary>Show as a table with intervals</summary><div class="scroll"><table><thead><tr><th>Wildflower</th><th>Sunny until maples</th><th>Sunny until honeysuckle</th><th>Lost</th><th>95% interval</th><th>City-springs</th><th>Cities</th></tr></thead><tbody id="tab"></tbody></table></div></details>

<h2>Do warm springs make it worse? We can’t tell yet</h2>
<p>Every wildflower here blooms earlier in warm springs. The honeysuckle probably does too, but its records are too few to show whether it moves more or less than the maples. For half of the flowers, whether they move differently from the maples depends on which months are used to measure spring warmth.</p>
<details><summary>Days earlier or later per °F of warmth</summary><div class="scroll"><table><thead><tr><th>Plant</th><th>February to April</th><th>March to April</th><th>Places</th></tr></thead><tbody>@@WARM@@</tbody></table></div><p class="note">Negative means earlier in warm springs. 95% intervals in brackets.</p></details>

<h2>What this does not show</h2>
<ul>
<li><b>It is not a measurement of light.</b> We compare dates of first leaves. Full shade comes later, for the honeysuckle and for the maples.</li>
<li><b>It does not measure harm to these flowers.</b> Field experiments have found that Amur honeysuckle reduces the growth and reproduction of forest herbs beneath it (Gould and Gorchov 2000; Miller and Gorchov 2004). We did not test that.</li>
<li><b>The flowers photographed were mostly not under honeysuckle.</b> The bars show what a flower blooming on the usual dates would meet in a thicket.</li>
<li><b>The honeysuckle evidence is thin.</b> Marked plants come from @@PLACES@@ places. Comparing photos of both plants was possible for only 12 springs in 4 cities, too few to settle which estimate is closer.</li>
<li><b>Upper Midwest:</b> we found no well-dated honeysuckle leaf-out in Wisconsin, and the bars stop at 42.8°N.</li>
</ul>

<h2>How it was done</h2>
<p>Leaf-out dates for honeysuckle and trees come from marked plants in Nature’s Notebook, compared within 25 km in the same spring. We dropped dates far from a species’ usual date for its latitude, by one rule for every species, after seeing a few honeysuckles reported leafing out in June; that removed 5 of 304 honeysuckle dates. Before that step the honeysuckle was first in 33 of 34 comparisons; the exception was a shrub reported leafing out in mid-June. Bloom dates are iNaturalist photos tagged as flowering within 50 km of each city, 2017 to 2025. Maple leaf-out in each city and spring is modelled from daily temperature, with a typical error of @@MAPLEERR@@ days on regions the model had not seen. A similar model for the honeysuckle did no better than a simple latitude line, so we used the observed head start instead. Intervals resample whole places and carry the maple model’s error.</p>
<p>That invasive shrubs in the eastern US leaf out early, and less so farther north, was shown by <a href="https://pubs.usgs.gov/publication/70228153">Maynard-Bean and colleagues (2020)</a>, also with volunteers’ records. What we add is the comparison with wildflower bloom, city by city.</p>
<footer>Data: USA National Phenology Network (Nature’s Notebook), iNaturalist, Daymet. Code: <a href="@@REPO@@">@@REPO@@</a></footer>
</main><script>
const D=@@DATA@@,B=[['all','All'],['south (below 38.5 N)','South of 38.5°N'],['middle','38.5–41°N'],['north (above 41 N)','North of 41°N']];
let band='all',src='photos';const $=i=>document.getElementById(i),pc=v=>Math.round(100*v)+'%';
$('band').innerHTML=B.map(b=>`<button type="button" data-v="${b[0]}">${b[1]}</button>`).join('');
function draw(){const R=D.filter(r=>r.band===band&&r.source===src);
$('bars').innerHTML=R.map(r=>{const t=`${r.flower}: ${pc(r.lost)} lost (95% interval ${pc(r.lost_lo)} to ${pc(r.lost_hi)})`;return `<div class="fl" title="${t}"><b>${r.flower}<small>${r.city_years} springs, ${r.cities} cities</small></b><div class="bar" role="img" aria-label="${t}"><i class="o" style="flex:${r.open_until_honeysuckle}"></i><i class="l" style="flex:${r.lost}">${r.lost>=.07?pc(r.lost):''}</i><i class="a" style="flex:${1-r.open_until_maples}"></i></div></div>`}).join('');
$('tab').innerHTML=R.map(r=>`<tr><td>${r.flower}</td><td>${pc(r.open_until_maples)}</td><td>${pc(r.open_until_honeysuckle)}</td><td>${pc(r.lost)}</td><td>${pc(r.lost_lo)} to ${pc(r.lost_hi)}</td><td>${r.city_years}</td><td>${r.cities}</td></tr>`).join('');
for(const [id,v] of [['band',band],['src',src]])document.querySelectorAll('#'+id+' button').forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.v===v)))}
$('band').onclick=e=>{if(e.target.dataset.v){band=e.target.dataset.v;draw()}};$('src').onclick=e=>{if(e.target.dataset.v){src=e.target.dataset.v;draw()}};draw();
(()=>{const r=document.documentElement,b=document.querySelectorAll('#theme button'),s=()=>b.forEach(x=>x.setAttribute('aria-pressed',String(x.dataset.t===(r.dataset.theme||'auto'))));b.forEach(x=>x.addEventListener('click',()=>{const t=x.dataset.t;t==='auto'?delete r.dataset.theme:r.dataset.theme=t;try{t==='auto'?localStorage.removeItem('phenocast-theme'):localStorage.setItem('phenocast-theme',t)}catch(e){}s()}));s()})();
</script></body></html>
"""


def write(out: Path) -> None:
    out.write_text(render(json.loads((DATA / "honeysuckle_study.json").read_text())))


if __name__ == "__main__":
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent / "output" / FILE
    write(out)
    print(out.name, f"{out.stat().st_size / 1e3:.0f} kB")
