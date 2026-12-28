"""How the season's published forecasts did: one self-contained page from score_season.py's places.csv and summary.csv.

Run:  cd examples && ../.venv/bin/python score_page.py <folder with places.csv and summary.csv> [out.html]
A folder named rehearsal_* gives a page marked as a rehearsal, for local use only. Nothing here is part of the daily site.
"""

from __future__ import annotations

import html
import json
import sys
from pathlib import Path

import pandas as pd

from forecast_species import SPECIES

FILE = "how-did-we-do.html"
NAMES = {s.slug: s.event.common_name for s in SPECIES}
SCALE = (5, 10, 15, 20, 25, 30, 40, 60)


def _n(x: float) -> str:
    return f"{x:.1f}"


def _list(words: list[str]) -> str:
    return words[0] if len(words) == 1 else ", ".join(words[:-1]) + " and " + words[-1]


def _mid(slug: str) -> str:
    return next(s.name for s in SPECIES if s.slug == slug)


def headline(s: pd.DataFrame, year: int) -> tuple[str, str]:
    """Title and first paragraph, worded by the verdicts."""
    judged = s[s.helped.isin(["yes", "no"])]
    if judged.empty:
        return f"Too few photos to score {year}", "No species had ten places with enough photos, so nothing can be said about this spring."
    yes, n = judged[judged.helped == "yes"], len(judged)
    title = f"In {year} the forecasts beat the usual date for " + (f"all {n} species" if len(yes) == n and n > 1 else f"{len(yes)} of {n} species")
    a = judged[["miss28", "usual"]].mean()
    text = f"Four weeks ahead, forecasts typically missed the first flowers by {a.miss28:.0f} days. Each place’s usual date missed by {a.usual:.0f}."
    held, wide = judged.in28.mean(), judged[judged.range_held == "no"].species.tolist()
    text += f" The “8 years in 10” ranges held {held:.0%} of the dates"
    text += f", but were too narrow for {_list([_mid(w) for w in wide])}." if wide else "."
    return title, text


def render(d: pd.DataFrame, s: pd.DataFrame, year: int, rehearsal: bool, repo_url: str = "https://github.com/nielsjorgensen/phenocast") -> str:
    s = s[s.species != "average"].copy()
    shown = s[s.places > 0].sort_values("miss28")
    title, lede = headline(s, year)
    top = next((x for x in SCALE if x >= shown[["miss28", "miss7", "usual"]].max().max()), 60) if len(shown) else 10
    at = lambda v: f"{100 * v / top:.2f}%"  # noqa: E731
    few = lambda r: "" if r.helped in ("yes", "no") else " · too few places to judge"  # noqa: E731
    miss = "".join(
        f'<div class="row"><b>{NAMES[r.species]}<small>{r.places} place{"s" * (r.places != 1)}{few(r)}</small></b>'
        f'<div class="track" role="img" aria-label="{NAMES[r.species]}: forecast missed by {_n(r.miss28)} days, usual date by {_n(r.usual)} days">'
        f'<i class="bar" style="left:{at(min(r.miss28, r.usual))};width:{at(abs(r.miss28 - r.usual))}"></i>'
        f'<i class="pt u" style="left:{at(r.usual)}"></i><i class="pt f" style="left:{at(r.miss28)}"></i></div>'
        f'<span class="val"><b>{_n(r.miss28)}</b> vs {_n(r.usual)}</span></div>' for r in shown.itertuples())
    ticks = "".join(f'<span style="left:{at(t)}">{t}</span>' for t in range(0, top + 1, 5 if top <= 30 else 10))
    held = "".join(
        f'<div class="row"><b>{NAMES[r.species]}<small>{round(r.in28 * r.places)} of {r.places} dates{few(r)}</small></b>'
        f'<div class="track meter" role="img" aria-label="{NAMES[r.species]}: {r.in28:.0%} of dates inside the range"><i class="fill" style="width:{r.in28:.1%}"></i><i class="goal"></i></div>'
        f'<span class="val"><b>{r.in28:.0%}</b></span></div>' for r in shown.itertuples())
    none = [_mid(r.species) for r in s[s.places == 0].itertuples()]
    table = "".join(
        f"<tr><td>{NAMES[r.species]}</td><td>{r.places}</td>" + (
            f"<td>{_n(r.miss28)}</td><td>{_n(r.miss7)}</td><td>{_n(r.usual)}</td><td>{r.usual - r.miss28:+.1f} <small>({r.gain_lo:+.1f} to {r.gain_hi:+.1f})</small></td>"
            f"<td>{r.bias28:+.1f}</td><td>{r.in28:.0%}</td><td>{r.in7:.0%}</td><td>{r.score28:.0f} vs {r.usual_score:.0f}</td><td>{r.helped}</td><td>{r.range_held}</td>"
            if r.places else "<td>–</td>" * 8 + f"<td>{r.helped}</td><td>{r.range_held}</td>") + "</tr>" for r in s.itertuples()).replace("-", "−")
    day = lambda x: f"{pd.Timestamp(x):%-d %b}"  # noqa: E731
    rows = [[r.species, r.place if r.species != "st-johns-wort" else r.county, int(r.photos), day(r.onset), day(r.date28), f"{day(r.lo28)} – {day(r.hi28)}", int(r.err28), day(r.usual), int(r.usual_err), bool(r.in28)]
            for r in d.sort_values(["species", "onset", "place"]).itertuples()]
    fill = {
        "TITLE": html.escape(title), "LEDE": lede, "YEAR": str(year), "MISS": miss, "TICKS": ticks, "HELD": held, "TABLE": table, "REPO": html.escape(repo_url), "DATA": json.dumps(rows, separators=(",", ":")),
        "NAMES": json.dumps({k: NAMES[k] for k in shown.species}),
        "NONE": f"<p class='note'>Not scored, for lack of dates: {_list(none)}.</p>" if none else "",
        "BANNER": f'<p class="banner"><b>Rehearsal, not a result.</b> This shows spring {year}, which was already known when it was scored. The forecasts were rebuilt with perfect 15-day weather forecasts, so they look better than real ones would.</p>' if rehearsal else "",
        "SOURCE": "rebuilt afterwards from the year’s weather" if rehearsal else "taken from the daily record, exactly as published",
    }
    page = TEMPLATE
    for k, v in fill.items():
        page = page.replace(f"@@{k}@@", v)
    return page


DARK = "color-scheme:dark;--bg:#141517;--panel:#202226;--ink:#eceef1;--ink2:#a7adb6;--line:#30333a;--track:#24262b;--f:#338ced;--u:#8b929c;--accent:#84b9f3"
TEMPLATE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>How did the @@YEAR@@ forecasts do?</title>
<script>try{const t=localStorage.getItem('phenocast-theme');if(t==='light'||t==='dark')document.documentElement.dataset.theme=t}catch(e){}</script>
<style>
:root{color-scheme:light;--bg:#fff;--panel:#f6f7f9;--ink:#1d1f23;--ink2:#5b616b;--line:#e3e6ea;--track:#eef0f3;--f:#257de0;--u:#80868f;--accent:#1757ac}
:root[data-theme=dark]{""" + DARK + """}
@media (prefers-color-scheme:dark){:root:not([data-theme=light]){""" + DARK + """}}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--ink);font:16px/1.55 system-ui,-apple-system,"Segoe UI",sans-serif}
main{max-width:860px;margin:0 auto;padding:28px 20px 56px}a{color:var(--accent)}.top{color:var(--ink2);font-size:13px;margin:0}
h1{font-size:32px;line-height:1.15;margin:22px 0 14px;letter-spacing:-.01em;text-wrap:balance}h2{font-size:21px;margin:44px 0 6px}p{max-width:68ch;margin:0 0 12px}.lede{font-size:18px}
.note{color:var(--ink2);font-size:13.5px}.banner{background:var(--panel);border:1px solid var(--line);border-radius:8px;padding:10px 14px;margin:18px 0;max-width:none}
.key{display:flex;flex-wrap:wrap;gap:4px 18px;color:var(--ink2);font-size:13px;margin:10px 0}.key span{display:inline-flex;align-items:center;gap:7px}.key i{position:static;transform:none}
.row{display:grid;grid-template-columns:190px minmax(0,1fr) 88px;gap:18px;align-items:center;padding:9px 0;border-top:1px solid var(--line)}
.row>b{font-weight:600;font-size:14.5px;line-height:1.25}small{color:var(--ink2);font-weight:400}.row small{display:block;font-size:12.5px}.val{font-size:14px;color:var(--ink2);text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap}.val b{color:var(--ink)}
.track{position:relative;height:18px}.track:before{content:"";position:absolute;left:0;right:0;top:8px;height:2px;background:var(--track)}
.track i,.key i{position:absolute;display:block}.bar{top:8px;height:2px;background:var(--ink2)}.pt{width:12px;height:12px;border-radius:50%;top:3px;transform:translateX(-50%);box-shadow:0 0 0 2px var(--bg)}
.f{background:var(--f)}.u{background:var(--bg);border:2.5px solid var(--u)}.key i{width:12px;height:12px;border-radius:50%;position:static}
.axis{position:relative;height:20px;margin:2px 106px 0 208px;color:var(--ink2);font-size:12px}.axis span{position:absolute;transform:translateX(-50%)}
.meter:before{height:12px;top:3px;border-radius:0 4px 4px 0}.fill{left:0;top:3px;height:12px;background:var(--f);border-radius:0 4px 4px 0}.goal{left:80%;top:-1px;width:2px;height:20px;background:var(--ink)}.key i.goal{width:2px;height:14px;border-radius:0}
.scroll{overflow-x:auto}table{border-collapse:collapse;font-size:14px;margin:8px 0 12px;font-variant-numeric:tabular-nums}th,td{text-align:left;padding:6px 16px 6px 0;border-top:1px solid var(--line);white-space:nowrap}th{color:var(--ink2);font-weight:500;border-top:0;vertical-align:bottom}
summary{cursor:pointer;color:var(--accent);font-size:14px;margin:12px 0}select{font:inherit;font-size:14px;padding:5px 8px;border:1px solid var(--line);border-radius:6px;background:var(--panel);color:var(--ink)}
li{max-width:66ch;margin:0 0 8px}ul{padding-left:20px}footer{color:var(--ink2);font-size:13px;margin-top:40px;border-top:1px solid var(--line);padding-top:12px}
@media (max-width:560px){h1{font-size:27px}.row{grid-template-columns:minmax(0,1fr) auto;gap:2px 12px}.track{grid-column:1/-1;grid-row:2;margin:4px 6px}.axis{margin:2px 6px 0}}
</style></head><body><main>
<p class="top"><a href="index.html">Invasive plant forecast</a></p>
@@BANNER@@
<h1>@@TITLE@@</h1>
<p class="lede">@@LEDE@@</p>

<h2>How far off were the dates?</h2>
<p>The typical miss in days, four weeks before each place’s usual date. Further left is better.</p>
<div class="key"><span><i class="f"></i>Forecast</span><span><i class="u"></i>The place’s usual date</span></div>
@@MISS@@
<div class="axis" aria-hidden="true">@@TICKS@@</div>
@@NONE@@

<h2>Did the ranges hold?</h2>
<p>Every forecast comes with a range meant to hold the real date 8 times in 10. Below 7 in 10, we call it too narrow.</p>
<div class="key"><span><i class="goal"></i>8 in 10, the aim</span></div>
@@HELD@@

<details><summary>All the numbers</summary><div class="scroll"><table><thead><tr><th>Species</th><th>Places</th><th>Miss,<br>4 weeks ahead</th><th>Miss,<br>1 week ahead</th><th>Miss,<br>usual date</th><th>Days gained<br>(95% interval)</th><th>Average<br>error</th><th>In range,<br>4 weeks</th><th>In range,<br>1 week</th><th>Range score,<br>forecast vs usual</th><th>Better than<br>usual date?</th><th>Range<br>held?</th></tr></thead><tbody>@@TABLE@@</tbody></table></div>
<p class="note">Misses are root-mean-square, so large ones weigh more. Average error: minus means the forecast was early. Range score: width in days plus 10 for each day a date fell outside; lower is better.</p></details>

<h2>Place by place</h2>
<p><label>Species <select id="sp"></select></label></p>
<div class="scroll"><table><thead><tr><th>Place</th><th>First flowers</th><th>Forecast</th><th>Range</th><th>Off by</th><th>Usual date</th><th>Off by</th><th>Photos</th></tr></thead><tbody id="tab"></tbody></table></div>

<h2>What this does not show</h2>
<ul>
<li><b>One spring is one test.</b> Every place shares the same season’s weather, so many places are not many independent checks.</li>
<li><b>“First flowers” come from photos.</b> The date is when the first 5% of a season’s flowering photos had been taken near a place. The very first flower was earlier.</li>
<li><b>Places are mostly cities,</b> where people take photos. Rural counties are not tested.</li>
<li><b>Most photos were sorted by a computer.</b> Except for garlic mustard, an image classifier decided whether untagged photos show flowers.</li>
</ul>

<h2>How it was done</h2>
<p>Forecasts were @@SOURCE@@. The <a href="@@REPO@@/blob/main/docs/SCORE_2027_PROTOCOL.md">rules for places, photos and scores</a> were written on 28 December 2026, before the 2027 season began.</p>
<footer>Data: iNaturalist, Daymet, Open-Meteo.com. Code: <a href="@@REPO@@">@@REPO@@</a></footer>
</main><script>
const D=@@DATA@@,N=@@NAMES@@,s=document.getElementById('sp'),off=n=>n===0?'on the day':Math.abs(n)+(Math.abs(n)===1?' day ':' days ')+(n<0?'early':'late');
s.innerHTML=Object.entries(N).map(([k,v])=>`<option value="${k}">${v}</option>`).join('');
const draw=()=>document.getElementById('tab').innerHTML=D.filter(r=>r[0]===s.value).map(r=>`<tr><td>${r[1]}</td><td>${r[3]}</td><td>${r[4]}</td><td>${r[5]}${r[9]?'':' <small>(missed)</small>'}</td><td>${off(r[6])}</td><td>${r[7]}</td><td>${off(r[8])}</td><td>${r[2]}</td></tr>`).join('');
s.onchange=draw;draw();
</script></body></html>
"""


def main(source: str, out: str | None = None):
    src = Path(source)
    d, s = pd.read_csv(src / "places.csv", parse_dates=["onset"]), pd.read_csv(src / "summary.csv")
    path = Path(out) if out else src / FILE
    path.write_text(render(d, s, int(d.onset.dt.year.mode()[0]), src.name.startswith("rehearsal")))
    print(path.name, f"{path.stat().st_size / 1e3:.0f} kB")


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    main(*sys.argv[1:])
