"""The county page: every species forecast for one county, in the order they will flower.

One self-contained HTML file, like the species pages: pick a county by search or on the map and see a
season calendar (one row per species, 8-years-in-10 range with the median marked), what comes next, and
what to do about each. The choice is kept in the address (/#55025) so it can be shared, and
remembered in the browser. Places on the Northwest coast are found by search.
"""

from __future__ import annotations

import html
import json

import pandas as pd

from forecast_page import DATA, STATUS_TEXT
from forecast_species import SPECIES, ForecastSpecies
from cheatgrass_page import FILE as CHEATGRASS
from mismatch_page import FILE as STUDY

DEFAULT = "55025"
FILE = "index.html"  # the site's front page


def _payload(results: dict[str, pd.DataFrame], species, season: int) -> tuple[dict, dict]:
    """Species facts, and for each place its name and [species, p10, p25, median, p75, p90, status, recorded, first year]."""
    y0 = pd.Timestamp(season, 1, 1)
    day = lambda c: [None if pd.isna(d) else int((d - y0).days) for d in c]  # noqa: E731  days since 1 January
    sp_out, places = [], {}
    codes = list(STATUS_TEXT)
    for i, sp in enumerate(species):
        df = results[sp.slug]
        sp_out.append({"n": sp.event.common_name, "m": sp.name, "u": f"{sp.slug}.html", "mg": sp.manage,
                       "west": sp.points, "from": f"{pd.Timestamp(f'{season}-{sp.event.start}'):%-d %B}"})
        cols = zip(df.geoid, df["name"], df["state"], *(day(pd.to_datetime(df[c])) for c in ("p10", "p25", "median", "p75", "p90")),
                   df["status"], df["recorded"], df["first_year"], df["elev_ft"] if sp.points else [None] * len(df))
        for g, name, st, a, b, m, c, e, status, rec, first, elev in cols:
            p = places.setdefault(g, {"n": name, "s": st, "f": [], **({"e": int(elev)} if sp.points else {})})
            if m is not None:
                p["f"].append([i, a, b, m, c, e, codes.index(status), int(rec), None if pd.isna(first) else int(first)])
    return sp_out, places


def render_county_page(results: dict[str, pd.DataFrame], *, season: int, today: pd.Timestamp, repo_url: str | None = None,
                       species: tuple[ForecastSpecies, ...] = SPECIES) -> str:
    shapes = json.loads((DATA / "map_shapes.json").read_text())
    facts, places = _payload(results, species, season)
    label = lambda p: f"{p['n'].split(' (')[0]}, {p['s']}" + (f" ({p['e']:,} ft)" if "e" in p else "")  # noqa: E731
    labels = {g: label(p) for g, p in places.items()}
    shown = set(places)
    counties = "".join(f'<path class="c{"" if g in shown else " out"}" data-g="{g}" d="{c["d"]}"/>' for g, c in shapes["counties"].items())
    states = "".join(f'<path class="stb" d="{d}"/>' for d in shapes["states"].values())
    names = "".join(f'<text class="stl" x="{x}" y="{y}">{s}</text>' for s, (x, y) in shapes["labels"].items())
    options = "".join(f'<option value="{html.escape(v)}">' for v in sorted(labels.values()))
    links = "".join(f'<a href="{f["u"]}">{html.escape(f["n"])}</a>' for f in facts)
    y0 = pd.Timestamp(season, 1, 1)
    data = json.dumps({"sp": facts, "p": places, "lab": {v.lower(): g for g, v in labels.items()}, "y": season, "today": int((today - y0).days),
                       "def": DEFAULT if DEFAULT in places else next(iter(places))}, separators=(",", ":"))
    repo = f' Code and validation: <a href="{html.escape(repo_url)}">{html.escape(repo_url.split("//")[-1])}</a>.' if repo_url else ""
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Invasive plants in your county — {season}</title>
<meta name="description" content="When invasive plants will flower in your county this year, in order, and what to do about each one.">
<script>try{{const t=localStorage.getItem('phenocast-theme');if(t==='light'||t==='dark')document.documentElement.dataset.theme=t}}catch(e){{}}</script>
<style>
:root{{color-scheme:light;--bg:#fff;--panel:#f6f7f9;--ink:#1d1f23;--ink2:#5b616b;--line:#e3e6ea;--land:#cfe2fb;--out:#e9ebee;--band1:#cfe2fb;--band2:#84b9f3;--accent:#1757ac}}
:root[data-theme=dark]{{color-scheme:dark;--bg:#141517;--panel:#202226;--ink:#eceef1;--ink2:#a7adb6;--line:#30333a;--land:#2b4263;--out:#24262b;--band1:#22344f;--band2:#2f5f9c;--accent:#84b9f3}}
@media (prefers-color-scheme:dark){{:root:not([data-theme=light]){{color-scheme:dark;--bg:#141517;--panel:#202226;--ink:#eceef1;--ink2:#a7adb6;--line:#30333a;--land:#2b4263;--out:#24262b;--band1:#22344f;--band2:#2f5f9c;--accent:#84b9f3}}}}
*{{box-sizing:border-box}}body{{margin:0;background:var(--bg);color:var(--ink);font:15px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif}}
main{{max-width:1120px;margin:0 auto;padding:28px 20px 56px}}a{{color:var(--accent)}}
.top{{display:flex;justify-content:space-between;align-items:center;gap:12px}}.eyebrow{{color:var(--ink2);font-size:13px;margin:0}}
.theme{{display:inline-flex;border:1px solid var(--line);border-radius:999px;padding:2px;background:var(--panel)}}.theme button{{font:inherit;font-size:12.5px;border:0;background:transparent;color:var(--ink2);padding:3px 10px;border-radius:999px;cursor:pointer}}.theme button[aria-pressed=true]{{background:var(--bg);color:var(--ink)}}
nav.species{{display:flex;flex-wrap:wrap;gap:4px 18px;font-size:14.5px;border-bottom:1px solid var(--line);margin:10px 0 22px}}nav.species a{{color:var(--ink2);text-decoration:none;padding:6px 0 8px;margin-bottom:-1px;border-bottom:2px solid transparent}}nav.species a:hover{{color:var(--ink)}}nav.species a[aria-current]{{color:var(--ink);font-weight:600;border-color:var(--accent)}}
h1{{font-size:30px;line-height:1.15;margin:0 0 14px;letter-spacing:-.01em}}h2{{font-size:20px;margin:0 0 2px}}
.grid{{display:grid;grid-template-columns:minmax(0,1.55fr) minmax(280px,1fr);gap:32px;align-items:start}}
.search{{display:block;width:100%;max-width:440px;font:inherit;padding:10px 12px;border:1px solid var(--line);border-radius:8px;background:var(--panel);color:var(--ink);margin:0 0 22px}}
.next{{font-size:17px;margin:2px 0 18px;max-width:62ch}}.note{{color:var(--ink2);font-size:13px;margin:6px 0 0}}
.ax{{position:relative;height:20px;margin-left:190px;color:var(--ink2);font-size:12px}}.ax span{{position:absolute;transform:translateX(-50%);white-space:nowrap}}
.row{{border-top:1px solid var(--line)}}.row summary{{display:grid;grid-template-columns:180px minmax(0,1fr);gap:10px;align-items:center;padding:11px 0;cursor:pointer;list-style:none}}.row summary::-webkit-details-marker{{display:none}}
.row summary b{{display:block;font-weight:600;line-height:1.3}}.row small{{color:var(--ink2);font-size:13px}}
.bar{{position:relative;height:26px}}.bar i{{position:absolute;display:block}}.g{{top:-11px;bottom:-11px;width:1px;background:var(--line)}}.r1{{top:5px;height:16px;border-radius:4px;background:var(--band1)}}.r2{{top:5px;height:16px;border-radius:4px;background:var(--band2)}}.md{{top:1px;height:24px;width:3px;margin-left:-1px;border-radius:2px;background:var(--accent)}}.td{{top:-11px;bottom:-11px;border-left:1.5px dashed var(--ink2)}}
.do{{padding:0 0 14px 190px;font-size:14.5px;max-width:78ch}}.do p{{margin:0 0 8px}}.row summary:focus-visible{{outline:2px solid var(--accent);outline-offset:2px}}
.key{{display:flex;flex-wrap:wrap;gap:4px 16px;color:var(--ink2);font-size:13px;margin:0 0 12px}}.key span{{display:inline-flex;align-items:center;gap:6px}}.key i{{position:static;display:inline-block;width:18px;height:12px}}.key .md{{width:3px;height:16px;margin:0}}
.row summary b::after{{content:"";display:inline-block;width:6px;height:6px;margin:0 0 3px 8px;border:solid var(--ink2);border-width:0 1.5px 1.5px 0;transform:rotate(-45deg)}}.row[open] summary b::after{{transform:rotate(45deg)}}
.none{{color:var(--ink2);font-size:14px;margin:16px 0 0;border-top:1px solid var(--line);padding-top:12px}}
svg.map{{width:100%;height:auto;display:block}}.c{{fill:var(--land);stroke:var(--bg);stroke-width:.6;cursor:pointer}}.c.out{{fill:var(--out);cursor:default}}.c:not(.out):hover{{fill:var(--band2)}}.c.sel{{fill:var(--accent)}}.stb{{fill:none;stroke:var(--ink2);stroke-width:1.2;pointer-events:none}}.stl{{font-size:26px;font-weight:600;fill:var(--ink);text-anchor:middle;pointer-events:none;opacity:.75}}
.study{{margin:34px 0 0;padding:12px 14px;background:var(--panel);border-radius:8px}}
footer{{color:var(--ink2);font-size:12.5px;margin-top:36px;border-top:1px solid var(--line);padding-top:12px}}
@media (max-width:860px){{.grid{{grid-template-columns:1fr}}}}
@media (max-width:560px){{.row summary{{grid-template-columns:1fr;gap:6px}}.ax{{margin-left:0}}.do{{padding-left:0}}h1{{font-size:26px}}.g,.td{{top:0;bottom:0}}}}
</style></head><body><main>
<div class="top"><p class="eyebrow">Invasive plant forecast, {season}</p><div class="theme" role="group" aria-label="Colour theme"><button type="button" data-t="auto">Auto</button><button type="button" data-t="light">Light</button><button type="button" data-t="dark">Dark</button></div></div>
<nav class="species" aria-label="Pages"><a href="{FILE}" aria-current="page">Your county</a>{links}</nav>
<h1>What will flower in your county, and when?</h1>
<input class="search" id="q" list="places" placeholder="Find your county…" aria-label="Find your county"><datalist id="places">{options}</datalist>
<div class="grid"><section aria-live="polite">
<h2 id="cn"></h2><p class="next" id="nx"></p>
<p class="key"><span><i class="r1"></i>8 years in 10</span><span><i class="r2"></i>half of years</span><span><i class="md"></i>middle date</span><span>Dates are for the first flowers to open. Open a row for what to do.</span></p>
<div class="ax" id="ax" aria-hidden="true"></div><div id="rows"></div><p class="none" id="no"></p>
</section>
<aside><svg class="map" viewBox="{shapes['viewBox']}" role="img" aria-label="Map of counties to choose from; the search box above does the same">{counties}{states}{names}</svg>
<p class="note">Click a county or search for it. Grey counties have no forecast: our models haven't been tested there. On the Northwest coast we forecast single places for St. John's wort; find them by searching for a county.</p></aside></div>
<p class="study"><b>Studies:</b> <a href="{STUDY}">Amur honeysuckle leafs out weeks before the maples, while spring wildflowers are in bloom</a> · <a href="{CHEATGRASS}">When cheatgrass dries out, and turns into fire fuel</a> (the West)</p>
<footer>Dates are for the earliest plants; a typical plant opens a few days later. How each forecast is made and how well it did in testing is on its own page.
Forecast by phenocast, {today:%-d %B %Y}.{repo} Observations: iNaturalist and USA-NPN Nature's Notebook. Weather: Open-Meteo.com (CC&nbsp;BY&nbsp;4.0) and Daymet V4&nbsp;R1, ORNL&nbsp;DAAC (doi:10.3334/ORNLDAAC/2129). Boundaries: U.S. Census Bureau; Statistics Canada (Open Government Licence – Canada). Not a substitute for local scouting.</footer>
</main><script>
const D={data};
(function(){{const r=document.documentElement,b=document.querySelectorAll('.theme button'),s=()=>b.forEach(x=>x.setAttribute('aria-pressed',String(x.dataset.t===(r.dataset.theme||'auto'))));b.forEach(x=>x.addEventListener('click',()=>{{const t=x.dataset.t;t==='auto'?delete r.dataset.theme:r.dataset.theme=t;try{{t==='auto'?localStorage.removeItem('phenocast-theme'):localStorage.setItem('phenocast-theme',t)}}catch(e){{}}s()}}));s()}})();
const $=i=>document.getElementById(i),date=n=>new Date(D.y,0,1+n),fmt=n=>date(n).toLocaleDateString('en-GB',{{day:'numeric',month:'short'}}),long=n=>date(n).toLocaleDateString('en-GB',{{day:'numeric',month:'long'}}),short=p=>p.n.split(' (')[0];
function show(g,keep){{const p=D.p[g];if(!p)return;const f=[...p.f].sort((a,b)=>a[3]-b[3]||a[1]-b[1]);
 document.querySelectorAll('.c.sel').forEach(e=>e.classList.remove('sel'));const el=document.querySelector('.c[data-g="'+g+'"]');if(el)el.classList.add('sel');
 $('cn').textContent=short(p)+', '+p.s+(p.e!=null?', '+p.e.toLocaleString()+' ft':'');
 const now=f.filter(x=>x[6]===0),ahead=f.filter(x=>x[6]!==0&&x[6]!==4),name=x=>D.sp[x[0]].m,list=a=>a.length<2?a.join(''):a.slice(0,-1).join(', ')+' and '+a[a.length-1];
 let t=now.length?'Likely flowering now: '+list(now.map(name))+'. ':'';
 if(ahead.length){{const a=ahead[0];t+=(now.length?'Next':'First up')+': '+name(a)+', around '+long(a[3])+(ahead[1]?', then '+name(ahead[1])+' around '+long(ahead[1][3]):'')+'.'}}$('nx').textContent=t;
 let lo=Math.min(...f.map(x=>x[1])),hi=Math.max(...f.map(x=>x[5]));if(D.today>lo-45&&D.today<hi+20){{lo=Math.min(lo,D.today);hi=Math.max(hi,D.today)}}lo-=6;hi+=6;const X=v=>((v-lo)/(hi-lo)*100).toFixed(2)+'%';
 let ticks=[];for(let m=0;m<12;m++){{const v=Math.round((new Date(D.y,m,1)-new Date(D.y,0,1))/864e5);if(v>=lo&&v<=hi)ticks.push(v)}}if(ticks.length<2)for(let m=0;m<12;m++){{const v=Math.round((new Date(D.y,m,15)-new Date(D.y,0,1))/864e5);if(v>=lo&&v<=hi)ticks.push(v)}}
 $('ax').innerHTML=ticks.map(v=>'<span style="left:'+X(v)+'">'+fmt(v)+'</span>').join('');
 const grid=ticks.map(v=>'<i class="g" style="left:'+X(v)+'"></i>').join('')+(D.today>=lo&&D.today<=hi?'<i class="td" style="left:'+X(D.today)+'" title="Today"></i>':'');
 $('rows').innerHTML=f.map(x=>{{const s=D.sp[x[0]],w=(a,b)=>'left:'+X(a)+';width:'+((b-a)/(hi-lo)*100).toFixed(2)+'%';
  const rec=s.west?'':x[7]===1?'Recorded in this county'+(x[8]?' since '+x[8]:'')+'.':x[7]===0?'Not recorded in this county yet, so a find here is worth reporting.':'';
  return '<details class="row"><summary><span><b>'+s.n+'</b><small>'+['likely flowering now','likely within 6 days','likely within 2 weeks','around '+long(x[3]),'unlikely this season'][x[6]]+'</small></span><span class="bar" role="img" aria-label="8 years in 10 between '+long(x[1])+' and '+long(x[5])+', middle date '+long(x[3])+'">'+grid+'<i class="r1" style="'+w(x[1],x[5])+'"></i><i class="r2" style="'+w(x[2],x[4])+'"></i><i class="md" style="left:'+X(x[3])+'"></i></span></summary><div class="do"><p><b>8 years in 10 between '+long(x[1])+' and '+long(x[5])+'.</b> '+rec+'</p>'+s.mg.replaceAll('{{county}}',short(p)).replaceAll('{{p10}}',long(x[1])).replaceAll('{{median}}',long(x[3]))+'<p><a href="'+s.u+'#'+g+'">See the '+s.m+' map and how good this forecast is</a></p></div></details>'}}).join('');
 const has=new Set(f.map(x=>x[0])),miss=D.sp.map((s,i)=>i).filter(i=>!has.has(i)&&D.sp[i].west===(p.e!=null));$('no').textContent=miss.length?'No forecast here for '+list(miss.map(i=>D.sp[i].m))+': our model'+(miss.length>1?'s haven':' hasn')+'\\'t been tested in this area. '+(miss.length>1?'They':'It')+' may still grow here.':'';$('no').style.display=miss.length?'':'none';
 if(!keep){{history.replaceState(null,'','#'+g);try{{localStorage.setItem('phenocast-county',g)}}catch(e){{}}}}}}
document.querySelector('svg.map').addEventListener('click',e=>{{const g=e.target.dataset&&e.target.dataset.g;if(g&&D.p[g])show(g)}});
$('q').addEventListener('change',e=>{{const g=D.lab[e.target.value.trim().toLowerCase()];if(g){{show(g);e.target.value='';e.target.blur()}}}});
addEventListener('hashchange',()=>show(location.hash.slice(1),true));
let g0=location.hash.slice(1);if(!D.p[g0])try{{g0=localStorage.getItem('phenocast-county')}}catch(e){{}}show(D.p[g0]?g0:D.def,true);
</script></body></html>
"""
