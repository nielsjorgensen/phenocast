"""Local page showing the western sightings, sites and model tests (not published).

Reads what west_data.py and west_fit.py wrote (the labelled results when they exist) and writes
output/explorer/west.html. State and province outlines come from Census and Statistics Canada files.

Run:  cd examples && ../.venv/bin/python west_page.py <cb_2024_us_county_500k.shp> <lcd_000b21a_e.shp>
"""

from __future__ import annotations

import html
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyproj
import shapefile
from shapely.geometry import box, shape
from shapely.ops import transform, unary_union

import calibrate_plants as cp
import range_fit as rf
import west_fit as wf
from build_map_shapes import path_d
from species_explorer import DARK, LIGHT
from west_data import LABELS, OUT, SPECIES

PAGE = cp.OUT / "explorer" / "west.html"
STATES = {"WA", "OR", "CA", "ID", "NV", "UT", "AZ", "NM", "CO", "WY", "MT"}
PROJ = pyproj.Transformer.from_crs("EPSG:4326", "+proj=aea +lat_1=35 +lat_2=48 +lat_0=41 +lon_0=-114 +R=6371000", always_xy=True)
WIDTH = 720.0


def outlines(us: Path, ca: Path) -> dict:
    cache = OUT / "outlines.json"
    if cache.exists():
        return json.loads(cache.read_text())
    parts: dict[str, list] = {}
    r = shapefile.Reader(str(us))
    for i, rec in enumerate(r.iterRecords()):
        if rec["STUSPS"] in STATES:
            parts.setdefault(rec["STUSPS"], []).append(transform(PROJ.transform, shape(r.shape(i).__geo_interface__)))
    r = shapefile.Reader(str(ca), encoding="latin-1")
    to_ll = pyproj.Transformer.from_crs(pyproj.CRS.from_wkt(Path(ca).with_suffix(".prj").read_text()), "EPSG:4326", always_xy=True).transform
    clip = box(-128, 48.9, -109.5, 51.5)
    for i, rec in enumerate(r.iterRecords()):
        if rec["PRUID"] in ("59", "48"):
            g = transform(to_ll, shape(r.shape(i).__geo_interface__).simplify(1500)).buffer(0).intersection(clip)
            if not g.is_empty:
                parts.setdefault({"59": "BC", "48": "AB"}[rec["PRUID"]], []).append(transform(PROJ.transform, g))
    geoms = {k: unary_union([g.buffer(50) for g in v]).simplify(2500) for k, v in parts.items()}
    x0, y0, x1, y1 = unary_union(list(geoms.values())).bounds
    k = WIDTH / (x1 - x0)
    out = {"x0": x0, "y1": y1, "k": k, "h": round((y1 - y0) * k, 1),
           "paths": {s: path_d(g, lambda x: (x - x0) * k, lambda y: (y1 - y) * k) for s, g in geoms.items()},
           "labels": {s: [round((g.representative_point().x - x0) * k), round((y1 - g.representative_point().y) * k)] for s, g in geoms.items()}}
    cache.write_text(json.dumps(out))
    return out


def main(us: Path, ca: Path):
    geo = outlines(us, ca)
    labels = (OUT / "summary_labelled.csv").exists()
    base = pd.read_csv(OUT / "summary.csv").set_index("key")
    lab = pd.read_csv(OUT / "summary_labelled.csv").set_index("key") if labels else pd.DataFrame()
    d = wf.observations(labels)
    sites, _ = wf.build_sites(d)
    xy = lambda la, lo: [round((a - b) * geo["k"] * s, 1) for (a, b, s) in zip(PROJ.transform(lo, la), (geo["x0"], geo["y1"]), (1, -1))]  # noqa: E731
    species = {}
    for key, common, sci, _ in SPECIES:
        used_labels = key in lab.index and (LABELS / f"{key}.csv").exists()
        r = lab.loc[key] if used_labels else base.loc[key]
        file = OUT / f"{key}{'_labelled' if used_labels else ''}_onsets.csv"
        o = pd.read_csv(file, parse_dates=["onset"]) if file.stat().st_size > 5 else pd.DataFrame()
        s_ = d[(d.key == key) & d.use]
        cells = sorted({tuple(xy(a, b)) for a, b in zip(s_.lat.round(1), s_.lon.round(1))})
        pts, dots = [], []
        if len(o):
            for site, g in o.groupby("site"):
                dots.append([*xy(g.lat.iloc[0], g.lon.iloc[0]), int(g.onset.dt.day_of_year.median()), len(g), int(g.elev.iloc[0] * 3.281), g.region.iloc[0]])
            if pd.notna(r.get("loyo")):
                w, cums = rf.add_weather(o, float(r.base_F), r.start)
                e = rf.score(w, cums, "single", "season")
                pts = [[int(x.onset.day_of_year), int(x.onset.day_of_year + v), int(x.season), x.region] for x, v in zip(w.itertuples(), e) if pd.notna(v)]
        n = lambda k: None if pd.isna(r.get(k)) else round(float(r[k]), 1)  # noqa: E731
        species[key] = {"n": common, "sci": sci, "obs": len(s_), "sy": int(r.site_years), "seasons": int(r.seasons), "loyo": n("loyo"),
                        "unseen": n("loro") if n("loro") is not None else n("loso"), "cal": n("calendar"), "v": r.verdict,
                        "lab": used_labels, "cells": cells, "dots": dots, "pts": pts}
    order = sorted(species, key=lambda k: -species[k]["sy"])
    opts = "".join(f'<option value="{k}">{html.escape(species[k]["n"])} ({species[k]["sy"]} site-years)</option>' for k in order)
    states = "".join(f'<path class="st" d="{p}"/>' for p in geo["paths"].values())
    names = "".join(f'<text class="stl" x="{x}" y="{y}">{s}</text>' for s, (x, y) in geo["labels"].items())
    css = "".join(f".b{i}{{fill:{c}}}.sw.b{i}{{background:{c}}}" for i, c in enumerate(LIGHT))
    dark = "".join(f".b{i}{{fill:{c}}}.sw.b{i}{{background:{c}}}" for i, c in enumerate(DARK))
    PAGE.parent.mkdir(parents=True, exist_ok=True)
    PAGE.write_text(f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>The West — phenocast (local)</title><style>
:root{{color-scheme:light;--bg:#fff;--panel:#f6f7f9;--ink:#1d1f23;--ink2:#5b616b;--line:#dfe2e7;--land:#eceef1;--obs:#9aa1ab;--accent:#1757ac}}
{css}
@media (prefers-color-scheme:dark){{:root{{color-scheme:dark;--bg:#191919;--panel:#222429;--ink:#eceef1;--ink2:#a7adb6;--line:#3a3d44;--land:#26282d;--obs:#666c76;--accent:#84b9f3}}{dark}}}
*{{box-sizing:border-box}}body{{margin:0;background:var(--bg);color:var(--ink);font:14.5px/1.45 system-ui,-apple-system,"Segoe UI",sans-serif}}
main{{max-width:1180px;margin:0 auto;padding:22px 20px 40px}}h1{{font-size:24px;margin:0 0 4px}}h2{{font-size:15px;margin:16px 0 2px}}.sub,.note{{color:var(--ink2);margin:0 0 14px;max-width:820px}}.note{{font-size:13px;margin:2px 0 6px}}
a{{color:var(--accent)}}select{{font:inherit;padding:6px 10px;border-radius:8px;border:1px solid var(--line);background:var(--panel);color:var(--ink);max-width:100%}}
.bar{{display:flex;gap:10px 14px;align-items:center;flex-wrap:wrap;margin:0 0 14px}}.grid{{display:grid;grid-template-columns:minmax(0,1.25fr) minmax(300px,1fr);gap:22px;align-items:start}}
.legend{{display:flex;flex-wrap:wrap;gap:5px 14px;color:var(--ink2);font-size:13px;margin:0 0 6px}}.key{{display:inline-flex;gap:6px;align-items:center}}.sw{{width:12px;height:12px;border-radius:50%;display:inline-block}}.sw.o{{width:6px;height:6px;background:var(--obs)}}
svg{{display:block;width:100%;height:auto}}.st{{fill:var(--land);stroke:var(--ink2);stroke-width:.8;stroke-linejoin:round}}.stl{{font-size:15px;font-weight:600;fill:var(--ink2);text-anchor:middle}}
.ob{{fill:var(--obs);opacity:.75}}.site{{stroke:var(--bg);stroke-width:2}}.site:hover{{stroke:var(--ink)}}
.stats{{display:grid;grid-template-columns:repeat(3,1fr);gap:8px;margin:8px 0}}.stat{{background:var(--panel);border-radius:8px;padding:8px 10px;font-size:12.5px;color:var(--ink2)}}.stat b{{display:block;font-size:19px;color:var(--ink)}}
.ax text{{font-size:11px;fill:var(--ink2)}}.ax line{{stroke:var(--line)}}.diag{{stroke:var(--ink2);stroke-dasharray:4 3}}.pt{{fill:var(--accent);fill-opacity:.75;stroke:var(--bg);stroke-width:1.2}}
table{{border-collapse:collapse;font-size:13px;width:100%}}td,th{{text-align:left;padding:4px 8px;border-bottom:1px solid var(--line)}}summary{{cursor:pointer;font-weight:600;margin-top:16px}}
#tip{{position:fixed;display:none;pointer-events:none;background:var(--bg);border:1px solid var(--line);border-radius:7px;padding:6px 9px;font-size:13px;box-shadow:0 3px 10px rgba(0,0,0,.2)}}
@media(max-width:820px){{.grid{{grid-template-columns:1fr}}}}</style></head><body><main>
<h1>The West: what we have so far</h1>
<p class="sub">Local working view: no western forecast is published yet. Each large dot is a site: sightings within 50 km of each other and close in elevation, coloured by its median first-flowering date. <a href="index.html">Eastern species explorer</a></p>
<div class="bar"><label for="s">Species</label><select id="s">{opts}</select><i id="sci"></i></div>
<div class="grid"><section><div class="legend" id="lg"></div><svg id="m" viewBox="-4 -4 {WIDTH + 8:.0f} {geo['h'] + 8:.0f}" role="img" aria-label="Map of western sites by first-flowering date">{states}{names}<g id="ob"></g><g id="si"></g></svg></section>
<aside><b id="vd"></b><p class="note" id="vn"></p><div class="stats" id="st"></div><h2>Predicted against observed</h2><p class="note">One dot per site and year, predicted without using that year. On the line is a perfect prediction.</p><svg id="sc" viewBox="0 0 380 330" role="img" aria-label="Predicted against observed first-flowering dates"></svg>
<details><summary>Sites as a table</summary><table id="tb"></table></details></aside></div></main><div id="tip" role="tooltip"></div>
<script>
const S={json.dumps(species, separators=(",", ":"))};
const $=i=>document.getElementById(i),day=n=>new Date(2025,0,n).toLocaleDateString('en-GB',{{day:'numeric',month:'short'}});
const V={{'accepted':['Accurate enough to forecast','Misses by under 10 days and beats the site\\'s usual date.'],'too imprecise':['Beats the usual date, but too imprecise to forecast','It misses by 10 days or more.'],'rejected':['Not good enough yet','Too few site-years, no better than the usual date, or it fails in places it has not seen.'],'too little data':['Too little data to fit a model','Fewer than 15 site-years with 10 or more sightings.'],'labels disagree with tags':['Labels disagree with people\\'s tags','Dates from the photo model do not match dates from people.']}};
function show(k){{const s=S[k];$('sci').textContent=s.sci;
 const ds=s.dots.map(d=>d[2]),lo=Math.min(...ds),hi=Math.max(...ds),w=Math.max(1,Math.ceil((hi-lo+1)/5)),bin=v=>Math.min(4,Math.floor((v-lo)/w));
 $('lg').innerHTML=(ds.length?[0,1,2,3,4].filter(i=>lo+w*i<=hi).map(i=>'<span class="key"><i class="sw b'+i+'"></i>'+day(lo+w*i)+(w>1?'–'+day(Math.min(hi,lo+w*(i+1)-1)):'')+'</span>').join(''):'')+'<span class="key"><i class="sw o"></i>flowering sightings</span>';
 $('ob').innerHTML=s.cells.map(c=>'<circle class="ob" cx="'+c[0]+'" cy="'+c[1]+'" r="1.6"/>').join('');
 $('si').innerHTML=s.dots.map((d,i)=>'<circle class="site b'+bin(d[2])+'" data-i="'+i+'" cx="'+d[0]+'" cy="'+d[1]+'" r="'+(6+Math.min(6,d[3]))+'"/>').join('');
 const v=V[s.v]||[s.v,''];$('vd').textContent=v[0];$('vn').textContent=v[1]+(s.lab?' Includes photos labelled by the image model.':' People\\'s tags only.');
 const f=x=>x==null?'—':x+' d';$('st').innerHTML=[[s.obs.toLocaleString(),'flowering sightings'],[s.sy,'site-years, '+s.seasons+' seasons'],[f(s.loyo),'typical miss'],[f(s.unseen),'in unseen places'],[f(s.cal),'using the usual date']].map(a=>'<div class="stat"><b>'+a[0]+'</b>'+a[1]+'</div>').join('');
 $('tb').innerHTML='<tr><th>Region</th><th>Elevation</th><th>Median first flowers</th><th>Years</th></tr>'+[...s.dots].sort((a,b)=>a[2]-b[2]).map(d=>'<tr><td>'+d[5]+'</td><td>'+d[4].toLocaleString()+' ft</td><td>'+day(d[2])+'</td><td>'+d[3]+'</td></tr>').join('');
 if(!s.pts.length){{$('sc').innerHTML='<text x="190" y="150" text-anchor="middle" style="fill:var(--ink2);font-size:13px">No model fitted</text>';return}}
 const a=s.pts.flatMap(p=>[p[0],p[1]]),x0=Math.min(...a)-5,x1=Math.max(...a)+5,X=v=>46+(v-x0)/(x1-x0)*324,Y=v=>290-(v-x0)/(x1-x0)*280;let g='<g class="ax">';const step=Math.max(1,Math.ceil((x1-x0)/150));
 for(let m=0;m<12;m+=step){{const v=Math.round((new Date(2025,m,1)-new Date(2025,0,1))/864e5)+1;if(v<x0||v>x1)continue;g+='<line x1="'+X(v)+'" x2="'+X(v)+'" y1="10" y2="290"/><line x1="46" x2="370" y1="'+Y(v)+'" y2="'+Y(v)+'"/><text x="'+X(v)+'" y="305" text-anchor="middle">'+day(v)+'</text><text x="42" y="'+(Y(v)+4)+'" text-anchor="end">'+day(v)+'</text>'}}
 $('sc').innerHTML=g+'<text x="208" y="323" text-anchor="middle">observed</text><text x="50" y="20">predicted</text></g><line class="diag" x1="'+X(x0)+'" y1="'+Y(x0)+'" x2="'+X(x1)+'" y2="'+Y(x1)+'"/>'+s.pts.map((p,i)=>'<circle class="pt" data-p="'+i+'" cx="'+X(p[0])+'" cy="'+Y(p[1])+'" r="4.5"/>').join('');}}
const tip=$('tip');document.addEventListener('mousemove',e=>{{const t=e.target.dataset||{{}},s=S[$('s').value];let h='';if(t.i){{const d=s.dots[t.i];h='<b>'+d[5]+'</b>, '+d[4].toLocaleString()+' ft<br>median first flowers '+day(d[2])+'<br>'+d[3]+(d[3]>1?' years':' year')}}else if(t.p){{const p=s.pts[t.p];h='<b>'+p[3]+', '+p[2]+'</b><br>observed '+day(p[0])+'<br>predicted '+day(p[1])}}
 if(!h){{tip.style.display='none';return}}tip.innerHTML=h;tip.style.display='block';tip.style.left=Math.min(e.clientX+14,innerWidth-tip.offsetWidth-8)+'px';tip.style.top=Math.min(e.clientY+14,innerHeight-tip.offsetHeight-8)+'px'}});
$('s').addEventListener('change',e=>show(e.target.value));show($('s').value);
</script></body></html>""")
    print(f"{PAGE} ({PAGE.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(Path(sys.argv[1]), Path(sys.argv[2]))
