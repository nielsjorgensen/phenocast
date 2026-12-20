"""A local page for looking at every calibrated range-wide species side by side.

For each species: a county map of the typical first-flowering date (median over 2001-2024,
from the county bundles), the fit statistics, observed vs predicted onset dates (each predicted
with the threshold refitted without its year), and the start-date x base-temperature error grid.

Run:  cd examples && ../.venv/bin/python species_explorer.py
Writes examples/output/explorer/index.html (self-contained; open it in a browser).
"""

from __future__ import annotations

import html
import json
from pathlib import Path

import numpy as np
import pandas as pd

import calibrate_plants as cp
import phenocast as pc
import range_fit as rf

OUT = cp.OUT / "explorer"
DATE = "2026-12-19"
LIGHT = ["#84b9f3", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
DARK = ["#cce3fd", "#84b9f3", "#519ced", "#2370cd", "#1757ac"]


def species_list() -> list[dict]:
    summary = pd.read_csv(cp.OUT / "species_fit_summary.csv").set_index("key")
    labelled = pd.read_csv(cp.OUT / "species_fit_labelled_summary.csv").set_index("key")
    out = []
    for e in pc.catalog.events():
        if e.stage != "flowering_onset_range":
            continue
        if e.species == "garlic_mustard":
            onsets = pd.read_csv(cp.OUT / "range_fit_onsets.csv", parse_dates=["onset"])
            onsets = onsets[(onsets.source == "iNaturalist") & (onsets.region != "West")].drop(columns=["dd_at_onset"], errors="ignore")
            scan = pd.read_csv(cp.OUT / "range_fit_scan.csv").rename(columns={"single_LOYO": "loyo"})
            county = cp.OUT / f"county_bundle_range_{DATE}.json"
            calendar = rf.rmse(rf.local_calendar(onsets.reset_index(drop=True)))
        elif (cp.OUT / "species_fit" / f"{e.species}_labelled_onsets.csv").exists() and "labelled" in (e.source or ""):
            # fitted from photos labelled in flower (examples/label_flowers)
            key = f"{e.species}_labelled"
            onsets = pd.read_csv(cp.OUT / "species_fit" / f"{key}_onsets.csv", parse_dates=["onset"])
            scan = pd.read_csv(cp.OUT / "species_fit" / f"{key}_scan.csv")
            county = sorted(cp.OUT.glob(f"county_bundle_species-{e.species}_*.json"))[-1]
            calendar = float(labelled.loc[key, "calendar_rmse"])
        else:
            onsets = pd.read_csv(cp.OUT / "species_fit" / f"{e.species}_onsets.csv", parse_dates=["onset"])
            scan = pd.read_csv(cp.OUT / "species_fit" / f"{e.species}_scan.csv")
            county = cp.OUT / f"county_bundle_species-{e.species}_{DATE}.json"
            calendar = float(summary.loc[e.species, "calendar_rmse"])
        out.append({"event": e, "onsets": onsets.reset_index(drop=True), "scan": scan, "county": county, "calendar": calendar})
    return out


def observed_vs_predicted(sp) -> tuple[list, float, float, float]:
    e, d0 = sp["event"], sp["onsets"]
    d, cums = rf.add_weather(d0, float(e.base), e.start)
    loyo = rf.score(d, cums, "single", "season")
    loro = rf.score(d, cums, "single", "region")
    pts = [[int(o.day_of_year), int(o.day_of_year + err), reg] for o, err, reg in zip(d.onset, loyo, d.region) if pd.notna(err)]
    return pts, rf.rmse(loyo), rf.rmse(loro), float(loyo.mean())


def build():
    OUT.mkdir(parents=True, exist_ok=True)
    shapes = json.loads((Path(__file__).parent / "data" / "map_shapes.json").read_text())
    payload, options = {}, []
    for sp in species_list():
        e = sp["event"]
        bundle = json.loads(sp["county"].read_text())
        tag = "range" if e.species == "garlic_mustard" else f"species-{e.species}"
        for ca in sorted(cp.OUT.glob(f"county_bundle_{tag}-canada_*.json"))[-1:]:  # export_canada_county_dates.py
            bundle["counties"] += json.loads(ca.read_text())["counties"]
        counties = {c["geoid"]: [round(c["doy_p10"]), round(c["doy_p50"]), round(c["doy_p90"])] for c in bundle["counties"]}
        pts, loyo, loro, bias = observed_vs_predicted(sp)
        scan = sp["scan"][["start", "base_F", "loyo"]].dropna()
        payload[e.species] = {
            "name": e.common_name, "sci": e.scientific_name, "threshold": e.threshold, "base": e.base,
            "start": e.start, "n": len(sp["onsets"]), "seasons": int(sp["onsets"].season.nunique()),
            "sites": int(sp["onsets"].site.nunique()), "loyo": round(loyo, 1), "loro": round(loro, 1),
            "bias": round(bias, 1), "calendar": round(sp["calendar"], 1),
            "sd": e.extra.get("forecast_model_sd_days"), "counties": counties, "points": pts,
            "scan": [[r.start, int(r.base_F), round(float(r.loyo), 2)] for r in scan.itertuples()],
            "notes": e.notes or "",
        }
        options.append((e.species, e.common_name))
    county_paths = "".join(f'<path class="c" data-g="{g}" d="{c["d"]}"/>' for g, c in shapes["counties"].items())
    state_paths = "".join(f'<path class="stb" d="{d}"/>' for d in shapes["states"].values())
    labels = "".join(f'<text class="stl" x="{x}" y="{y}">{st}</text>' for st, (x, y) in shapes["labels"].items())
    names = {g: f'{c["name"].split(" (")[0]}, {c["state"]}' for g, c in shapes["counties"].items()}
    sel = "".join(f'<option value="{k}">{html.escape(n)}</option>' for k, n in options)
    data = json.dumps({"species": payload, "names": names}, separators=(",", ":"))
    css_l = "".join(f".b{i}{{fill:{c}}}.sw.b{i}{{background:{c}}}" for i, c in enumerate(LIGHT))
    css_d = "".join(f"--x .b{i}{{fill:{c}}}--x .sw.b{i}{{background:{c}}}" for i, c in enumerate(DARK)).replace("--x ", ":root:not([data-theme=light]) ")
    page = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Species explorer — phenocast (local)</title>
<style>
:root{{color-scheme:light;--bg:#fff;--panel:#f6f7f9;--ink:#1d1f23;--ink2:#5b616b;--line:#e3e6ea;--out:#e9ebee;--stb:#1d1f23;--accent:#1757ac;--dot:#2370cd;--band:#cfe2fb}}
@media (prefers-color-scheme: dark){{:root:not([data-theme=light]){{color-scheme:dark;--bg:#191919;--panel:#222429;--ink:#eceef1;--ink2:#a7adb6;--line:#33363d;--out:#2a2c31;--stb:#eceef1;--accent:#84b9f3;--dot:#84b9f3;--band:#22344f}}{css_d}}}
*{{box-sizing:border-box}} body{{margin:0;background:var(--bg);color:var(--ink);font:14.5px/1.45 system-ui,-apple-system,"Segoe UI",sans-serif}}
main{{max-width:1240px;margin:0 auto;padding:22px 20px 40px}}
h1{{font-size:24px;margin:0 0 4px}} .sub{{color:var(--ink2);margin:0 0 16px}}
.bar{{display:flex;gap:12px;align-items:center;flex-wrap:wrap;margin:0 0 14px}}
select{{font:inherit;padding:6px 10px;border-radius:8px;border:1px solid var(--line);background:var(--panel);color:var(--ink)}}
.grid{{display:grid;grid-template-columns:minmax(0,1.35fr) minmax(320px,1fr);gap:20px;align-items:start}}
.panel{{background:var(--panel);border-radius:12px;padding:14px 16px}}
.legend{{display:flex;flex-wrap:wrap;gap:5px 12px;color:var(--ink2);font-size:12.5px;margin:0 0 6px}}
.key{{display:inline-flex;align-items:center;gap:5px}} .sw{{width:13px;height:13px;border-radius:3px;display:inline-block}} .sw.out{{background:var(--out)}}
{css_l}
svg{{display:block;width:100%;height:auto}} .c{{fill:var(--out);stroke:var(--bg);stroke-width:.5}}
.stb{{fill:none;stroke:var(--stb);stroke-width:1.1;opacity:.75;pointer-events:none}}
.stl{{font-size:24px;font-weight:700;fill:var(--ink);text-anchor:middle;pointer-events:none;paint-order:stroke;stroke:var(--bg);stroke-width:4px}}
.stats{{display:grid;grid-template-columns:repeat(3,1fr);gap:8px;margin:0 0 12px}}
.stat{{background:var(--bg);border-radius:8px;padding:8px 10px}} .stat b{{display:block;font-size:19px}} .stat span{{color:var(--ink2);font-size:12px}}
h3{{font-size:14px;margin:14px 0 4px}} .note{{color:var(--ink2);font-size:12.5px;margin:2px 0 0}}
.axis text{{font-size:10.5px;fill:var(--ink2)}} .axis line,.axis path{{stroke:var(--line)}}
.pt{{fill:var(--dot);fill-opacity:.75;stroke:var(--bg);stroke-width:1.2}} .diag{{stroke:var(--ink2);stroke-dasharray:4 3}}
.cell text{{font-size:10px;fill:var(--ink);pointer-events:none}} .best{{stroke:var(--ink);stroke-width:2}}
.calbar{{fill:var(--band)}} .calmed{{stroke:var(--accent);stroke-width:3}} .cal text{{font-size:11.5px;fill:var(--ink)}} .cal .ax{{font-size:10.5px;fill:var(--ink2)}}
.c.picked{{stroke:var(--ink);stroke-width:2.2}} .callab.cur{{font-weight:700}}
#tip{{position:fixed;pointer-events:none;background:var(--bg);color:var(--ink);border:1px solid var(--line);border-radius:7px;padding:6px 9px;font-size:12.5px;display:none;box-shadow:0 3px 10px rgba(0,0,0,.15)}}
@media (max-width:900px){{.grid{{grid-template-columns:1fr}}}}
</style></head><body><main>
<h1>Species explorer</h1>
<p class="sub">Local working view of phenocast's range-wide first-flowering thresholds (not published). Map: median first-flowering date by county (census division in Ontario and Quebec), 2001–2024 (Daymet); grey = model not tested at these latitudes (no fitting sites there), which says nothing about whether the plant grows there.</p>
<div class="bar"><label for="sp">Species</label><select id="sp">{sel}</select><span id="sci" class="note"></span></div>
<div class="grid">
 <section class="panel"><div class="legend" id="legend"></div>
  <svg viewBox="{shapes['viewBox']}" id="map" role="img" aria-label="County map of median first-flowering date">{county_paths}{state_paths}{labels}</svg>
  <h3 id="calh">Flowering calendar</h3><p class="note">Click a county: every calibrated species, 8 years in 10 (bar) and median (tick).</p>
  <svg id="cal" viewBox="0 0 700 60" role="img" aria-label="Flowering calendar for the selected county"></svg></section>
 <aside class="panel">
  <div class="stats" id="stats"></div>
  <h3>Observed vs predicted onset (each year predicted without itself)</h3>
  <svg id="scatter" viewBox="0 0 360 300" role="img" aria-label="Observed versus predicted onset day"></svg>
  <h3>Error by count start and base temperature (leave-one-year-out RMSE, days)</h3>
  <svg id="heat" viewBox="0 0 360 150" role="img" aria-label="Error grid"></svg>
  <p class="note" id="notes"></p>
 </aside>
</div></main><div id="tip"></div>
<script>
const D={data};
const tip=document.getElementById('tip'), sel=document.getElementById('sp');
const fmt=d=>{{const x=new Date(2025,0,1);x.setDate(d);return x.toLocaleDateString('en-GB',{{day:'numeric',month:'short'}})}};
function show(t,e){{tip.innerHTML=t;tip.style.display='block';tip.style.left=Math.min(e.clientX+12,innerWidth-tip.offsetWidth-8)+'px';tip.style.top=(e.clientY+12)+'px'}}
function hide(){{tip.style.display='none'}}
const lum=h=>{{const n=parseInt(h.slice(1),16),r=(n>>16)/255,g=((n>>8)&255)/255,b=(n&255)/255;return 0.2126*r+0.7152*g+0.0722*b}};
function render(k){{
  const s=D.species[k]; document.getElementById('sci').innerHTML='<i>'+s.sci+'</i>';
  const meds=Object.values(s.counties).map(v=>v[1]).sort((a,b)=>a-b), lo=meds[0], hi=meds[meds.length-1], w=Math.max(1,Math.ceil((hi-lo+1)/5));
  const edges=[1,2,3,4].map(i=>lo+w*i), bin=d=>{{for(let i=0;i<4;i++) if(d<edges[i]) return i; return 4}};
  document.querySelectorAll('#map .c').forEach(p=>{{const v=s.counties[p.dataset.g];p.setAttribute('class','c'+(v?' b'+bin(v[1]):''))}});
  const labs=['by '+fmt(edges[0]-1)].concat([0,1,2].map(i=>fmt(edges[i])+'–'+fmt(edges[i+1]-1))).concat(['from '+fmt(edges[3])]);
  document.getElementById('legend').innerHTML=labs.map((l,i)=>'<span class="key"><i class="sw b'+i+'"></i>'+l+'</span>').join('')+'<span class="key"><i class="sw out"></i>not tested here (not a range map)</span>';
  const startTxt={{'01-01':'1 Jan','02-01':'1 Feb','03-01':'1 Mar','04-01':'1 Apr'}}[s.start];
  const st=[[s.threshold.toLocaleString()+' °F-d','from '+startTxt+', base '+s.base+' °F'],[s.loyo+' d','error, year left out'],[s.loro+' d','error, region left out'],
            [s.calendar+' d','each site\\'s own calendar'],[s.n+' ('+s.seasons+')','site-years (seasons)'],[(s.sd!=null?'±'+s.sd+' d':'—'),'forecast spread']];
  document.getElementById('stats').innerHTML=st.map(x=>'<div class="stat"><b>'+x[0]+'</b><span>'+x[1]+'</span></div>').join('');
  // scatter
  const P=s.points, all=P.flatMap(p=>[p[0],p[1]]), a=Math.min(...all)-5, b=Math.max(...all)+5, L=52,R=10,T=10,B=30,W=360,H=300;
  const X=v=>L+(v-a)/(b-a)*(W-L-R), Y=v=>H-B-(v-a)/(b-a)*(H-T-B);
  let g='<g class="axis">';for(let m=1;m<=8;m++){{const v=Math.round((new Date(2025,m-1,1)-new Date(2025,0,1))/864e5)+1;if(v>=a&&v<=b){{const lab=fmt(v);
    g+='<line x1="'+X(v)+'" x2="'+X(v)+'" y1="'+T+'" y2="'+(H-B)+'"/><text x="'+X(v)+'" y="'+(H-12)+'" text-anchor="middle">'+lab+'</text><line x1="'+L+'" x2="'+(W-R)+'" y1="'+Y(v)+'" y2="'+Y(v)+'"/><text x="'+(L-4)+'" y="'+(Y(v)+3)+'" text-anchor="end">'+lab+'</text>'}}}}
  g+='</g><text x="'+(W/2)+'" y="'+(H-1)+'" text-anchor="middle" style="font-size:10.5px;fill:var(--ink2)">observed</text>'+
     '<text x="9" y="'+((H-B)/2)+'" text-anchor="middle" transform="rotate(-90 9 '+((H-B)/2)+')" style="font-size:10.5px;fill:var(--ink2)">predicted</text>';
  g+='<line class="diag" x1="'+X(a)+'" y1="'+Y(a)+'" x2="'+X(b)+'" y2="'+Y(b)+'"/>';
  g+=P.map(p=>'<circle class="pt" r="4" cx="'+X(p[0])+'" cy="'+Y(p[1])+'" data-t="'+p[2]+': observed '+fmt(p[0])+', predicted '+fmt(p[1])+'"/>').join('');
  const sc=document.getElementById('scatter'); sc.innerHTML=g;
  sc.querySelectorAll('.pt').forEach(c=>{{c.addEventListener('mousemove',e=>show(c.dataset.t,e));c.addEventListener('mouseleave',hide)}});
  // heatmap
  const starts=['01-01','02-01','03-01','04-01'], bases=[...new Set(s.scan.map(r=>r[1]))].sort((x,y)=>x-y), vals=s.scan.map(r=>r[2]);
  const vmin=Math.min(...vals), vmax=Math.max(...vals), cw=(360-60)/bases.length, ch=26;
  const ramp=document.documentElement.dataset.theme==='dark'||matchMedia('(prefers-color-scheme: dark)').matches?{json.dumps(DARK[::-1])}:{json.dumps(LIGHT[::-1])};
  let h='<g class="axis">'+bases.map((bv,i)=>'<text x="'+(60+i*cw+cw/2)+'" y="'+(starts.length*ch+16)+'" text-anchor="middle">'+bv+' °F</text>').join('')+starts.map((sv,j)=>'<text x="54" y="'+(j*ch+ch/2+4)+'" text-anchor="end">from '+({{'01-01':'1 Jan','02-01':'1 Feb','03-01':'1 Mar','04-01':'1 Apr'}}[sv])+'</text>').join('')+'</g>';
  const best=s.scan.reduce((m,r)=>r[2]<m[2]?r:m);
  s.scan.forEach(r=>{{const i=bases.indexOf(r[1]), j=starts.indexOf(r[0]), q=(r[2]-vmin)/Math.max(1e-9,vmax-vmin), c=ramp[Math.min(4,Math.floor(q*5))];
    const isBest=r===best; h+='<g class="cell"><rect x="'+(60+i*cw+1)+'" y="'+(j*ch+1)+'" width="'+(cw-2)+'" height="'+(ch-2)+'" rx="3" fill="'+c+'"'+(isBest?' class="best"':'')+'><title>from '+r[0]+', base '+r[1]+' °F: '+r[2]+' d</title></rect>'+
      '<text x="'+(60+i*cw+cw/2)+'" y="'+(j*ch+ch/2+3.5)+'" text-anchor="middle" style="fill:'+(lum(c)<0.45?'#fff':'#0b1a33')+'">'+r[2].toFixed(1)+'</text></g>'}});
  starts.forEach((sv,j)=>{{if(!s.scan.some(r=>r[0]===sv)) h+='<text x="'+(60+4)+'" y="'+(j*ch+ch/2+4)+'" style="font-size:10.5px;fill:var(--ink2)">ruled out: some plants flower before this date</text>'}});
  document.getElementById('heat').innerHTML=h;
  document.getElementById('notes').textContent=s.notes;
}}
document.querySelectorAll('#map .c').forEach(p=>{{p.addEventListener('mousemove',e=>{{const s=D.species[sel.value],v=s.counties[p.dataset.g];
  show('<b>'+(D.names[p.dataset.g]||'')+'</b><br>'+(v?'median '+fmt(v[1])+'<br>8 years in 10: '+fmt(v[0])+' – '+fmt(v[2]):'not tested at this latitude'),e)}});p.addEventListener('mouseleave',hide)}});
let picked=null;
function calendar(g){{
  picked=g; document.querySelectorAll('#map .c.picked').forEach(p=>p.classList.remove('picked'));
  const path=document.querySelector('#map .c[data-g="'+g+'"]'); if(path){{path.classList.add('picked');path.parentNode.appendChild(path);document.querySelectorAll('#map .stb,#map .stl').forEach(n=>n.parentNode.appendChild(n))}}
  const rows=Object.entries(D.species).map(([k,s])=>[k,s.name,s.counties[g]]).filter(r=>r[2]).sort((a,b)=>a[2][1]-b[2][1]);
  document.getElementById('calh').textContent='Flowering calendar: '+(D.names[g]||'');
  const W=700,L=170,R=12,rh=22,T=8,H=T+rows.length*rh+26, x0=60, x1=200, X=v=>L+(v-x0)/(x1-x0)*(W-L-R);
  let h='<g class="cal">';
  for(let m=3;m<=7;m++){{const v=Math.round((new Date(2025,m-1,1)-new Date(2025,0,1))/864e5)+1;
    h+='<line x1="'+X(v)+'" x2="'+X(v)+'" y1="'+T+'" y2="'+(H-22)+'" style="stroke:var(--line)"/><text class="ax" x="'+X(v)+'" y="'+(H-8)+'" text-anchor="middle">'+fmt(v)+'</text>'}}
  if(!rows.length) h+='<text x="'+L+'" y="'+(T+14)+'">No calibrated species cover this county.</text>';
  rows.forEach((r,i)=>{{const y=T+i*rh, v=r[2];
    h+='<text class="callab'+(r[0]===sel.value?' cur':'')+'" x="'+(L-8)+'" y="'+(y+15)+'" text-anchor="end">'+r[1]+'</text>'+
       '<rect class="calbar" x="'+X(v[0])+'" y="'+(y+5)+'" width="'+Math.max(3,X(v[2])-X(v[0]))+'" height="13" rx="4"><title>'+r[1]+': '+fmt(v[0])+' – '+fmt(v[2])+', median '+fmt(v[1])+'</title></rect>'+
       '<line class="calmed" x1="'+X(v[1])+'" x2="'+X(v[1])+'" y1="'+(y+3)+'" y2="'+(y+20)+'"/>'}});
  const svg=document.getElementById('cal'); svg.setAttribute('viewBox','0 0 '+W+' '+H); svg.innerHTML=h+'</g>';
}}
document.querySelectorAll('#map .c').forEach(p=>p.addEventListener('click',()=>calendar(p.dataset.g)));
sel.addEventListener('change',()=>{{render(sel.value); if(picked) calendar(picked)}}); render(sel.value); calendar(D.names['55025']?'55025':Object.keys(D.names)[0]);
</script></body></html>"""
    (OUT / "index.html").write_text(page)
    print(f"{len(payload)} species -> {OUT / 'index.html'}")


if __name__ == "__main__":
    build()
