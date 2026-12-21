"""The public forecast page: one self-contained HTML file per species (no external scripts, fonts
or tiles). Species names, areas and text come from forecast_species.py.

Layers, top to bottom:
- links between species, headline sentence and three status tiles;
- county map, or dots for species forecast at single places (choropleth by week of the median date; counties outside the fitted area in
  neutral grey) beside a county card (search or click: date range as an interval chart,
  chances by key dates, and a "for land managers" note);
- season timeline: expected share of counties with first flowers, by date;
- how it works, and a table view.
"""

from __future__ import annotations

import html
import json
from pathlib import Path

import pandas as pd

from forecast_species import SPECIES, ForecastSpecies

DATA = Path(__file__).parent / "data"

# Sequential blue from the dataviz reference palette, five well-separated steps.
LIGHT_STEPS = ["#84b9f3", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]  # 250, 400, 500, 600, 700
DARK_STEPS = ["#cce3fd", "#84b9f3", "#519ced", "#2370cd", "#1757ac"]   # 100, 250, 350, 500, 600
STATUS_TEXT = {
    "reached": "Likely flowering now",
    "imminent": "First flowers likely within 6 days",
    "approaching": "First flowers likely within 2 weeks",
    "not yet": "Not flowering yet",
    "unlikely": "Unlikely this season",
}


def _bins(medians: pd.Series):
    """Edges of five equal-width bins spanning the earliest to the latest median date.
    bins: < e0, [e0,e1), [e1,e2), [e2,e3), >= e3"""
    lo, hi = medians.min().normalize(), medians.max().normalize()
    width = max(1, -(-((hi - lo).days + 1) // 5))  # ceiling division, in days
    return [lo + pd.Timedelta(days=width * (i + 1)) for i in range(4)]


def _bin(d, edges) -> int:
    for i, e in enumerate(edges):
        if d < e:
            return i
    return len(edges)


def _short(name: str) -> str:
    """Drop a trailing "(type)" from Canadian census division names."""
    return name.split(" (")[0]


def _fmt(d) -> str:
    return "—" if pd.isna(d) else f"{d:%-d %b}"


def render_page(
    sp: ForecastSpecies,
    df: pd.DataFrame,
    *,
    season: int,
    today: pd.Timestamp,
    note: str,
    timeline: pd.Series,
    repo_url: str | None = None,
    site_root: str = "",
    species: tuple[ForecastSpecies, ...] = SPECIES,
) -> str:
    threshold, start, model_sd_days = sp.event.threshold, sp.event.start, sp.model_sd_days
    p_cols = [f"p_by_{pd.Timestamp(f'{season}-{d}'):%-d_%b}".lower() for d in sp.key_dates]
    key_labels = [f"{pd.Timestamp(f'{season}-{d}'):%-d %b}" for d in sp.key_dates]
    shapes = json.loads((DATA / ("map_shapes_west.json" if sp.points else "map_shapes.json")).read_text())
    df = df.copy()
    unit, units, units_all = ("place", "places", "places") if sp.points else ("county", "counties", "counties and divisions")
    if sp.points:  # several places can share a county: tell them apart by elevation
        df["label"] = [f"{a}, {b} ({int(e):,} ft)" for a, b, e in zip(df["name"], df["state"], df["elev_ft"])]
        colder, warmer = "at the coolest places", "at the warmest places"
    else:
        df["label"] = df["name"] + ", " + df["state"]
        colder, warmer = "in the north", "in the south"
    edges = _bins(df["median"].dropna())
    df["bin"] = df["median"].map(lambda d: -1 if pd.isna(d) else _bin(d, edges))
    y0 = pd.Timestamp(season, 1, 1)
    doy = lambda d: None if pd.isna(d) else int((d - y0).days)  # noqa: E731  days since 1 Jan

    data = {
        r.geoid: {
            "n": r.name, "s": r.state, "b": int(r.bin), "st": r.status,
            "q": [doy(r.p10), doy(r.p25), doy(r.median), doy(r.p75), doy(r.p90)],
            "p": [round(getattr(r, c), 3) for c in p_cols],
            "r": int(r.recorded), "fy": None if pd.isna(r.first_year) else int(r.first_year),
            **({"e": int(r.elev_ft), "np": int(r.seen)} if sp.points else {}),
        }
        for r in df.itertuples()
    }
    legend_labels = (
        [f"by {_fmt(edges[0] - pd.Timedelta(days=1))}"]
        + [f"{_fmt(edges[i])}–{_fmt(edges[i + 1] - pd.Timedelta(days=1))}" for i in range(3)]
        + [f"from {_fmt(edges[3])}"]
    )

    n = len(df)
    counts = df["status"].value_counts()
    soon = int(counts.get("imminent", 0) + counts.get("approaching", 0))
    reached = int(counts.get("reached", 0))
    first = df.loc[df["median"].idxmin()]
    last = df.loc[df["median"].idxmax()]
    count_from = pd.Timestamp(f"{season}-{start}")
    count_from_txt = f"{count_from:%-d %B}"
    preseason = today < count_from
    if preseason:
        headline = (f"First flowers are expected from around {_fmt(first['median'])} {warmer} "
                    f"to {_fmt(last['median'])} {colder}. This is an outlook from 24 past springs; "
                    f"from {count_from_txt} the forecast follows this year's weather and sharpens every day.")
    elif reached + soon == 0:
        headline = (f"No {unit} has likely started yet. First flowers are expected from around {_fmt(first['median'])} "
                    f"{warmer} to {_fmt(last['median'])} {colder}.")
    else:
        headline = (f"{reached} of {n} {units} have likely reached first flowering, and {soon} more are "
                    f"expected within two weeks.")

    tiles = [
        ("Flowering now", f"{reached} <small>of {n:,} {units_all}</small>",
         f"Count starts {count_from_txt}" if preseason else STATUS_TEXT["reached"].lower()),
        ("Next two weeks", f"{soon} <small>{units_all}</small>", "expected to reach first flowers"),
        (f"Earliest · latest {unit}", f"{_fmt(first['median'])} · {_fmt(last['median'])}",
         f"{html.escape(_short(first['name']))}, {first['state']} · {html.escape(_short(last['name']))}, {last['state']}"),
    ]
    tiles_html = "".join(
        f'<div class="tile"><div class="tl">{a}</div><div class="tv">{b}</div><div class="ts">{c}</div></div>'
        for a, b, c in tiles)

    county_paths = []
    view = shapes["viewBox"]
    if sp.points:  # zoom to the places covered; land first, then a dot for each place
        xs, ys = zip(*(p for g, p in shapes["points"][sp.key].items() if g in data))
        top, tall = max(min(ys) - 15, -4), max(ys) - max(min(ys) - 15, -4) + 18
        wide = max(max(xs) - min(xs) + 60, 0.95 * tall)  # never a tall sliver
        view = f"{min(max(min(xs) - 25, 0), 724 - wide):.0f} {top:.0f} {wide:.0f} {tall:.0f}"
        size = wide / 100  # dots and labels keep their size on screen whatever the zoom
        county_paths += [f'<path class="land" d="{d}"/>' for d in shapes["states"].values()]
        county_paths += [f'<circle class="c dot b{data[g]["b"]}" data-g="{g}" cx="{x}" cy="{y}" r="{size:.2f}"/>'
                         for g, (x, y) in shapes["points"][sp.key].items() if g in data]
    for geoid, c in shapes.get("counties", {}).items():
        cls = f"c b{data[geoid]['b']}" if geoid in data else "c out"
        county_paths.append(f'<path class="{cls}" data-g="{geoid}" d="{c["d"]}"/>')
    state_paths = "".join(f'<path class="stb" d="{d}"/>' for d in shapes["states"].values())
    vx, vy, vw, vh = (float(v) for v in view.split())
    labels = "".join(f'<text class="stl" x="{x}" y="{y}"{f" style=font-size:{size * 3:.1f}px" if sp.points else ""}>{st}</text>' for st, (x, y) in shapes["labels"].items()
                     if not sp.points or (vx + 15 < x < vx + vw - 15 and vy + 15 < y < vy + vh - 5))
    outside = {g: {"n": c["name"], "s": c["state"]} for g, c in shapes.get("counties", {}).items() if g not in data}

    legend = "".join(
        f'<span class="key"><i class="sw b{i}"></i>{lab}</span>' for i, lab in enumerate(legend_labels)
    ) + ("" if sp.points else '<span class="key"><i class="sw out"></i>No forecast: model not tested here (not a range map; the plant may still grow here)</span>')

    rows = "".join(
        f"<tr><td>{html.escape(r.name)}{f' ({int(r.elev_ft):,} ft)' if sp.points else ''}</td><td>{r.state}</td><td>{_fmt(r.p10)}</td><td>{_fmt(r.median)}</td>"
        f"<td>{_fmt(r.p90)}</td><td>{getattr(r, p_cols[1]):.0%}</td><td>{STATUS_TEXT.get(r.status, r.status)}</td>"
        f"<td>{ r.seen if sp.points else {1: 'yes', 0: 'no', -2: 'n/a'}.get(int(r.recorded), 'not matched') }</td></tr>"
        for r in df.sort_values(["state", "name"]).itertuples())

    ax0, ax1 = (pd.Timestamp(f"{season}-{sp.axis[0]}"), pd.Timestamp(f"{season}-{sp.axis[1]}"))
    tl = [[doy(d), round(float(v), 4)] for d, v in timeline.items() if ax0 <= d <= ax1]
    default = "55025" if "55025" in data else (df.loc[df["seen"].idxmax(), "geoid"] if sp.points else df.sort_values("median").iloc[len(df) // 2]["geoid"])
    css_light = "".join(f".b{i}{{fill:{c}}}.sw.b{i}{{background:{c}}}" for i, c in enumerate(LIGHT_STEPS))
    # dark steps carry a :root prefix so they outrank the light ones whatever their order
    dark_rules = lambda pre: "".join(  # noqa: E731
        f"{pre} .b{i}{{fill:{c}}}{pre} .sw.b{i}{{background:{c}}}" for i, c in enumerate(DARK_STEPS))
    dark_vars = ("color-scheme:dark;--bg:#141517;--surface:#191919;--panel:#202226;--ink:#eceef1;--ink2:#a7adb6;"
                 "--ink3:#7b818a;--line:#30333a;--out:#2a2c31;--stb:#eceef1;--sel:#ffffff;--band1:#22344f;"
                 "--band2:#2f5f9c;--accent:#84b9f3")
    css_dark = (":root[data-theme=dark]{" + dark_vars + "}" + dark_rules(":root[data-theme=dark]")
                + "@media (prefers-color-scheme: dark){:root:not([data-theme=light]){" + dark_vars + "}"
                + dark_rules(":root:not([data-theme=light])") + "}")
    payload = json.dumps({
        "c": data, "o": outside, "tl": tl, "y0": f"{season}-01-01", "today": doy(today),
        "ax": [doy(ax0), doy(ax1)], "cax": [int(df["p10"].map(doy).min()) - 6, int(df["p90"].map(doy).max()) + 6],
        "status": STATUS_TEXT, "def": default, "name": sp.name, "kd": key_labels, "mg": sp.manage, "u": units, "root": site_root, "lab": dict(zip(df["label"].str.lower(), df["geoid"])),
    }, separators=(",", ":"))
    repo = (f' Code and validation: <a href="{html.escape(repo_url)}">{html.escape(repo_url.split("//")[-1])}</a>.'
            if repo_url else "")

    name, cap = sp.name, sp.event.common_name
    find = "Find a place by county" if sp.points else "Find a county or census division"
    limits_tail = "" if sp.points else """ Weather is for each county's centre point; towns run warmer and
 flower earlier. Dates are for the earliest plants; a typical plant opens a few days later. "Recorded here" comes
 from GBIF and USGS county records and misses plenty of real populations; there are no county records for Canada yet.
 Ontario and Quebec are shown by Statistics Canada census division."""
    how_warmth = sp.how_warmth.format(threshold=threshold, start=count_from_txt)
    # index.html is the county page (county_page.py); every species has its own page
    nav = f'<a href="{site_root}index.html">Your county</a>' + "".join(
        f'<a href="{site_root}{o.slug}.html"{" aria-current=page" if o.slug == sp.slug else ""}>{html.escape(o.event.common_name)}'
        f'{"" if o.published else " (draft)"}</a>' for o in species)

    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>{cap} first-flowering forecast — {season}</title>
<meta name="description" content="When the first flowers of {name} open, {sp.coverage}.">
<script>try{{const t=localStorage.getItem('phenocast-theme');if(t==='light'||t==='dark')document.documentElement.dataset.theme=t}}catch(e){{}}</script>
<style>
:root{{color-scheme:light;--bg:#fff;--surface:#fff;--panel:#f6f7f9;--ink:#1d1f23;--ink2:#5b616b;--ink3:#8a9099;--line:#e3e6ea;
--out:#e9ebee;--stb:#1d1f23;--sel:#1d1f23;--band1:#cfe2fb;--band2:#84b9f3;--accent:#1757ac}}
*{{box-sizing:border-box}}
body{{margin:0;background:var(--bg);color:var(--ink);font:15px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif}}
main{{max-width:1120px;margin:0 auto;padding:28px 20px 56px}}
.eyebrow{{color:var(--ink2);font-size:13px;letter-spacing:.04em;text-transform:uppercase;margin:0 0 6px}}
h1{{font-size:30px;line-height:1.15;margin:0 0 10px;letter-spacing:-.01em}}
.lede{{font-size:17px;color:var(--ink);max-width:760px;margin:0 0 6px}}
.updated{{color:var(--ink2);font-size:13px;margin:0 0 20px}}
.tiles{{display:grid;grid-template-columns:repeat(3,1fr);gap:12px;margin:0 0 22px}}
.tile{{background:var(--panel);border-radius:10px;padding:12px 14px}}
.tl{{color:var(--ink2);font-size:13px}} .tv{{font-size:24px;font-weight:650;margin:2px 0}}
.tv small{{font-size:14px;font-weight:400;color:var(--ink2)}} .ts{{color:var(--ink2);font-size:13px}}
.grid{{display:grid;grid-template-columns:minmax(0,1.45fr) minmax(300px,1fr);gap:24px;align-items:start}}
.legend{{display:flex;flex-wrap:wrap;gap:6px 14px;color:var(--ink2);font-size:13px;margin:0 0 8px}}
.key{{display:inline-flex;align-items:center;gap:6px}}
.sw{{width:14px;height:14px;border-radius:3px;display:inline-block}} .sw.out{{background:var(--out)}}
{css_light}
{css_dark}
.top{{display:flex;justify-content:space-between;align-items:center;gap:12px;margin:0 0 6px}} .top .eyebrow{{margin:0}}
.theme{{display:inline-flex;border:1px solid var(--line);border-radius:999px;padding:2px;background:var(--panel)}}
.theme button{{font:inherit;font-size:12.5px;border:0;background:transparent;color:var(--ink2);padding:3px 10px;border-radius:999px;cursor:pointer}}
.theme button[aria-pressed=true]{{background:var(--surface);color:var(--ink);box-shadow:0 1px 2px rgba(0,0,0,.12)}}
.theme button:focus-visible{{outline:2px solid var(--accent);outline-offset:1px}}
nav.species{{display:flex;flex-wrap:wrap;gap:4px 18px;font-size:14.5px;border-bottom:1px solid var(--line);margin:10px 0 18px}}
nav.species a{{color:var(--ink2);text-decoration:none;padding:6px 0 8px;margin-bottom:-1px;border-bottom:2px solid transparent}}
nav.species a:hover{{color:var(--ink)}} nav.species a[aria-current]{{color:var(--ink);font-weight:600;border-color:var(--accent)}}
nav.species a:focus-visible{{outline:2px solid var(--accent);outline-offset:2px}}
svg.map{{width:100%;height:auto;display:block}}
.c{{stroke:var(--surface);stroke-width:.6;cursor:pointer}} .c.out{{fill:var(--out);cursor:default}}
.land{{fill:var(--out);stroke:none}} .c.dot{{stroke-width:1.4}} .c.dot.sel{{stroke-width:3}} svg.pts *{{vector-effect:non-scaling-stroke}} svg.pts .stl{{fill:var(--ink2);stroke:none}} svg.pts .stb{{stroke-width:1}}
.c:not(.out):hover{{stroke:var(--ink);stroke-width:1.4}}
.c.sel{{stroke:var(--sel);stroke-width:3}}
.stb{{fill:none;stroke:var(--stb);stroke-width:1.3;stroke-linejoin:round;pointer-events:none;opacity:.8}}
.stl{{font-size:30px;font-weight:700;fill:var(--ink);text-anchor:middle;pointer-events:none;
paint-order:stroke;stroke:var(--surface);stroke-width:4px;stroke-linejoin:round}}
#tip{{position:fixed;pointer-events:none;background:var(--surface);color:var(--ink);border:1px solid var(--line);
border-radius:8px;padding:7px 10px;font-size:13px;box-shadow:0 4px 14px rgba(0,0,0,.14);display:none;max-width:260px;z-index:5}}
#tip b{{display:block}}
.card{{background:var(--panel);border-radius:12px;padding:16px 18px;position:sticky;top:16px}}
.search{{width:100%;font:inherit;padding:8px 10px;border:1px solid var(--line);border-radius:8px;background:var(--surface);color:var(--ink);margin:0 0 14px}}
.cname{{font-size:20px;font-weight:650;margin:0}} .cstate{{color:var(--ink2);font-size:14px;margin:0 0 10px}}
.big{{font-size:28px;font-weight:650;margin:4px 0 0}} .range{{color:var(--ink2);margin:0 0 8px}}
.chip{{display:inline-block;font-size:13px;padding:2px 9px;border-radius:999px;border:1px solid var(--line);background:var(--surface);margin:0 0 10px}}
.rec{{font-size:13px;color:var(--ink2);margin:-6px 0 14px}} .seas{{font-size:13px;color:var(--ink2);margin:0 0 2px}} .seas .chip{{margin:0 0 0 6px;color:var(--ink)}}
.chances{{display:grid;grid-template-columns:repeat(3,1fr);gap:8px;margin:12px 0 4px}}
.chances div{{background:var(--surface);border-radius:8px;padding:7px 9px;font-size:13px;color:var(--ink2)}}
.chances b{{display:block;font-size:18px;color:var(--ink)}}
details{{margin-top:12px}} summary{{cursor:pointer;font-weight:600}}
.all{{margin:14px 0 0;font-size:14px}} .mgmt p{{margin:8px 0 0;font-size:14px}}
.axis text{{font-size:11px;fill:var(--ink2)}} .axis line{{stroke:var(--line)}}
.band1{{fill:var(--band1)}} .band2{{fill:var(--band2)}} .med{{stroke:var(--accent);stroke-width:3}}
.today{{stroke:var(--ink2);stroke-width:1.5;stroke-dasharray:3 3}} .todayl{{font-size:11px;fill:var(--ink2)}}
.out-note{{color:var(--ink2);font-size:14px}}
h2{{font-size:20px;margin:34px 0 4px}} .sub{{color:var(--ink2);margin:0 0 10px;font-size:14px}}
.tlchart{{width:100%;height:auto;display:block}} .tlline{{fill:none;stroke:var(--accent);stroke-width:2}}
.tlarea{{fill:var(--band1);opacity:.7}} .tlgrid line{{stroke:var(--line)}} .tlgrid text{{font-size:11px;fill:var(--ink2)}}
.xh{{stroke:var(--ink3);stroke-width:1}} .xdot{{fill:var(--accent);stroke:var(--surface);stroke-width:2}}
.how{{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:18px 28px;font-size:14.5px}}
.how h3{{font-size:15px;margin:0 0 4px}} .how p{{margin:0;color:var(--ink)}}
table{{border-collapse:collapse;width:100%;font-size:13px;margin-top:8px}}
th,td{{text-align:left;padding:4px 8px;border-bottom:1px solid var(--line)}}
footer{{color:var(--ink2);font-size:12.5px;margin-top:30px;border-top:1px solid var(--line);padding-top:12px}}
a{{color:var(--accent)}}
@media (max-width:860px){{.grid{{grid-template-columns:1fr}}.card{{position:static}}.tiles{{grid-template-columns:1fr}}.how{{grid-template-columns:1fr}}}}
</style></head><body><main>
<div class="top"><p class="eyebrow">Invasive plant forecast · {sp.area} · {season}</p>
<div class="theme" role="group" aria-label="Colour theme"><button type="button" data-t="auto">Auto</button><button type="button" data-t="light">Light</button><button type="button" data-t="dark">Dark</button></div></div>
<nav class="species" aria-label="Species">{nav}</nav>
<h1>When will {name} flower near you?</h1>
<p class="lede">{html.escape(headline)}</p>
<p class="updated">{html.escape(note)}. Dates are for the earliest plants in a local population.</p>
<div class="tiles">{tiles_html}</div>

<div class="grid">
 <section aria-label="Map">
  <div class="legend" aria-label="Median date of first flowers, by week">{legend}</div>
  <svg class="map{" pts" if sp.points else ""}" viewBox="{view}" role="img" aria-label="Map of median first-flowering dates for {n} {units}; table view below">
   {''.join(county_paths)}{state_paths}{labels}
  </svg>
 </section>
 <aside class="card" aria-live="polite">
  <input class="search" id="q" list="counties" placeholder="{find}…" aria-label="{find}">
  <datalist id="counties">{''.join(f'<option value="{html.escape(r.label)}">' for r in df.sort_values(["state", "name"]).itertuples())}</datalist>
  <div id="card"></div>
 </aside>
</div>

<h2>{"How the season unfolds" if sp.points else "How the season moves north"}</h2>
<p class="sub">Expected share of the {n:,} {"places" if sp.points else "counties and census divisions"} where the earliest {name} has started flowering, by date.</p>
<svg class="tlchart" id="tl" viewBox="0 0 1080 220" role="img" aria-label="Expected share of {units} with first flowers by date"></svg>

<h2>How it works</h2>
<div class="how">
 <div><h3>Warmth adds up</h3><p>Plants develop as warmth accumulates. Each day adds degree-days: how far the day's
 average temperature is above {sp.event.base:g}&nbsp;°F. {how_warmth}</p></div>
 <div><h3>This year, then 24 past springs</h3><p>Each {unit}'s forecast uses this season's weather so far and the
 16-day forecast, then finishes the season 24 ways, once with each spring from 2001 to 2024. That spread, plus the
 model's own error (about ±{model_sd_days:g}&nbsp;days), gives the date range.</p></div>
 <div><h3>How good is it?</h3><p>{sp.how_good}</p></div>
 <div><h3>Limits</h3><p>{sp.limits}{limits_tail}</p></div>
</div>

<details><summary>Table view ({n} {units})</summary>
<table><thead><tr><th>{unit.capitalize()}</th><th>State</th><th>10%</th><th>Median</th><th>90%</th><th>By {key_labels[1]}</th><th>Status</th><th>{"Sightings" if sp.points else "Recorded"}</th></tr></thead>
<tbody>{rows}</tbody></table></details>

<footer>Forecast by phenocast.{repo} Observations used to fit and check the threshold: iNaturalist and USA-NPN Nature's Notebook.
Weather: Open-Meteo.com (CC&nbsp;BY&nbsp;4.0) and Daymet V4&nbsp;R1, ORNL&nbsp;DAAC (doi:10.3334/ORNLDAAC/2129).
Boundaries: U.S. Census Bureau; Statistics Canada (Open Government Licence – Canada). Not a substitute for local scouting.</footer>
</main>
<div id="tip" role="tooltip"></div>
<script>
const D={payload};
(function(){{const root=document.documentElement,btns=document.querySelectorAll('.theme button');
  const show=()=>{{const t=root.dataset.theme||'auto';btns.forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.t===t)))}};
  btns.forEach(b=>b.addEventListener('click',()=>{{const t=b.dataset.t;
    if(t==='auto'){{delete root.dataset.theme}}else{{root.dataset.theme=t}}
    try{{t==='auto'?localStorage.removeItem('phenocast-theme'):localStorage.setItem('phenocast-theme',t)}}catch(e){{}}show()}}));show()}})();
const y0=new Date(D.y0+'T00:00:00');
const day=n=>{{const d=new Date(y0);d.setDate(d.getDate()+n);return d}};
const fmt=n=>n==null?'—':day(n).toLocaleDateString('en-GB',{{day:'numeric',month:'short'}});
const pct=p=>Math.round(p*100)+'%';
const cap=D.name[0].toUpperCase()+D.name.slice(1);
const tip=document.getElementById('tip');
let sel=null;
function card(g){{
  const c=D.c[g], el=document.getElementById('card');
  document.querySelectorAll('.c.sel').forEach(p=>p.classList.remove('sel'));
  const path=document.querySelector('.c[data-g="'+g+'"]'); if(path){{path.classList.add('sel');path.parentNode.appendChild(path);
    document.querySelectorAll('.stb,.stl').forEach(n=>n.parentNode.appendChild(n));}}
  const split=n=>{{const m=n.match(/^(.*) \((.*)\)$/);return m?[m[1],m[2]]:[n,'']}};
  if(!c){{const o=D.o[g],[on,ot]=split(o.n);el.innerHTML='<p class="cname">'+on+'</p><p class="cstate">'+o.s+(ot?' · '+ot:'')+'</p><p class="out-note">No forecast here: the model has not been tested this far out (it was fitted only where there were enough flowering photos). This is not a range map: '+D.name+' may well grow here. We would rather leave it blank than guess.</p>';return}}
  const [a,b,m,d,e]=c.q, W=300,H=64, x0=D.cax[0], x1=D.cax[1], X=v=>10+(v-x0)/(x1-x0)*(W-20);
  let ticks='';for(let mo=1;mo<9;mo++)for(const dm of (x1-x0>85?[1]:[1,15])){{const v=Math.round((new Date(y0.getFullYear(),mo,dm)-y0)/864e5);
    if(v>=x0&&v<=x1){{const tx=Math.min(Math.max(X(v),16),W-16);ticks+='<line x1="'+X(v)+'" x2="'+X(v)+'" y1="10" y2="44"/><text x="'+tx+'" y="58" text-anchor="middle">'+fmt(v)+'</text>'}}}}
  const today=(D.today>=x0&&D.today<=x1)?'<line class="today" x1="'+X(D.today)+'" x2="'+X(D.today)+'" y1="6" y2="46"/><text class="todayl" x="'+(X(D.today)+3)+'" y="12">today</text>':'';
  const chart='<svg viewBox="0 0 '+W+' '+H+'" width="100%" role="img" aria-label="Range '+fmt(a)+' to '+fmt(e)+', median '+fmt(m)+'"><g class="axis">'+ticks+'</g>'+
    '<rect class="band1" x="'+X(a)+'" y="20" width="'+Math.max(2,X(e)-X(a))+'" height="16" rx="4"/>'+
    '<rect class="band2" x="'+X(b)+'" y="20" width="'+Math.max(2,X(d)-X(b))+'" height="16" rx="4"/>'+
    '<line class="med" x1="'+X(m)+'" x2="'+X(m)+'" y1="16" y2="40"/>'+today+'</svg>';
  const [cn,ct]=split(c.n);
  el.innerHTML='<p class="cname">'+cn+'</p><p class="cstate">'+c.s+(ct?' · '+ct:'')+(c.e!=null?' · '+c.e.toLocaleString()+' ft':'')+'</p>'+
    '<p class="rec">'+(c.np?'Photographed in flower near here '+c.np+' times, 2017–2025':c.r===1?cap+' recorded in this county'+(c.fy?' since '+c.fy:''):c.r===0?cap+' not recorded in this county yet':c.r===-2?'No county records available for Canada yet':'County records not matched (Connecticut planning regions)')+'</p>'+
    '<p class="seas">This season<span class="chip">'+D.status[c.st]+'</span></p>'+
    '<p class="big">around '+fmt(m)+'</p><p class="range">8 years in 10 between '+fmt(a)+' and '+fmt(e)+'</p>'+chart+
    '<div class="chances"><div>by '+D.kd[0]+'<b>'+pct(c.p[0])+'</b></div><div>by '+D.kd[1]+'<b>'+pct(c.p[1])+'</b></div><div>by '+D.kd[2]+'<b>'+pct(c.p[2])+'</b></div></div>'+
    '<details class="mgmt"><summary>For land managers</summary>'+
    D.mg.replaceAll('{{county}}',cn).replaceAll('{{p10}}',fmt(a)).replaceAll('{{median}}',fmt(m))+'</details><p class="all"><a href="'+D.root+'index.html#'+g+'">All species forecast here</a></p>';
}}
const svg=document.querySelector('svg.map');
svg.addEventListener('mousemove',e=>{{const g=e.target.dataset&&e.target.dataset.g;if(!g){{tip.style.display='none';return}}
  const c=D.c[g]||D.o[g];tip.innerHTML='<b>'+c.n+', '+c.s+(c.e!=null?', '+c.e.toLocaleString()+' ft':'')+'</b>'+(D.c[g]?'Median '+fmt(c.q[2])+'<br>8 years in 10: '+fmt(c.q[0])+' – '+fmt(c.q[4]):'No forecast: model not tested here');
  tip.style.display='block';const x=Math.min(e.clientX+14,innerWidth-tip.offsetWidth-8);tip.style.left=x+'px';tip.style.top=(e.clientY+14)+'px'}});
svg.addEventListener('mouseleave',()=>tip.style.display='none');
svg.addEventListener('click',e=>{{const g=e.target.dataset&&e.target.dataset.g;if(g)card(g)}});
const idx=D.lab;
document.getElementById('q').addEventListener('change',e=>{{const g=idx[e.target.value.trim().toLowerCase()];if(g)card(g)}});
const at=location.hash.slice(1);card(D.c[at]?at:D.def);
// timeline
(function(){{const s=document.getElementById('tl'),W=1080,H=220,L=44,R=16,T=14,B=30,x0=D.ax[0],x1=D.ax[1];
  const X=v=>L+(v-x0)/(x1-x0)*(W-L-R),Y=p=>T+(1-p)*(H-T-B);let g='<g class="tlgrid">';
  for(const p of [0,.25,.5,.75,1])g+='<line x1="'+L+'" x2="'+(W-R)+'" y1="'+Y(p)+'" y2="'+Y(p)+'"/><text x="'+(L-6)+'" y="'+(Y(p)+4)+'" text-anchor="end">'+pct(p)+'</text>';
  for(const [mo,lab] of [[2,'1 Mar'],[3,'1 Apr'],[4,'1 May'],[5,'1 Jun'],[6,'1 Jul'],[7,'1 Aug']]){{const v=Math.round((new Date(y0.getFullYear(),mo,1)-y0)/864e5);if(v<x0||v>x1)continue;g+='<text x="'+X(v)+'" y="'+(H-8)+'" text-anchor="middle">'+lab+'</text>'}}
  g+='</g>';const pts=D.tl.map(([v,p])=>X(v)+','+Y(p)).join(' ');
  const area='<polygon class="tlarea" points="'+X(D.tl[0][0])+','+Y(0)+' '+pts+' '+X(D.tl[D.tl.length-1][0])+','+Y(0)+'"/>';
  const today=(D.today>=x0&&D.today<=x1)?'<line class="today" x1="'+X(D.today)+'" x2="'+X(D.today)+'" y1="'+T+'" y2="'+(H-B)+'"/><text class="todayl" x="'+(X(D.today)+4)+'" y="'+(T+10)+'">today</text>':'';
  s.innerHTML=g+area+'<polyline class="tlline" points="'+pts+'"/>'+today+'<line class="xh" id="xh" y1="'+T+'" y2="'+(H-B)+'" style="display:none"/><circle class="xdot" id="xd" r="5" style="display:none"/>'+
    '<rect x="'+L+'" y="'+T+'" width="'+(W-L-R)+'" height="'+(H-T-B)+'" fill="transparent" id="hit"/>';
  const hit=document.getElementById('hit'),xh=document.getElementById('xh'),xd=document.getElementById('xd');
  hit.addEventListener('mousemove',e=>{{const r=s.getBoundingClientRect(),vx=(e.clientX-r.left)/r.width*W;
    let best=D.tl[0];for(const q of D.tl)if(Math.abs(X(q[0])-vx)<Math.abs(X(best[0])-vx))best=q;
    xh.setAttribute('x1',X(best[0]));xh.setAttribute('x2',X(best[0]));xh.style.display='';xd.setAttribute('cx',X(best[0]));xd.setAttribute('cy',Y(best[1]));xd.style.display='';
    tip.innerHTML='<b>By '+fmt(best[0])+'</b>'+pct(best[1])+' of '+D.u+' (about '+Math.round(best[1]*Object.keys(D.c).length)+')';tip.style.display='block';
    tip.style.left=Math.min(e.clientX+14,innerWidth-tip.offsetWidth-8)+'px';tip.style.top=(e.clientY+14)+'px'}});
  hit.addEventListener('mouseleave',()=>{{xh.style.display='none';xd.style.display='none';tip.style.display='none'}});
}})();
</script></body></html>
"""
